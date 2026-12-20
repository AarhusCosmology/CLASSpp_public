#include "bbn_density_matrix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <future>
#include <memory>
#include <vector>

#include "bbn_dolgov.h"
#include "bbn_nuclides.h"
#include "errors.h"
#include "evolver_radau5.h"
#include "quadrature.h"
#include "thread_pool.h"

namespace {

using Complex = std::complex<double>;

/* FortEPiaNO's constants (sources/const.f90, PDG 2020), in eV. */
constexpr double kPi         = 3.141592653589793238463;
constexpr double kMe         = 0.51099895e6;
constexpr double kMmu        = 105.6583745e6;
constexpr double kGF         = 1.1663787e-5 / 1.0e18;
constexpr double kMW         = 80.379e9;
constexpr double kPlanckMass = 1.220890e28;
constexpr double kSin2W      = 0.23121;
constexpr double kSecond     = 1.519e15; /* 1 s in eV^-1 */
constexpr double kAlpha      = 1.0 / 137.035999084;
constexpr double kKelvinInEv = 8.617333262e-5; /* k_B in eV/K (CODATA 2018), for T_cmb */
/* The z_end that placed the other species' radiation may leave H wrong by this much, relative,
   at the end of the stage; beyond it the stage is solved again with its own z_end. 1e-4 of H
   moves the neutrinos' production, which goes at most as 1/H, by 1e-4. */
constexpr double kOtherRadiationTolerance = 1.0e-4;
/* The photons' final comoving temperature a T_gamma of the standard history with the QED
   corrections, which places other radiation in one solve: other radiation moves it only through
   the decoupling, by less than the tolerance above leaves room for (measured: see
   SolveNeutrinoMatrices). */
constexpr double kStandardZEnd = 1.39797;
constexpr double kGLe          = kSin2W + 0.5;
constexpr double kGLmt         = kSin2W - 0.5;
constexpr double kGR           = kSin2W;
const double kCollision        = kGF * kGF / (8.0 * kPi * kPi * kPi) * kMe * kMe * kMe;
const double kOverall          = kPlanckMass / std::sqrt(8.0 * kPi / 3.0);
const double kLepton           = -2.0 * std::sqrt(2.0) * kGF * std::pow(kMe, 6) / (kMW * kMW);

/* The state: per momentum node nine reals, rho_aa / f_eq for a = e, mu, tau, and the real and
   imaginary parts of rho_emu, rho_etau, rho_mutau over f_eq, with f_eq = 1/(e^y + 1); then
   z, w and, after a reheating, ln of the scalar's comoving density. */
constexpr int kPerNode = 9;
/* The occupation, relative to Fermi-Dirac, below which the nu-nu Jacobian takes the slope of r4
   as at this occupation (Solver::R4Scalar). */
constexpr double kR4OccupationFloor = 1.0e-10;

/** A 3x3 complex matrix, row-major. */
struct Mat3 {
  std::array<Complex, 9> a{};
  Complex& operator()(int i, int j) {
    return a[3 * i + j];
  }
  const Complex& operator()(int i, int j) const {
    return a[3 * i + j];
  }
};

Mat3 operator*(const Mat3& p, const Mat3& q) {
  Mat3 r;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      r(i, j) = p(i, 0) * q(0, j) + p(i, 1) * q(1, j) + p(i, 2) * q(2, j);
    }
  }
  return r;
}
Mat3 operator+(const Mat3& p, const Mat3& q) {
  Mat3 r;
  for (int k = 0; k < 9; ++k) {
    r.a[k] = p.a[k] + q.a[k];
  }
  return r;
}
Mat3 operator-(const Mat3& p, const Mat3& q) {
  Mat3 r;
  for (int k = 0; k < 9; ++k) {
    r.a[k] = p.a[k] - q.a[k];
  }
  return r;
}
Mat3 operator*(double s, const Mat3& p) {
  Mat3 r;
  for (int k = 0; k < 9; ++k) {
    r.a[k] = s * p.a[k];
  }
  return r;
}
void AddScaled(Mat3* r, double s, const Mat3& p) {
  for (int k = 0; k < 9; ++k) {
    r->a[k] += s * p.a[k];
  }
}
Mat3 Identity3() {
  Mat3 r;
  for (int k = 0; k < 3; ++k) {
    r(k, k) = 1.0;
  }
  return r;
}

Mat3 Adjoint(const Mat3& p) {
  Mat3 r;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      r(i, j) = std::conj(p(j, i));
    }
  }
  return r;
}
Mat3 OneMinus(const Mat3& p) {
  Mat3 r = -1.0 * p;
  for (int i = 0; i < 3; ++i) {
    r(i, i) += 1.0;
  }
  return r;
}
/** G_a p G_b for diagonal couplings: entry (i, j) times ga_i gb_j. */
Mat3 Sandwich(const std::array<double, 3>& ga, const Mat3& p, const std::array<double, 3>& gb) {
  Mat3 r;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      r(i, j) = ga[i] * p(i, j) * gb[j];
    }
  }
  return r;
}

constexpr std::array<double, 3> kGL  = {kGLe, kGLmt, kGLmt};
constexpr std::array<double, 3> kGRv = {kGR, kGR, kGR};

double FermiDirac(double e) {
  return 1.0 / (std::exp(e) + 1.0);
}

/** The functions of the e+- plasma at o = x/z (FortEPiaNO's notes, "FTQED corrections"), with
 *  E = sqrt(u^2 + o^2):
 *    J_a = 1/pi^2 int du u^a e^E/(e^E + 1)^2,  K_a = 1/pi^2 int du u^a / (E (e^E + 1)),
 *  their derivatives in o, and the e+- comoving energy density and pressure over z^4. The
 *  integrals use u = o sinh t: the integrands are then smooth and even in t, K_0's
 *  logarithmic peak at u ~ o is resolved at any o, and the trapezoidal rule converges
 *  exponentially. */
struct Plasma {
  double j2 = 0.0, j4 = 0.0, rho = 0.0, pressure = 0.0;
  double j0 = 0.0, k0 = 0.0, k2 = 0.0; /* QED */
  double j0p = 0.0, j2p = 0.0, j4p = 0.0, k0p = 0.0, k2p = 0.0;
};
Plasma PlasmaAt(double o, double thermal_mass2 = 0.0) {
  Plasma p;
  constexpr int kPoints  = 400;
  constexpr double kEMax = 60.0;
  if (o >= kEMax) {
    return p;
  }
  const double oo    = std::max(o, 1.0e-6);
  const double t_max = std::acosh(kEMax / oo);
  const double h     = t_max / kPoints;
  for (int k = 0; k <= kPoints; ++k) {
    const double t     = k * h;
    const double u     = oo * std::sinh(t);
    const double du    = oo * std::cosh(t) * h * (k == 0 || k == kPoints ? 0.5 : 1.0);
    const double e     = oo * std::cosh(t);
    const double ex    = std::exp(-e);
    const double f     = ex / (1.0 + ex);                /* 1/(e^E + 1) */
    const double dfde  = ex / ((1.0 + ex) * (1.0 + ex)); /* e^E/(e^E+1)^2 */
    const double u2    = u * u;
    const double u4    = u2 * u2;
    p.j0              += du * dfde;
    p.j2              += du * u2 * dfde;
    p.j4              += du * u4 * dfde;
    p.k0              += du * f / e;
    p.k2              += du * u2 * f / e;
    /* d/do: J'_a = o int u^a e^E (1 - e^E)/(E (e^E+1)^3), K'_a = -o int u^a (1 + e^E (E+1))/(E^3 (e^E+1)^2) */
    const double jp  = dfde * (ex - 1.0) / (1.0 + ex) / e; /* e^E(1-e^E)/(E(e^E+1)^3) */
    const double kp  = (ex * ex + (e + 1.0) * ex) / ((1.0 + ex) * (1.0 + ex)) / (e * e * e);
    p.j0p           += du * jp;
    p.j2p           += du * u2 * jp;
    p.j4p           += du * u4 * jp;
    p.k0p           -= du * kp;
    p.k2p           -= du * u2 * kp;
    /* e+- density and pressure, with the electrons' thermal mass (in units of z^2) */
    const double em  = thermal_mass2 > 0.0 ? std::sqrt(e * e + thermal_mass2) : e;
    const double fm  = thermal_mass2 > 0.0 ? 1.0 / (std::exp(em) + 1.0) : f;
    p.rho           += du * u2 * em * fm;
    p.pressure      += du * u4 / (3.0 * em) * fm;
  }
  const double pi2  = kPi * kPi;
  p.j0             /= pi2;
  p.j2             /= pi2;
  p.j4             /= pi2;
  p.k0             /= pi2;
  p.k2             /= pi2;
  p.j0p            *= o / pi2;
  p.j2p            *= o / pi2;
  p.j4p            *= o / pi2;
  p.k0p            *= o / pi2;
  p.k2p            *= o / pi2;
  p.rho            *= 2.0 / pi2;
  p.pressure       *= 2.0 / pi2;
  return p;
}

/** The QED corrections at (x, z), from the plasma functions at o = x/z (FortEPiaNO's
 *  sources/ftqed.f90, G12_funcFull, deltaRhoTot_em and dme2_electronFull, without the
 *  logarithmic terms): the additions to the numerator and denominator of dz/dx, the
 *  comoving energy density, and the electrons' thermal mass shift delta m^2 (comoving),
 *  2 alpha (pi z^2/3 + 2/pi int dy y^2 f(E/z)/E) = 2 pi alpha z^2 (1/3 + 2 K_2). */
struct Qed {
  double g1 = 0.0, g2 = 0.0, drho = 0.0, dme2 = 0.0;
};
Qed QedAt(double x, double z, const Plasma& p) {
  Qed q;
  const double o  = x / z;
  const double e2 = 4.0 * kPi * kAlpha; /* electron charge squared */
  const double e  = std::sqrt(e2);
  const double ga = p.k2p / 6.0 - p.k2 * p.k2p + p.j2p / 6.0 + p.j2p * p.k2 + p.j2 * p.k2p;
  /* (k2/3 + 2 k2^2 - j2/6 - k2 j2)/o: 0/0 at o -> 0, where it tends to 0 */
  const double lead = (p.k2 / 3.0 + 2.0 * p.k2 * p.k2 - p.j2 / 6.0 - p.k2 * p.j2) / o;
  q.g1              = 2.0 * kPi * kAlpha * (lead + ga);
  q.g2              = 2.0 * kPi * kAlpha *
                      (o * ga - 4.0 * ((p.k2 + p.j2) / 6.0 + p.k2 * p.j2 - p.k2 * p.k2 / 2.0));
  const double osq  = o * o;
  const double gb   = std::sqrt(p.k2 + osq * p.k0 / 2.0);
  const double gc   = 0.5 * (2.0 * p.j2 + osq * p.j0) / (2.0 * p.k2 + osq * p.k0);
  q.g1 += kAlpha * e * gb *
          ((2.0 * p.j2 - 4.0 * p.k2) / o - 2.0 * p.j2p - osq * p.j0p - o * (2.0 * p.k0 + p.j0) -
           gc * (o * (p.k0 - p.j0) + p.k2p));
  q.g2 += kAlpha * e * gb *
          (gc * (2.0 * p.j2 + osq * p.j0) - 2.0 * p.j4p / o - o * (3.0 * p.j2p + osq * p.j0p));
  const double z4 = z * z * z * z;
  q.drho          = e2 * z4 * (p.k2 * p.k2 / 2.0 - (p.k2 + p.j2) / 6.0 - p.k2 * p.j2) +
                    e2 * e / kPi * z4 * gb * (p.j2 + osq * p.j0 / 2.0);
  q.dme2          = 2.0 * kPi * kAlpha * z * z * (1.0 / 3.0 + 2.0 * p.k2);
  return q;
}

/** The kinematic part of the neutrino-electron collision integrals at one x: for each
 *  (y1, neutrino partner, electron point), the Pi functions with the quadrature weights and
 *  the phase-space factor y_e/E_e, and the two electron energies. Zero where the process is
 *  forbidden. Electron distributions enter later, at each z. */
struct Kinematics {
  double x = -1.0, m2 = -1.0; /* m2 = x^2 + delta m_e^2 */
  /* scattering nu(y1) e(y2) -> nu(y3) e(y4), the electron y2 on the nodes: [i1][i3][i2] */
  std::vector<double> sc_pi2, sc_pi1, sc_e2, sc_e4;
  /* annihilation nu(y1) nu(y2) -> e(y3) e(y4): [i1][i2][point], the electron's points those
     of its own quadrature (NeutrinoMatricesInput::annihilation_points) or the nodes */
  std::vector<double> an_pi2_14, an_pi2_13, an_pi1, an_e3, an_e4;
};

/** The ten kernels on neutrino-momentum pairs at one (x, z): the kinematics summed over the
 *  electron momentum with the electron distributions. [i1][partner]. */
struct Kernels {
  double x = -1.0, z = -1.0, m2 = -1.0;
  std::vector<double> sc_a_gain, sc_a_loss, sc_b_gain, sc_b_loss;
  std::vector<double> ll_gain, ll_loss, rr_gain, rr_loss, lr_gain, lr_loss;
};

/** The neutrino-neutrino kinematics, which depend on the momenta alone: for each (y1, y2, y3)
 *  with y4 = y1 + y2 - y3 on the grid, the weights w2 w3 Pi_2/4 of scattering (Pi_2(y1, y2))
 *  and of the pair processes (Pi_2(y1, y4)), and where y4 falls between the nodes. */
struct NunuKinematics {
  std::vector<double> pi12, pi14, t;
  std::vector<int> node; /* -1: no contribution */
  /** For each (y1, node k): the triples (i2 n + i3) whose r4 is interpolated from node k. */
  std::vector<std::vector<int>> by_node;
};

class Solver {
 public:
  explicit Solver(const NeutrinoMatricesInput& in) : in_(in) {
    NeutrinoMomentumGrid(in.momenta, in.y_max, &y_, &w3_, &w0_);
    n_ = static_cast<int>(y_.size());
    feq_.resize(n_);
    for (int m = 0; m < n_; ++m) {
      feq_[m] = FermiDirac(y_[m]);
    }
    reheating_ = in.reheating_mev > 0.0;
    neq_       = kPerNode * n_ + 2 + (reheating_ ? 1 : 0);
    iz_        = kPerNode * n_;
    iw_        = iz_ + 1;
    iphi_      = iz_ + 2;
    SetMassMatrix();
    rho_.resize(n_);
    nue_a_.resize(n_);
    nue_b_.resize(n_);
    nue_c_.resize(n_);
    h_.resize(n_);
    dunnorm_.resize(n_);
    nn_gn_.resize(static_cast<std::size_t>(n_) * n_);
    nn_ln_.resize(static_cast<std::size_t>(n_) * n_);
    nn_gp_.resize(static_cast<std::size_t>(n_) * n_);
    nn_lp_.resize(static_cast<std::size_t>(n_) * n_);
    for (auto& cache : kinematics_) {
      cache.x = -1.0;
    }
    if (reheating_) {
      gamma_ = (in.reheating_mev / 0.7) * (in.reheating_mev / 0.7) / kSecond;
    }
    if (in.nunu) {
      BuildNunuKinematics();
    }
    /* The electron quadrature of the annihilation terms: Gauss-Legendre on [0, 1], for each of
       at most three pieces; without it the electron momentum is on the nodes. */
    if (in.annihilation_points > 0) {
      std::vector<double> mu(in.annihilation_points);
      std::vector<double> weight(in.annihilation_points);
      quadrature_gauss_legendre(mu.data(), weight.data(), in.annihilation_points, 1.0e-15);
      for (int g = 0; g < in.annihilation_points; ++g) {
        an_t_.push_back(0.5 * (mu[g] + 1.0));
        an_w_.push_back(0.5 * weight[g]);
      }
      an_slots_ = 3 * in.annihilation_points;
    }
    else {
      an_slots_ = n_;
    }
    threads_ = std::max(1, in.threads);
    if (threads_ > 1) {
      pool_ = std::make_unique<Tools::TaskSystem>(threads_);
    }
  }

  int Size() const {
    return neq_;
  }
  const std::vector<double>& Nodes() const {
    return y_;
  }

  void Initial(double* state) const {
    double z = 0.0;
    if (reheating_) {
      z = 0.03; /* FortEPiaNO's z_in_lr: the photons come from the scalar */
    }
    else {
      z = InitialZ();
    }
    for (int m = 0; m < n_; ++m) {
      double* s = state + kPerNode * m;
      for (int k = 0; k < kPerNode; ++k) {
        s[k] = 0.0;
      }
      if (!reheating_) {
        for (int a = 0; a < 3; ++a) {
          s[a] = FermiDirac(y_[m] / z) / feq_[m];
        }
      }
    }
    state[iz_] = z;
    state[iw_] = z;
    if (reheating_) {
      /* FortEPiaNO: t_in = 1e-3 s (x_in/0.01)^(3/2), rho_phi = (3 m_Pl^2/8 pi)(2/3t)^2 in
         comoving units x^3/m_e^4. */
      const double t   = 1.0e-3 * std::pow(in_.x_start / 1.0e-2, 1.5) * kSecond;
      const double rho = std::pow(kOverall / (1.5 * t), 2) * std::pow(in_.x_start, 3) /
                         std::pow(kMe, 4);
      state[iphi_]     = std::log(rho);
    }
  }

  /** The derivatives of the state at x. */
  void Derivs(double x, const double* state, double* dstate) {
    Unpack(state);
    const double z          = state[iz_];
    const double r          = x / z;
    const Plasma pl         = PlasmaAt(r);
    const Qed qed           = in_.qed ? QedAt(x, z, pl) : Qed{};
    const double z4         = z * z * z * z;
    const double rho_photon = kPi * kPi / 15.0 * z4;
    const double rho_e      = pl.rho * z4 + qed.drho; /* with the QED correction */
    double rho_nu           = 0.0;
    for (int m = 0; m < n_; ++m) {
      rho_nu += w3_[m] * (rho_[m](0, 0).real() + rho_[m](1, 1).real() + rho_[m](2, 2).real());
    }
    rho_nu         /= kPi * kPi;
    double rho_phi  = 0.0;
    if (reheating_) {
      rho_phi = x * std::exp(state[iphi_]);
    }
    const double rho_tot = rho_photon + rho_e + rho_nu + rho_phi + OtherRho(x);
    const double norm    = kOverall / std::sqrt(rho_tot);
    norm_                = norm;
    rho_tot_             = rho_tot;
    nu_potential_        = 0.0;

    /* The potentials: charged leptons and the neutrinos themselves. */
    Mat3 potential;
    if (in_.matter_potential) {
      const double ldf = kLepton / std::pow(x, 6);
      /* The electrons' density and pressure with their thermal mass, as FortEPiaNO's
         ftqed_e_mth_leptondens. */
      const Plasma thermal = in_.qed ? PlasmaAt(r, qed.dme2 / (z * z)) : pl;
      potential(0, 0)      = ldf * (thermal.rho + thermal.pressure) * z4;
      Mat3 nu_density;
      for (int m = 0; m < n_; ++m) {
        AddScaled(&nu_density, w3_[m] / (kPi * kPi), rho_[m]);
      }
      AddScaled(&potential, ldf * 4.0 / 3.0 * (1.0 - kSin2W), nu_density);
      nu_potential_ = ldf * 4.0 / 3.0 * (1.0 - kSin2W) / (kPi * kPi);
    }

    if (in_.nue_diagonal || in_.nue_offdiagonal) {
      UpdateKernels(x, z, x * x + qed.dme2);
    }
    if (in_.nunu) {
      PrepareNunu();
    }
    const double commutator_factor = x * x / (kMe * kMe * kMe);
    ParallelFor(n_, [&](int m) {
      const double y = y_[m];
      Mat3 h         = (1.0 / (2.0 * y)) * mass_matrix_;
      AddScaled(&h, y, potential);
      h_[m]           = h;
      const Mat3 comm = h * rho_[m] - rho_[m] * h;
      Mat3 drho;
      for (int k = 0; k < 9; ++k) {
        drho.a[k] = Complex(0.0, -commutator_factor) * comm.a[k];
      }
      if (in_.nue_diagonal || in_.nue_offdiagonal) {
        Mat3 ct         = Collisions(m);
        const double cf = kCollision / (y * y * x * x * x * x);
        for (int i = 0; i < 3; ++i) {
          for (int j = 0; j < 3; ++j) {
            const bool keep = i == j ? in_.nue_diagonal : in_.nue_offdiagonal;
            if (keep) {
              drho(i, j) += cf * ct(i, j);
            }
          }
        }
      }
      if (in_.nunu) {
        AddScaled(&drho, kCollision / (y * y * x * x * x * x), NunuCollisions(m));
      }
      dunnorm_[m]          = drho;
      drho                 = norm * drho;
      double* d            = dstate + kPerNode * m;
      const double inv_feq = 1.0 / feq_[m];
      d[0]                 = drho(0, 0).real() * inv_feq;
      d[1]                 = drho(1, 1).real() * inv_feq;
      d[2]                 = drho(2, 2).real() * inv_feq;
      d[3]                 = drho(0, 1).real() * inv_feq;
      d[4]                 = drho(0, 1).imag() * inv_feq;
      d[5]                 = drho(0, 2).real() * inv_feq;
      d[6]                 = drho(0, 2).imag() * inv_feq;
      d[7]                 = drho(1, 2).real() * inv_feq;
      d[8]                 = drho(1, 2).imag() * inv_feq;
    });
    double nudrho = 0.0;
    for (int m = 0; m < n_; ++m) {
      const Mat3& d  = dunnorm_[m];
      nudrho        += w3_[m] * norm * (d(0, 0).real() + d(1, 1).real() + d(2, 2).real());
    }
    nudrho /= kPi * kPi;

    /* The photons: energy conservation of the plasma (FortEPiaNO's notes, dz/dx), and w, the
       same with relativistic electrons. After a reheating the scalar heats both. */
    const double den  = r * r * pl.j2 + pl.j4 + 2.0 * kPi * kPi / 15.0 + qed.g2;
    const double denw = j4_zero_ + 2.0 * kPi * kPi / 15.0 + qed.g2;
    double num        = r * pl.j2 + qed.g1;
    double numw       = qed.g1;
    if (reheating_) {
      const double dlnphi  = -x * gamma_ * norm / (kMe * kMe);
      dstate[iphi_]        = dlnphi;
      const double heat    = x * std::exp(state[iphi_]) * dlnphi / (2.0 * z * z * z);
      num                 -= heat;
      numw                -= heat;
    }
    dstate[iz_] = num / den - nudrho / (2.0 * z * z * z * den);
    dstate[iw_] = numw / denw - nudrho / (2.0 * z * z * z * denw);
    den_        = den;
    denw_       = denw;
  }

  /** The Jacobian of Derivs at (x, state), whose derivatives are f: row-major, jac[i * neq + j]
   *  = d f_i / d state_j. The rho columns are analytic: every term of the right-hand side is a
   *  product of node matrices, so its derivative with respect to node k needs only the kernels
   *  at (i, k) and the partner sums that Derivs caches. They are formed for the nine complex
   *  matrix units at node k, which the terms are linear in, combined into the nine real
   *  directions of a Hermitian perturbation, and only then given their adjoints. The z and
   *  ln rho_phi columns are differenced (one right-hand side each); nothing depends on w. */
  void Jacobian(double x, const double* state, const double* f, double* jac) {
    const auto n = static_cast<std::size_t>(neq_);
    std::vector<double> scratch(n);
    Derivs(x, state, scratch.data()); /* fills the caches at this point */
    std::fill(jac, jac + n * n, 0.0);
    const double z          = state[iz_];
    const double commutator = x * x / (kMe * kMe * kMe);
    const double x4         = x * x * x * x;
    const double dnorm_drho = -norm_ / (2.0 * rho_tot_); /* per unit of rho_tot */
    ParallelFor(n_, [&](int k) {
      std::array<std::vector<Mat3>, 9> com; /* commutator part, per unit */
      std::array<std::vector<Mat3>, 9> lin; /* collision part, before its adjoint */
      for (auto& v : com) {
        v.resize(n_);
      }
      for (auto& v : lin) {
        v.resize(n_);
      }
      std::vector<int> stamp;
      int generation = 0;
      for (int u = 0; u < 9; ++u) {
        Mat3 e;
        e.a[u] = feq_[k]; /* rho_k moves by feq_k times the unit (u / 3, u % 3) */
        for (int i = 0; i < n_; ++i) {
          /* commutator: -i c ([dH_i, rho_i] + delta_ik [H_i, E]) */
          Mat3 dh = (y_[i] * nu_potential_ * w3_[k]) * e;
          Mat3 c  = dh * rho_[i] - rho_[i] * dh;
          if (i == k) {
            c = c + (h_[i] * e - e * h_[i]);
          }
          Mat3 cc;
          for (int q = 0; q < 9; ++q) {
            cc.a[q] = Complex(0.0, -commutator) * c.a[q];
          }
          com[u][i] = cc;
          lin[u][i] = (kCollision / (y_[i] * y_[i] * x4)) * CollisionsDerivative(i, k, e);
        }
      }
      if (in_.nunu) {
        std::array<Mat3, 9> units;
        for (int i = 0; i < n_; ++i) {
          NunuDerivativeUnits(i, k, &units, &stamp, &generation);
          const double cf = kCollision / (y_[i] * y_[i] * x4);
          for (int u = 0; u < 9; ++u) {
            AddScaled(&lin[u][i], cf, units[u]);
          }
        }
      }
      /* The nine real directions: the diagonal units, then Re and Im of (0,1), (0,2), (1,2). */
      static constexpr int kUpper[3][2] = {{0, 1}, {0, 2}, {1, 2}};
      for (int c = 0; c < 9; ++c) {
        std::vector<Mat3> d(n_);
        double trace_direction = 0.0; /* d tr(rho_k) along this direction, over feq_k */
        for (int i = 0; i < n_; ++i) {
          Mat3 cm;
          Mat3 ln;
          if (c < 3) {
            const int u     = 4 * c; /* (c, c) */
            cm              = com[u][i];
            ln              = lin[u][i];
            trace_direction = 1.0;
          }
          else {
            const int pair = (c - 3) / 2;
            const int ua   = 3 * kUpper[pair][0] + kUpper[pair][1];
            const int ub   = 3 * kUpper[pair][1] + kUpper[pair][0];
            if ((c - 3) % 2 == 0) { /* Re: E_ab + E_ba */
              cm = com[ua][i] + com[ub][i];
              ln = lin[ua][i] + lin[ub][i];
            }
            else { /* Im: i E_ab - i E_ba */
              const Mat3 cd = com[ua][i] - com[ub][i];
              const Mat3 ld = lin[ua][i] - lin[ub][i];
              for (int q = 0; q < 9; ++q) {
                cm.a[q] = Complex(0.0, 1.0) * cd.a[q];
                ln.a[q] = Complex(0.0, 1.0) * ld.a[q];
              }
            }
          }
          Mat3 collision = ln + Adjoint(ln);
          if (!in_.nue_diagonal || !in_.nue_offdiagonal) {
            /* not used in production; the masks of Derivs are not reproduced here */
            class_stop_severe("radau5's analytic Jacobian needs both nu-e switches on");
          }
          d[i] = cm + collision;
        }
        const double dnorm = c < 3 ? dnorm_drho * w3_[k] / (kPi * kPi) * feq_[k] * trace_direction
                                   : 0.0;
        const std::size_t col = static_cast<std::size_t>(kPerNode) * k + c;
        double dnudrho        = 0.0;
        for (int i = 0; i < n_; ++i) {
          const Mat3 total         = dnorm * dunnorm_[i] + norm_ * d[i];
          const double inv         = 1.0 / feq_[i];
          const std::size_t row    = static_cast<std::size_t>(kPerNode) * i;
          jac[(row + 0) * n + col] = total(0, 0).real() * inv;
          jac[(row + 1) * n + col] = total(1, 1).real() * inv;
          jac[(row + 2) * n + col] = total(2, 2).real() * inv;
          jac[(row + 3) * n + col] = total(0, 1).real() * inv;
          jac[(row + 4) * n + col] = total(0, 1).imag() * inv;
          jac[(row + 5) * n + col] = total(0, 2).real() * inv;
          jac[(row + 6) * n + col] = total(0, 2).imag() * inv;
          jac[(row + 7) * n + col] = total(1, 2).real() * inv;
          jac[(row + 8) * n + col] = total(1, 2).imag() * inv;
          dnudrho += w3_[i] * (total(0, 0).real() + total(1, 1).real() + total(2, 2).real());
        }
        dnudrho      /= kPi * kPi;
        double dheat  = 0.0;
        if (reheating_) {
          const double dlnphi                            = -x * gamma_ * dnorm / (kMe * kMe);
          jac[static_cast<std::size_t>(iphi_) * n + col] = dlnphi;
          dheat = x * std::exp(state[iphi_]) * dlnphi / (2.0 * z * z * z);
        }
        jac[static_cast<std::size_t>(iz_) * n + col] = -dheat / den_ -
                                                       dnudrho / (2.0 * z * z * z * den_);
        jac[static_cast<std::size_t>(iw_) * n + col] = -dheat / denw_ -
                                                       dnudrho / (2.0 * z * z * z * denw_);
      }
    });
    /* z and ln rho_phi: one difference each */
    std::vector<double> moved(state, state + n);
    std::vector<double> f_moved(n);
    std::vector<int> scalars = {iz_};
    if (reheating_) {
      scalars.push_back(iphi_);
    }
    for (int j : scalars) {
      const double step = 1.0e-7 * std::max(std::fabs(state[j]), 1.0e-2);
      moved[j]          = state[j] + step;
      Derivs(x, moved.data(), f_moved.data());
      for (std::size_t i = 0; i < n; ++i) {
        jac[i * n + j] = (f_moved[i] - f[i]) / step;
      }
      moved[j] = state[j];
    }
  }

  /** What the stage needs at x: z, w, rho_rad, rho_nu, and f_nue on the nodes. */
  void Sample(double x, const double* state, BbnStageSamples* s) {
    Unpack(state);
    const double z  = state[iz_];
    const Plasma pl = PlasmaAt(x / z);
    const double z4 = z * z * z * z;
    const Qed qed   = in_.qed ? QedAt(x, z, pl) : Qed{};
    double rho_nu   = 0.0;
    for (int m = 0; m < n_; ++m) {
      rho_nu += w3_[m] * (rho_[m](0, 0).real() + rho_[m](1, 1).real() + rho_[m](2, 2).real());
    }
    rho_nu         /= kPi * kPi;
    double rho_rad  = kPi * kPi / 15.0 * z4 + pl.rho * z4 + qed.drho + rho_nu + OtherRho(x);
    if (reheating_) {
      rho_rad += x * std::exp(state[iphi_]);
    }
    s->ln_a.push_back(std::log(x / kElectronMassMeV));
    s->z.push_back(z);
    s->w.push_back(state[iw_]);
    s->rho_rad.push_back(rho_rad);
    s->rho_nu.push_back(rho_nu);
    for (int m = 0; m < n_; ++m) {
      s->f_nue.push_back(std::max(0.0, rho_[m](0, 0).real()));
    }
  }

  double Neff(const double* state) {
    Unpack(state);
    const double z = state[iz_];
    double rho_nu  = 0.0;
    for (int m = 0; m < n_; ++m) {
      rho_nu += w3_[m] * (rho_[m](0, 0).real() + rho_[m](1, 1).real() + rho_[m](2, 2).real());
    }
    rho_nu /= kPi * kPi;
    return std::pow(11.0 / 4.0, 4.0 / 3.0) * 8.0 / 7.0 * rho_nu /
           (kPi * kPi / 15.0 * std::pow(z, 4));
  }

  /** The other species' radiation joins the expansion, placed with the photons' final
   *  comoving temperature z_end (an estimate: see SolveNeutrinoMatrices). */
  void SetOtherRadiationScale(double z_end) {
    z_other_ = z_end;
  }

  /** a^4 rho of the other species at x, in the stage's comoving units: CLASS's a is
   *  a_stage T_cmb / z_end, and R(a) = a^4 rho / rho_gamma,0 there, while the photons'
   *  comoving density today is (pi^2/15) z_end^4. */
  double OtherRho(double x) const {
    if (!in_.other_radiation || !(z_other_ > 0.0)) {
      return 0.0;
    }
    const double a_class = x / kMe * in_.T_cmb * kKelvinInEv / z_other_;
    const double z2      = z_other_ * z_other_;
    return kPi * kPi / 15.0 * z2 * z2 * in_.other_radiation(a_class);
  }

  /** The end of the stage: each flavour's and each mass eigenstate's spectrum, from the
   *  diagonal of rho and of U^+ rho U, and each eigenstate's N_eff. */
  void KernelCounts(NeutrinoMatricesResult* r) const {
    r->kernels_calculated = kernels_calculated_;
    r->kernels_kept       = kernels_kept_;
    r->kernels_line       = kernels_line_;
  }

  void FinalSpectra(const double* state, NeutrinoMatricesResult* r) {
    Unpack(state);
    const double z      = state[iz_];
    const double z4     = z * z * z * z;
    const double scale  = std::pow(11.0 / 4.0, 4.0 / 3.0) * 8.0 / 7.0 / (kPi * kPi) /
                          (kPi * kPi / 15.0 * z4);
    const Mat3 u_dagger = Adjoint(mixing_);
    r->mass_offdiagonal = 0.0;
    for (int i = 0; i < 3; ++i) {
      r->f_flavour[i].assign(n_, 0.0);
      r->f_mass[i].assign(n_, 0.0);
      r->neff_mass[i] = 0.0;
    }
    for (int m = 0; m < n_; ++m) {
      const Mat3 rho_mass = u_dagger * rho_[m] * mixing_;
      double diagonal     = 0.0;
      for (int i = 0; i < 3; ++i) {
        r->f_flavour[i][m]  = rho_[m](i, i).real();
        r->f_mass[i][m]     = rho_mass(i, i).real();
        r->neff_mass[i]    += scale * w3_[m] * rho_mass(i, i).real();
        diagonal            = std::max(diagonal, std::fabs(rho_mass(i, i).real()));
      }
      for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
          r->mass_offdiagonal = std::max(r->mass_offdiagonal, std::abs(rho_mass(i, j)) / diagonal);
        }
      }
    }
    r->z_end = z;
  }

 private:
  void SetMassMatrix() {
    if (!in_.oscillations) {
      return;
    }
    const double t12 = std::asin(std::sqrt(in_.sin2_theta12));
    const double t13 = std::asin(std::sqrt(in_.sin2_theta13));
    const double t23 = std::asin(std::sqrt(in_.sin2_theta23));
    /* R^{ij}: cos on ii and jj, sin at (i, j), -sin at (j, i); U = R23 R13 R12. */
    const auto rotation = [](int i, int j, double t) {
      Mat3 r;
      for (int k = 0; k < 3; ++k) {
        r(k, k) = 1.0;
      }
      r(i, i) = std::cos(t);
      r(j, j) = std::cos(t);
      r(i, j) = std::sin(t);
      r(j, i) = -std::sin(t);
      return r;
    };
    const Mat3 u = rotation(1, 2, t23) * rotation(0, 2, t13) * rotation(0, 1, t12);
    Mat3 masses;
    masses(1, 1) = in_.dm21;
    masses(2, 2) = in_.dm31;
    mass_matrix_ = u * masses * Adjoint(u);
    mixing_      = u;
  }

  double InitialZ() const {
    /* From T = 10 m_mu, where z = 1, to x_start with the plasma and three neutrinos in
       equilibrium (FortEPiaNO's zin_solver without muons). RK4 in ln x. */
    const double x0 = 0.1 * kMe / kMmu;
    if (in_.x_start <= x0) {
      return 1.0;
    }
    const bool qed  = in_.qed;
    const auto dzdx = [qed](double x, double z) {
      const double r   = x / z;
      const Plasma pl  = PlasmaAt(r);
      const Qed q      = qed ? QedAt(x, z, pl) : Qed{};
      const double den = r * r * pl.j2 + pl.j4 + q.g2 +
                         2.0 * kPi * kPi / 15.0 * (1.0 + 0.875 * 3.0);
      return (r * pl.j2 + q.g1) / den;
    };
    const int steps = 4000;
    const double h  = std::log(in_.x_start / x0) / steps;
    double lx       = std::log(x0);
    double z        = 1.0;
    for (int k = 0; k < steps; ++k) {
      const auto f     = [&](double l, double zz) { return std::exp(l) * dzdx(std::exp(l), zz); };
      const double k1  = f(lx, z);
      const double k2  = f(lx + 0.5 * h, z + 0.5 * h * k1);
      const double k3  = f(lx + 0.5 * h, z + 0.5 * h * k2);
      const double k4  = f(lx + h, z + h * k3);
      z               += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
      lx              += h;
    }
    return z;
  }

  void Unpack(const double* state) {
    for (int m = 0; m < n_; ++m) {
      const double* s = state + kPerNode * m;
      const double f  = feq_[m];
      Mat3& r         = rho_[m];
      r(0, 0)         = s[0] * f;
      r(1, 1)         = s[1] * f;
      r(2, 2)         = s[2] * f;
      r(0, 1)         = Complex(s[3], s[4]) * f;
      r(0, 2)         = Complex(s[5], s[6]) * f;
      r(1, 2)         = Complex(s[7], s[8]) * f;
      r(1, 0)         = std::conj(r(0, 1));
      r(2, 0)         = std::conj(r(0, 2));
      r(2, 1)         = std::conj(r(1, 2));
    }
  }

  /** At x, with the electrons' squared comoving mass m2 = x^2 + delta m_e^2. */
  const Kinematics& KinematicsAt(double x, double m2) {
    for (const auto& k : kinematics_) {
      if (k.x == x && k.m2 == m2) {
        return k;
      }
    }
    Kinematics& k        = kinematics_[next_kinematics_];
    next_kinematics_     = (next_kinematics_ + 1) % static_cast<int>(kinematics_.size());
    const std::size_t n3 = static_cast<std::size_t>(n_) * n_ * n_;
    k.sc_pi2.assign(n3, 0.0);
    k.sc_pi1.assign(n3, 0.0);
    k.sc_e2.assign(n3, 0.0);
    k.sc_e4.assign(n3, 0.0);
    const std::size_t na = static_cast<std::size_t>(n_) * n_ * an_slots_;
    k.an_pi2_14.assign(na, 0.0);
    k.an_pi2_13.assign(na, 0.0);
    k.an_pi1.assign(na, 0.0);
    k.an_e3.assign(na, 0.0);
    k.an_e4.assign(na, 0.0);
    const double x2 = m2;
    ParallelFor(n_, [&](int i1) {
      const double y1 = y_[i1];
      for (int j = 0; j < n_; ++j) {
        for (int e = 0; e < n_; ++e) {
          const std::size_t idx = (static_cast<std::size_t>(i1) * n_ + j) * n_ + e;
          /* scattering: neutrino partner y3 = y_j, electron y2 = y_e */
          {
            const double y2 = y_[e];
            const double y3 = y_[j];
            const double e2 = std::sqrt(x2 + y2 * y2);
            const double e4 = y1 + e2 - y3;
            if (e4 * e4 >= x2) {
              const double y4 = std::sqrt(e4 * e4 - x2);
              if (!(y1 > y2 + y3 + y4 || y2 > y1 + y3 + y4 || y3 > y1 + y2 + y4 ||
                    y4 > y1 + y2 + y3)) {
                double p14 = 0.0;
                double p12 = 0.0;
                DolgovPi2Scattering(y1, y2, y3, y4, e2, e4, &p14, &p12);
                const double weight = w0_[j] * w0_[e] * y2 / e2;
                k.sc_pi2[idx]       = weight * (p14 + p12);
                k.sc_pi1[idx]       = weight * (-2.0 * x2) * DolgovPi1Scattering(y1, y2, y3, y4);
                k.sc_e2[idx]        = e2;
                k.sc_e4[idx]        = e4;
              }
            }
          }
          /* annihilation on the nodes: neutrino partner y2 = y_j, electron y3 = y_e */
          if (an_t_.empty()) {
            const double y3 = y_[e];
            const double e3 = std::sqrt(x2 + y3 * y3);
            AddAnnihilation(&k,
                            (static_cast<std::size_t>(i1) * n_ + j) * an_slots_ + e,
                            x2,
                            y1,
                            y_[j],
                            y3,
                            e3,
                            y1 + y_[j] - e3,
                            w0_[j] * w0_[e] * y3 / e3);
          }
        }
        if (!an_t_.empty()) {
          AnnihilationOnPieces(&k, (static_cast<std::size_t>(i1) * n_ + j) * an_slots_, x2, y1, j);
        }
      }
    });
    k.x  = x;
    k.m2 = m2;
    return k;
  }

  /** One electron point of annihilation nu(y1) nu(y2) -> e(y3) e(y4) at slot idx, with the
   *  quadrature weight (the partner's included) and the phase-space factor in weight. */
  static void AddAnnihilation(Kinematics* k,
                              std::size_t idx,
                              double x2,
                              double y1,
                              double y2,
                              double y3,
                              double e3,
                              double e4,
                              double weight) {
    if (!(e4 * e4 >= x2 && e4 > 0.0)) {
      return;
    }
    const double y4 = std::sqrt(e4 * e4 - x2);
    if (y1 > y2 + y3 + y4 || y2 > y1 + y3 + y4 || y3 > y1 + y2 + y4 || y4 > y1 + y2 + y3) {
      return;
    }
    double p14 = 0.0;
    double p13 = 0.0;
    DolgovPi2Annihilation(y1, y2, y3, y4, e3, e4, &p14, &p13);
    k->an_pi2_14[idx] = weight * p14;
    k->an_pi2_13[idx] = weight * p13;
    k->an_pi1[idx]    = weight * x2 * DolgovPi1Annihilation(y1, y2, y3, y4);
    k->an_e3[idx]     = e3;
    k->an_e4[idx]     = e4;
  }

  /** The electron integral of annihilation nu(y1) nu(y_j) -> e(y3) e(y4) with its own
   *  Gauss-Legendre rule on each smooth piece (fortepiano-opt's lopt_ann_quad, 18 Dec 2026).
   *  On the neutrino nodes the integral ends between two nodes (where y4 = 0) and has two
   *  kinks, which gave the collision terms their 1/N^2 error (9.3/N^2 in N_eff at T_RH = 3 MeV,
   *  0.9/N^2 with this rule). With S = y1 + y2, D = |y1 - y2| and sig = S sqrt(1 - m^2/(y1 y2)),
   *  the reaction needs y3 + y4 >= D and the kinematic functions have kinks where |y3 - y4| =
   *  D; both happen at y3 = q1, q2 = |sig -+ D|/2. If sig >= D all of 0 < y3 < y3max is allowed,
   *  with kinks at q1 and q2, and the piece above q2 is integrated over y4 from 0 to q1 (dE3 =
   *  dE4), where it is regular at its end; otherwise only q1 < y3 < q2 is. Nothing for
   *  y1 y2 <= m^2. Slots from base: an_t_.size() per piece. */
  void AnnihilationOnPieces(Kinematics* k, std::size_t base, double x2, double y1, int j) const {
    const double y2 = y_[j];
    if (!(y1 * y2 > x2)) {
      return;
    }
    const double S   = y1 + y2;
    const double D   = std::fabs(y1 - y2);
    const double sig = S * std::sqrt(1.0 - x2 / (y1 * y2));
    const double q1  = 0.5 * std::fabs(sig - D);
    const double q2  = 0.5 * (sig + D);
    struct Piece {
      double lo, hi;
      bool over_y4;
    };
    std::array<Piece, 3> pieces{};
    int count = 0;
    if (sig >= D) {
      pieces = {Piece{0.0, q1, false}, Piece{q1, q2, false}, Piece{0.0, q1, true}};
      count  = 3;
    }
    else {
      pieces[0] = Piece{q1, q2, false};
      count     = 1;
    }
    const auto points = static_cast<int>(an_t_.size());
    for (int p = 0; p < count; ++p) {
      const double width = pieces[p].hi - pieces[p].lo;
      if (width <= 1.0e-14 * S) {
        continue;
      }
      for (int g = 0; g < points; ++g) {
        const std::size_t idx = base + static_cast<std::size_t>(p) * points + g;
        const double q        = pieces[p].lo + width * an_t_[g];
        const double weight   = w0_[j] * width * an_w_[g];
        if (pieces[p].over_y4) {
          /* q is y4: E3 = S - E4, and y3 dy3/E3 = y4 dy4/E4 */
          const double e4 = std::sqrt(q * q + x2);
          const double e3 = S - e4;
          if (!(e3 > 0.0 && e3 * e3 >= x2)) {
            continue;
          }
          AddAnnihilation(k, idx, x2, y1, y2, std::sqrt(e3 * e3 - x2), e3, e4, weight * q / e4);
        }
        else {
          const double e3 = std::sqrt(q * q + x2);
          AddAnnihilation(k, idx, x2, y1, y2, q, e3, S - e3, weight * q / e3);
        }
      }
    }
  }

  void UpdateKernels(double x, double z, double m2) {
    if (kernels_.x == x && kernels_.z == z) {
      return;
    }
    if (in_.kernel_reuse > 0.0 && ReuseKernels(x, z, m2)) {
      return;
    }
    CalculateKernels(x, z, m2);
    kernels_calculated_ += 1;
    if (in_.kernel_reuse > 0.0) {
      KeepKernels();
    }
  }

  /** The kernels at (x, z) from those kept at x (NeutrinoMatricesInput::kernel_reuse): a kept
   *  set of the same z, or the straight line through the two kept sets. At a fixed x the
   *  kernels are functions of z alone, m2 being one of x and z. The straight line is not taken
   *  beyond twice the distance of the two sets from either of them: the calculated kernels
   *  carry rounding errors of about 1e-8 in the rows of the lowest momenta, from cancellations
   *  in the kinematics, which a longer extrapolation amplifies (fortepiano-opt, 18 December
   *  2026: its 1 MeV runs then took more Newton iterations and steps). */
  bool ReuseKernels(double x, double z, double m2) {
    constexpr double kMaxRatio  = 2.0;
    constexpr double kMassLine  = 1.0e-9;
    kernel_clock_              += 1;
    KernelSlot* slot            = nullptr;
    for (auto& s : kernel_slots_) {
      if (s.count > 0 && s.x == x) {
        slot = &s;
      }
    }
    if (slot == nullptr) {
      return false;
    }
    slot->last_use = kernel_clock_;
    for (int p = 0; p < slot->count; ++p) {
      if (slot->sets[p].z == z && slot->sets[p].m2 == m2) {
        kernels_       = slot->sets[p];
        kernels_kept_ += 1;
        return true;
      }
    }
    if (slot->count < 2) {
      return false;
    }
    const Kernels& a  = slot->sets[0];
    const Kernels& b  = slot->sets[1];
    const double base = b.z - a.z;
    const double far  = std::max(std::fabs(z - a.z), std::fabs(z - b.z));
    if (base == 0.0 || far > in_.kernel_reuse * std::fabs(z) || far > kMaxRatio * std::fabs(base)) {
      return false;
    }
    const double t = (z - a.z) / base;
    if (std::fabs(m2 - (a.m2 + t * (b.m2 - a.m2))) > kMassLine * (x * x + std::fabs(m2 - x * x))) {
      return false;
    }
    const auto line =
        [t](const std::vector<double>& u, const std::vector<double>& v, std::vector<double>* out) {
          out->resize(u.size());
          for (std::size_t p = 0; p < u.size(); ++p) {
            (*out)[p] = u[p] + t * (v[p] - u[p]);
          }
        };
    line(a.sc_a_gain, b.sc_a_gain, &kernels_.sc_a_gain);
    line(a.sc_a_loss, b.sc_a_loss, &kernels_.sc_a_loss);
    line(a.sc_b_gain, b.sc_b_gain, &kernels_.sc_b_gain);
    line(a.sc_b_loss, b.sc_b_loss, &kernels_.sc_b_loss);
    line(a.ll_gain, b.ll_gain, &kernels_.ll_gain);
    line(a.ll_loss, b.ll_loss, &kernels_.ll_loss);
    line(a.rr_gain, b.rr_gain, &kernels_.rr_gain);
    line(a.rr_loss, b.rr_loss, &kernels_.rr_loss);
    line(a.lr_gain, b.lr_gain, &kernels_.lr_gain);
    line(a.lr_loss, b.lr_loss, &kernels_.lr_loss);
    kernels_.x     = x;
    kernels_.z     = z;
    kernels_.m2    = m2;
    kernels_line_ += 1;
    return true;
  }

  /** Keeps the kernels just calculated: in the slot of their x, replacing the kept set whose
   *  z is further away, or in a new slot for the x used least recently. */
  void KeepKernels() {
    KernelSlot* slot = nullptr;
    for (auto& s : kernel_slots_) {
      if (s.count > 0 && s.x == kernels_.x) {
        slot = &s;
      }
    }
    if (slot == nullptr) {
      slot = kernel_slots_.data();
      for (auto& s : kernel_slots_) {
        if (s.count == 0) {
          slot = &s;
          break;
        }
        if (s.last_use < slot->last_use) {
          slot = &s;
        }
      }
      slot->x        = kernels_.x;
      slot->count    = 0;
      slot->last_use = kernel_clock_;
    }
    if (slot->count < 2) {
      slot->sets[slot->count]  = kernels_;
      slot->count             += 1;
      return;
    }
    const double z = kernels_.z;
    const int p    = std::fabs(z - slot->sets[0].z) > std::fabs(z - slot->sets[1].z) ? 0 : 1;
    slot->sets[p]  = kernels_;
  }

  /** The kernels at (x, z), with m2 = x^2 + delta m_e^2: the kinematics summed over the
   *  electron momentum with the electron distributions. */
  void CalculateKernels(double x, double z, double m2) {
    const Kinematics& k  = KinematicsAt(x, m2);
    const std::size_t n2 = static_cast<std::size_t>(n_) * n_;
    for (auto* v : {&kernels_.sc_a_gain,
                    &kernels_.sc_a_loss,
                    &kernels_.sc_b_gain,
                    &kernels_.sc_b_loss,
                    &kernels_.ll_gain,
                    &kernels_.ll_loss,
                    &kernels_.rr_gain,
                    &kernels_.rr_loss,
                    &kernels_.lr_gain,
                    &kernels_.lr_loss}) {
      v->assign(n2, 0.0);
    }
    /* The incoming electron's distribution depends on its own momentum only. */
    std::vector<double> f_electron(n_);
    for (int e = 0; e < n_; ++e) {
      f_electron[e] = FermiDirac(std::sqrt(m2 + y_[e] * y_[e]) / z);
    }
    ParallelFor(n_, [&](int row) {
      for (std::size_t p = static_cast<std::size_t>(row) * n_;
           p < static_cast<std::size_t>(row + 1) * n_;
           ++p) {
        double sag = 0.0;
        double sal = 0.0;
        double sbg = 0.0;
        double sbl = 0.0;
        double llg = 0.0;
        double lll = 0.0;
        double rrg = 0.0;
        double rrl = 0.0;
        double lrg = 0.0;
        double lrl = 0.0;
        for (int e = 0; e < n_; ++e) {
          const std::size_t idx = p * n_ + e;
          if (k.sc_e2[idx] > 0.0) {
            const double f2    = f_electron[e]; /* E2 = sqrt(m2 + y_e^2): the electron's alone */
            const double f4    = FermiDirac(k.sc_e4[idx] / z);
            const double gain  = f4 * (1.0 - f2);
            const double loss  = f2 * (1.0 - f4);
            sag               += k.sc_pi2[idx] * gain;
            sal               += k.sc_pi2[idx] * loss;
            sbg               += k.sc_pi1[idx] * gain;
            sbl               += k.sc_pi1[idx] * loss;
          }
        }
        for (int e = 0; e < an_slots_; ++e) {
          const std::size_t idx = p * an_slots_ + e;
          if (k.an_e3[idx] > 0.0) {
            const double f3    = FermiDirac(k.an_e3[idx] / z);
            const double f4    = FermiDirac(k.an_e4[idx] / z);
            const double gain  = f3 * f4;
            const double loss  = (1.0 - f3) * (1.0 - f4);
            llg               += k.an_pi2_14[idx] * gain;
            lll               += k.an_pi2_14[idx] * loss;
            rrg               += k.an_pi2_13[idx] * gain;
            rrl               += k.an_pi2_13[idx] * loss;
            lrg               += k.an_pi1[idx] * gain;
            lrl               += k.an_pi1[idx] * loss;
          }
        }
        kernels_.sc_a_gain[p] = sag;
        kernels_.sc_a_loss[p] = sal;
        kernels_.sc_b_gain[p] = sbg;
        kernels_.sc_b_loss[p] = sbl;
        kernels_.ll_gain[p]   = llg;
        kernels_.ll_loss[p]   = lll;
        kernels_.rr_gain[p]   = rrg;
        kernels_.rr_loss[p]   = rrl;
        kernels_.lr_gain[p]   = lrg;
        kernels_.lr_loss[p]   = lrl;
      }
    });
    kernels_.x  = x;
    kernels_.z  = z;
    kernels_.m2 = m2;
  }

  /** The unnormalised nu-e collision term I^u of node i1 (FortEPiaNO's notes, I_sc + I_ann),
   *  summed over the partner first so that each matrix product is taken once:
   *  F_sc = P [G^a r3 G^b (1-r1) + h.c.] - Q [r1 G^b (1-r3) G^a + h.c.], and
   *  F_ann = P [G^a (1-r2) G^b (1-r1) + h.c.] - Q [G^a r2 G^b r1 + h.c.]. */
  Mat3 Collisions(int i1) {
    const Mat3& r1 = rho_[i1];
    Mat3 sc_a_gain;
    Mat3 sc_a_loss;
    Mat3 sc_b_gain;
    Mat3 sc_b_loss;
    Mat3 ll_gain;
    Mat3 ll_loss;
    Mat3 rr_gain;
    Mat3 rr_loss;
    Mat3 lr_gain;
    Mat3 lr_loss;
    for (int j = 0; j < n_; ++j) {
      const std::size_t p = static_cast<std::size_t>(i1) * n_ + j;
      const Mat3& r       = rho_[j];
      const Mat3 one_r    = OneMinus(r);
      /* scattering, partner r3 = r */
      AddScaled(&sc_a_gain, kernels_.sc_a_gain[p], Sandwich(kGL, r, kGL) + Sandwich(kGRv, r, kGRv));
      AddScaled(&sc_a_loss,
                kernels_.sc_a_loss[p],
                Sandwich(kGL, one_r, kGL) + Sandwich(kGRv, one_r, kGRv));
      AddScaled(&sc_b_gain, kernels_.sc_b_gain[p], Sandwich(kGRv, r, kGL) + Sandwich(kGL, r, kGRv));
      AddScaled(&sc_b_loss,
                kernels_.sc_b_loss[p],
                Sandwich(kGL, one_r, kGRv) + Sandwich(kGRv, one_r, kGL));
      /* annihilation, partner r2 = r */
      AddScaled(&ll_gain, kernels_.ll_gain[p], Sandwich(kGL, one_r, kGL));
      AddScaled(&ll_loss, kernels_.ll_loss[p], Sandwich(kGL, r, kGL));
      AddScaled(&rr_gain, kernels_.rr_gain[p], Sandwich(kGRv, one_r, kGRv));
      AddScaled(&rr_loss, kernels_.rr_loss[p], Sandwich(kGRv, r, kGRv));
      AddScaled(&lr_gain,
                kernels_.lr_gain[p],
                Sandwich(kGRv, one_r, kGL) + Sandwich(kGL, one_r, kGRv));
      AddScaled(&lr_loss, kernels_.lr_loss[p], Sandwich(kGRv, r, kGL) + Sandwich(kGL, r, kGRv));
    }
    const Mat3 one_r1 = OneMinus(r1);
    /* gain X + X^dag with X = S (1 - r1); loss Y + Y^dag with Y = r1 S' for scattering,
       V = S' r1 for annihilation. */
    nue_a_[i1]         = sc_a_gain + sc_b_gain + ll_gain + rr_gain + lr_gain;
    nue_b_[i1]         = sc_a_loss + sc_b_loss;
    nue_c_[i1]         = ll_loss + rr_loss + lr_loss;
    const Mat3 gain_x  = nue_a_[i1] * one_r1;
    const Mat3 loss_sc = r1 * nue_b_[i1];
    const Mat3 loss_an = nue_c_[i1] * r1;
    return (gain_x + Adjoint(gain_x)) - (loss_sc + Adjoint(loss_sc)) - (loss_an + Adjoint(loss_an));
  }

  void BuildNunuKinematics() {
    const std::size_t n3 = static_cast<std::size_t>(n_) * n_ * n_;
    nunu_.pi12.assign(n3, 0.0);
    nunu_.pi14.assign(n3, 0.0);
    nunu_.t.assign(n3, 0.0);
    nunu_.node.assign(n3, -1);
    nunu_.by_node.assign(static_cast<std::size_t>(n_) * n_, {});
    for (int i1 = 0; i1 < n_; ++i1) {
      for (int i2 = 0; i2 < n_; ++i2) {
        for (int i3 = 0; i3 < n_; ++i3) {
          const double y1 = y_[i1];
          const double y2 = y_[i2];
          const double y3 = y_[i3];
          const double y4 = y1 + y2 - y3;
          /* FortEPiaNO counts no contribution from a y4 off the grid. */
          if (y4 < y_.front() || y4 > y_.back() || y1 > y2 + y3 + y4 || y2 > y1 + y3 + y4 ||
              y3 > y1 + y2 + y4 || y4 > y1 + y2 + y3) {
            continue;
          }
          /* The node below y4: the last one strictly below, or the first. */
          int k = 0;
          while (k + 1 < n_ && y4 > y_[k + 1]) {
            ++k;
          }
          if (k > n_ - 2) {
            continue;
          }
          const std::size_t idx = (static_cast<std::size_t>(i1) * n_ + i2) * n_ + i3;
          double p14            = 0.0;
          double p12            = 0.0;
          DolgovPi2Scattering(y1, y2, y3, y4, y2, y4, &p14, &p12);
          const double weight = w0_[i2] * w0_[i3] / 4.0;
          nunu_.pi12[idx]     = weight * p12;
          nunu_.pi14[idx]     = weight * p14;
          nunu_.node[idx]     = k;
          nunu_.t[idx]        = (y4 - y_[k]) / (y_[k + 1] - y_[k]);
          nunu_.by_node[static_cast<std::size_t>(i1) * n_ + k].push_back(i2 * n_ + i3);
          nunu_.by_node[static_cast<std::size_t>(i1) * n_ + k + 1].push_back(i2 * n_ + i3);
        }
      }
    }
  }

  /** ln(1/f - 1) of the diagonal entries at the nodes, for the interpolation at y4. */
  void PrepareNunu() {
    g_.resize(static_cast<std::size_t>(n_) * 3);
    g_ok_.resize(static_cast<std::size_t>(n_) * 3);
    for (int m = 0; m < n_; ++m) {
      for (int a = 0; a < 3; ++a) {
        const double f   = rho_[m](a, a).real();
        const bool ok    = f > 1.0e-250 && f < 1.0;
        g_ok_[3 * m + a] = ok ? 1 : 0;
        g_[3 * m + a]    = ok ? std::log(1.0 / f - 1.0) : 0.0;
      }
    }
  }

  /** rho at y4 between nodes k and k + 1 (fraction t), as fortepiano-opt interpolates it: the
   *  diagonal linear in ln(1/f - 1), exact for a Fermi-Dirac spectrum of any temperature, and
   *  otherwise linear in f over the Fermi-Dirac spectrum at T = 1/a; the off-diagonal entries
   *  linear. */
  Mat3 RhoAt(int k, double t, double y4) const {
    const Mat3& r0 = rho_[k];
    const Mat3& r1 = rho_[k + 1];
    Mat3 r;
    for (int a = 0; a < 3; ++a) {
      if (g_ok_[3 * k + a] != 0 && g_ok_[3 * (k + 1) + a] != 0) {
        const double g = g_[3 * k + a] + t * (g_[3 * (k + 1) + a] - g_[3 * k + a]);
        r(a, a)        = 1.0 / (std::exp(g) + 1.0);
      }
      else {
        const double q0 = r0(a, a).real() / feq_[k];
        const double q1 = r1(a, a).real() / feq_[k + 1];
        r(a, a)         = (q0 + t * (q1 - q0)) * FermiDirac(y4);
      }
    }
    for (int a = 0; a < 3; ++a) {
      for (int b = a + 1; b < 3; ++b) {
        r(a, b) = r0(a, b) + t * (r1(a, b) - r0(a, b));
        r(b, a) = std::conj(r(a, b));
      }
    }
    return r;
  }

  /** The unnormalised nu-nu collision term of node i1 (FortEPiaNO's notes, I_nunu + I_nunubar
   *  with G_S = 1):
   *    F_sc = (1-r1) r3 [(1-r2) r4 + Tr] - r1 (1-r3) [r2 (1-r4) + Tr]
   *    F_pa = (1-r1)(1-r2) [r4 r3 + Tr] - r1 r2 [(1-r4)(1-r3) + Tr]
   *         + (1-r1) r3 [r4 (1-r2) + Tr] - r1 (1-r3) [(1-r4) r2 + Tr],
   *  each plus its Hermitian conjugate, with Pi_2(y1, y2) and Pi_2(y1, y4). The second
   *  factors are summed over the free momentum first, so that each product with the first
   *  factor is taken once per pair; and they need only r2 r4 and r4 r3, since r4 r2 is the
   *  adjoint of r2 r4. */
  Mat3 NunuCollisions(int i1) {
    const Mat3& r1        = rho_[i1];
    const Mat3 one_r1     = OneMinus(r1);
    const auto with_trace = [](const Mat3& m) {
      Mat3 r            = m;
      const Complex tr  = m(0, 0) + m(1, 1) + m(2, 2);
      r(0, 0)          += tr;
      r(1, 1)          += tr;
      r(2, 2)          += tr;
      return r;
    };
    Mat3 x;
    /* first factors in (y1, y3): sum over y2 */
    for (int i3 = 0; i3 < n_; ++i3) {
      Mat3 gain; /* multiplies (1-r1) r3 */
      Mat3 loss; /* multiplies r1 (1-r3) */
      for (int i2 = 0; i2 < n_; ++i2) {
        const std::size_t idx = (static_cast<std::size_t>(i1) * n_ + i2) * n_ + i3;
        const int k           = nunu_.node[idx];
        if (k < 0) {
          continue;
        }
        const double y4 = y_[i1] + y_[i2] - y_[i3];
        const Mat3 r4   = RhoAt(k, nunu_.t[idx], y4);
        const Mat3& r2  = rho_[i2];
        const Mat3 r2r4 = r2 * r4;
        const Mat3 r4r2 = Adjoint(r2r4);
        /* scattering: (1-r2) r4 = r4 - r2 r4, r2 (1-r4) = r2 - r2 r4 */
        AddScaled(&gain, nunu_.pi12[idx], with_trace(r4 - r2r4));
        AddScaled(&loss, nunu_.pi12[idx], with_trace(r2 - r2r4));
        /* pair, second line: r4 (1-r2) = r4 - r4 r2, (1-r4) r2 = r2 - r4 r2 */
        AddScaled(&gain, nunu_.pi14[idx], with_trace(r4 - r4r2));
        AddScaled(&loss, nunu_.pi14[idx], with_trace(r2 - r4r2));
      }
      const Mat3& r3 = rho_[i3];
      x              = x + one_r1 * r3 * gain - r1 * OneMinus(r3) * loss;
      nn_gn_[static_cast<std::size_t>(i1) * n_ + i3] = gain;
      nn_ln_[static_cast<std::size_t>(i1) * n_ + i3] = loss;
    }
    /* pair, first line, first factors in (y1, y2): sum over y3 */
    for (int i2 = 0; i2 < n_; ++i2) {
      Mat3 gain; /* multiplies (1-r1)(1-r2) */
      Mat3 loss; /* multiplies r1 r2 */
      for (int i3 = 0; i3 < n_; ++i3) {
        const std::size_t idx = (static_cast<std::size_t>(i1) * n_ + i2) * n_ + i3;
        const int k           = nunu_.node[idx];
        if (k < 0) {
          continue;
        }
        const double y4 = y_[i1] + y_[i2] - y_[i3];
        const Mat3 r4   = RhoAt(k, nunu_.t[idx], y4);
        const Mat3& r3  = rho_[i3];
        const Mat3 r4r3 = r4 * r3;
        /* (1-r4)(1-r3) = 1 - r4 - r3 + r4 r3 */
        AddScaled(&gain, nunu_.pi14[idx], with_trace(r4r3));
        AddScaled(&loss, nunu_.pi14[idx], with_trace(OneMinus(r4 + r3 - r4r3)));
      }
      const Mat3& r2 = rho_[i2];
      x              = x + one_r1 * OneMinus(r2) * gain - r1 * r2 * loss;
      nn_gp_[static_cast<std::size_t>(i1) * n_ + i2] = gain;
      nn_lp_[static_cast<std::size_t>(i1) * n_ + i2] = loss;
    }
    return x + Adjoint(x);
  }

  /** The derivative of the collision terms of node i, before their adjoints are added, when
   *  rho_k moves by e (a complex matrix unit times f_eq,k): the nu-e part Y = A (1-r) - r B - C r
   *  of Collisions and the nu-nu part X of NunuCollisions, so that the derivative of the
   *  collision term along a Hermitian direction is dY + dX plus its adjoint. */
  Mat3 CollisionsDerivative(int i, int k, const Mat3& e) const {
    Mat3 result;
    const Mat3& ri   = rho_[i];
    const Mat3 one_r = OneMinus(ri);
    if (in_.nue_diagonal || in_.nue_offdiagonal) {
      const std::size_t p = static_cast<std::size_t>(i) * n_ + k;
      const Mat3 sa       = Sandwich(kGL, e, kGL) + Sandwich(kGRv, e, kGRv);
      const Mat3 sb       = Sandwich(kGRv, e, kGL) + Sandwich(kGL, e, kGRv);
      const Mat3 ll       = Sandwich(kGL, e, kGL);
      const Mat3 rr       = Sandwich(kGRv, e, kGRv);
      Mat3 da             = kernels_.sc_a_gain[p] * sa;
      AddScaled(&da, kernels_.sc_b_gain[p], sb);
      AddScaled(&da, -kernels_.ll_gain[p], ll);
      AddScaled(&da, -kernels_.rr_gain[p], rr);
      AddScaled(&da, -kernels_.lr_gain[p], sb);
      Mat3 db = (-kernels_.sc_a_loss[p]) * sa;
      AddScaled(&db, -kernels_.sc_b_loss[p], sb);
      Mat3 dc = kernels_.ll_loss[p] * ll;
      AddScaled(&dc, kernels_.rr_loss[p], rr);
      AddScaled(&dc, kernels_.lr_loss[p], sb);
      Mat3 dy = da * one_r - ri * db - dc * ri;
      if (i == k) {
        dy = dy - nue_a_[i] * e - e * nue_b_[i] - nue_c_[i] * e;
      }
      result = dy;
    }
    return result;
  }

  static Mat3 WithTrace(const Mat3& m) {
    Mat3 r            = m;
    const Complex tr  = m(0, 0) + m(1, 1) + m(2, 2);
    r(0, 0)          += tr;
    r(1, 1)          += tr;
    r(2, 2)          += tr;
    return r;
  }

  /** out += f W(D), W(M) = M + tr(M) 1, for D with row a = row and column b = col only. */
  static void AddStructured(Mat3* out,
                            const Mat3& f,
                            int a,
                            int b,
                            const std::array<Complex, 3>& row,
                            const std::array<Complex, 3>& col) {
    const Complex trace = row[a] + col[b];
    for (int i = 0; i < 3; ++i) {
      const Complex fa = f(i, a);
      const Complex fc = f(i, 0) * col[0] + f(i, 1) * col[1] + f(i, 2) * col[2];
      for (int j = 0; j < 3; ++j) {
        (*out)(i, j) += fa * row[j] + trace * f(i, j);
      }
      (*out)(i, b) += fc;
    }
  }

  /** out += f W(c U) for the unit U = (a, b). */
  static void AddUnit(Mat3* out, const Mat3& f, int a, int b, double c) {
    if (c == 0.0) {
      return;
    }
    for (int i = 0; i < 3; ++i) {
      (*out)(i, b) += c * f(i, a);
    }
    if (a == b) {
      for (int k = 0; k < 9; ++k) {
        out->a[k] += c * f.a[k];
      }
    }
  }

  /** d r4 = c U when node k moves by f_eq,k times the unit U = (a, b): linear in the entries off
   *  the diagonal, through ln(1/f - 1) (or f / f_FD) on it, with weight 1 - t at the node below
   *  y4 and t at the node above. */
  double R4Scalar(int k0, double t, double y4, int k, int a, int b, const Mat3& r4) const {
    const double weight = k == k0 ? 1.0 - t : t;
    if (a != b) {
      return weight * feq_[k];
    }
    if (g_ok_[3 * k0 + a] != 0 && g_ok_[3 * (k0 + 1) + a] != 0) {
      /* In ln(1/f - 1) the interpolation of small occupations is a geometric mean, whose slope
         t f4 / f_k has no bound as f_k goes to zero. Early in a low reheating the plasma is
         still cold in comoving units (z ~ 0.03 at x = 0.001), and the nodes at large momenta
         hold f ~ exp(-y / z), down to 1e-250. Beside occupations of 6.5e-140 and 1.6e-125 the
         slope was 1e12: Jacobian entries of 1e14 where differences give 1e5, and 33 unstable
         eigenvalues up to 6e7 against one of 1.2. radau5's iteration matrix was then nearly
         singular, or singular where an entry overflowed, as the last bits of the arithmetic
         decided [measured 2026-12-20]. Newton resolves f / f_FD to about rtol min(0.03,
         sqrt(rtol)), 3e-8 at rtol 1e-5, so below 1e-10 f_FD an occupation takes the slope of one
         at 1e-10 f_FD. Above it the slope is exact; the right-hand side is not changed. */
      const double f  = rho_[k](a, a).real();
      const double f4 = r4(a, a).real();
      return feq_[k] * weight * f4 * (1.0 - f4) /
             (std::max(f, kR4OccupationFloor * feq_[k]) * (1.0 - f));
    }
    return feq_[k] * weight * FermiDirac(y4) / feq_[k];
  }

  /** d X of NunuCollisions(i) when rho_k moves by f_eq,k times each of the nine matrix units
   *  (out[3 a + b] for the unit at (a, b)). Only the triples that involve node k are visited,
   *  each once, and r4 and the first factors are formed once per triple for all nine. */
  void NunuDerivativeUnits(
      int i, int k, std::array<Mat3, 9>* out, std::vector<int>* stamp, int* generation) const {
    const Mat3& r1       = rho_[i];
    const Mat3 one_r1    = OneMinus(r1);
    const std::size_t ik = static_cast<std::size_t>(i) * n_ + k;
    std::array<Mat3, 9> e;
    for (int u = 0; u < 9; ++u) {
      e[u].a[u] = feq_[k];
    }
    Mat3 r_first; /* (a): the bracket that multiplies -e when k = i */
    if (i == k) {
      for (int j = 0; j < n_; ++j) {
        const std::size_t ij = static_cast<std::size_t>(i) * n_ + j;
        r_first              = r_first + rho_[j] * nn_gn_[ij] + OneMinus(rho_[j]) * nn_ln_[ij] +
                               OneMinus(rho_[j]) * nn_gp_[ij] + rho_[j] * nn_lp_[ij];
      }
    }
    for (int u = 0; u < 9; ++u) {
      /* (b), (c): k as the first factors' partner */
      Mat3 dx = one_r1 * e[u] * (nn_gn_[ik] - nn_gp_[ik]) + r1 * e[u] * (nn_ln_[ik] - nn_lp_[ik]);
      if (i == k) {
        dx = dx - e[u] * r_first;
      }
      (*out)[u] = dx;
    }
    /* (d), (e), (f): the triples with i2 = k, i3 = k, or r4 from node k, each once */
    if (stamp->size() != static_cast<std::size_t>(n_) * n_) {
      stamp->assign(static_cast<std::size_t>(n_) * n_, 0);
    }
    ++*generation;
    const auto visit = [&](int i2, int i3) {
      const std::size_t pair = static_cast<std::size_t>(i2) * n_ + i3;
      if ((*stamp)[pair] == *generation) {
        return;
      }
      (*stamp)[pair]        = *generation;
      const std::size_t idx = (static_cast<std::size_t>(i) * n_ + i2) * n_ + i3;
      const int k0          = nunu_.node[idx];
      if (k0 < 0) {
        return;
      }
      const bool via_r2 = i2 == k;
      const bool via_r3 = i3 == k;
      const bool via_r4 = k0 == k || k0 + 1 == k;
      const double y4   = y_[i] + y_[i2] - y_[i3];
      const Mat3 r4     = RhoAt(k0, nunu_.t[idx], y4);
      const Mat3& r2    = rho_[i2];
      const Mat3& r3    = rho_[i3];
      const double p12  = nunu_.pi12[idx];
      const double p14  = nunu_.pi14[idx];
      /* The derivatives of the second factors are W(D), W(M) = M + tr(M) 1, with D nonzero only in
         row a and column b for the unit (a, b); and dLn = dGn + (p12 + p14)(s2 - s4) U,
         dLp = dGp - p14 (s4 + s3) U. So f1 dGn - f2 dLn = (f1 - f2) W(Dgn) - f2 W(c U), and
         likewise for the pair line: two structured products per unit, not ten dense ones. */
      const Mat3 g12 = one_r1 * r3 - r1 * OneMinus(r3); /* f1 - f2 */
      const Mat3 f2  = r1 * OneMinus(r3);
      const Mat3 g34 = one_r1 * OneMinus(r2) - r1 * r2; /* f3 - f4 */
      const Mat3 f4  = r1 * r2;
      for (int u = 0; u < 9; ++u) {
        const int a     = u / 3;
        const int b     = u % 3;
        const double s2 = via_r2 ? feq_[k] : 0.0;
        const double s3 = via_r3 ? feq_[k] : 0.0;
        const double s4 = via_r4 ? R4Scalar(k0, nunu_.t[idx], y4, k, a, b, r4) : 0.0;
        std::array<Complex, 3> row{};
        std::array<Complex, 3> col{};
        /* Dgn: row a = (p12 + p14) s4 e_b - p12 s2 r4[b,:] - p14 s4 r2[b,:],
                col b = -p12 s4 r2[:,a] - p14 s2 r4[:,a] */
        for (int j = 0; j < 3; ++j) {
          row[j] = -p12 * s2 * r4(b, j) - p14 * s4 * r2(b, j);
          col[j] = -p12 * s4 * r2(j, a) - p14 * s2 * r4(j, a);
        }
        row[b] += (p12 + p14) * s4;
        AddStructured(&(*out)[u], g12, a, b, row, col);
        AddUnit(&(*out)[u], f2, a, b, -(p12 + p14) * (s2 - s4));
        /* Dgp: row a = p14 s4 r3[b,:], col b = p14 s3 r4[:,a] */
        for (int j = 0; j < 3; ++j) {
          row[j] = p14 * s4 * r3(b, j);
          col[j] = p14 * s3 * r4(j, a);
        }
        AddStructured(&(*out)[u], g34, a, b, row, col);
        AddUnit(&(*out)[u], f4, a, b, p14 * (s4 + s3));
      }
    };
    for (int i3 = 0; i3 < n_; ++i3) {
      visit(k, i3);
    }
    for (int i2 = 0; i2 < n_; ++i2) {
      visit(i2, k);
    }
    for (int pair : nunu_.by_node[ik]) {
      visit(pair / n_, pair % n_);
    }
  }

  NeutrinoMatricesInput in_;
  NunuKinematics nunu_;
  int threads_ = 1;
  std::unique_ptr<Tools::TaskSystem> pool_;

  /** body(i) for i in [0, n), on the pool's threads, interleaved so that the costly and the
   *  cheap indices are shared out evenly. Exceptions come back through the futures. */
  template <typename Body>
  void ParallelFor(int n, const Body& body) {
    if (!pool_ || n < 2) {
      for (int i = 0; i < n; ++i) {
        body(i);
      }
      return;
    }
    const int tasks = std::min(n, threads_);
    std::vector<std::future<void>> done;
    for (int t = 0; t < tasks; ++t) {
      done.push_back(pool_->AsyncTask([&body, t, tasks, n]() {
        for (int i = t; i < n; i += tasks) {
          body(i);
        }
      }));
    }
    for (auto& f : done) {
      f.get();
    }
  }
  /* Cached by Derivs for the Jacobian: the nu-e partner sums (gain A, scattering loss B,
     annihilation loss C) per node, the nu-nu second-factor sums per pair, H and the
     unnormalised derivative per node, and the scalars of the z equation. */
  std::vector<Mat3> nue_a_, nue_b_, nue_c_, nn_gn_, nn_ln_, nn_gp_, nn_lp_, h_, dunnorm_;
  double norm_ = 0.0, rho_tot_ = 0.0, den_ = 0.0, denw_ = 0.0, nu_potential_ = 0.0;
  std::vector<double> g_;
  std::vector<int> g_ok_;
  std::vector<double> y_, w3_, w0_, feq_;
  /* the annihilation terms' electron rule on [0, 1] (empty: on the nodes), and the electron
     points per neutrino pair */
  std::vector<double> an_t_, an_w_;
  int an_slots_ = 0;
  int n_ = 0, neq_ = 0, iz_ = 0, iw_ = 0, iphi_ = 0;
  bool reheating_ = false;
  double gamma_   = 0.0;
  double j4_zero_ = PlasmaAt(0.0).j4;
  Mat3 mass_matrix_;
  Mat3 mixing_    = Identity3(); /**< U, flavour = U mass; the identity without oscillations */
  double z_other_ = 0.0;         /**< z_end that places the other species' radiation */
  std::vector<Mat3> rho_;
  std::array<Kinematics, 4> kinematics_;
  int next_kinematics_ = 0;
  Kernels kernels_;
  /** Kernels kept for reuse at a fixed x (NeutrinoMatricesInput::kernel_reuse). */
  struct KernelSlot {
    double x           = -1.0;
    int count          = 0;
    long long last_use = 0;
    std::array<Kernels, 2> sets;
  };
  std::array<KernelSlot, 8> kernel_slots_;
  long long kernel_clock_       = 0;
  long long kernels_calculated_ = 0;
  long long kernels_kept_       = 0;
  long long kernels_line_       = 0;
};

}  // namespace

void NeutrinoMomentumGrid(int n_nodes,
                          double y_max,
                          std::vector<double>* y,
                          std::vector<double>* w_y3,
                          std::vector<double>* w_plain) {
  class_test_severe(n_nodes < 4,
                    "the neutrino momentum grid needs at least 4 nodes, got %d",
                    n_nodes);
  /* The rule of n points (weight y^3 e^-y), with the weights of int dy y^3 g(y), and how many
     of its nodes lie below y_max: a count that never falls as n grows. */
  std::vector<double> x;
  std::vector<double> w;
  const auto rule = [&x, &w, y_max](int n) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    std::vector<double> b(n);
    std::vector<double> c(n);
    compute_Laguerre(x.data(), w.data(), n, 3.0, b.data(), c.data(), true);
    int below = 0;
    while (below < n && x[below] <= y_max) {
      ++below;
    }
    return below;
  };
  /* The smallest n with n_nodes below y_max, as FortEPiaNO chooses it: doubling, then
     bisection. */
  int lo = n_nodes - 1; /* too few */
  int hi = n_nodes;
  while (rule(hi) < n_nodes) {
    lo  = hi;
    hi *= 2;
    class_test_severe(hi > 100000,
                      "no Gauss-Laguerre rule has %d nodes below y = %g",
                      n_nodes,
                      y_max);
  }
  while (hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if (rule(mid) >= n_nodes) {
      hi = mid;
    }
    else {
      lo = mid;
    }
  }
  rule(hi);
  y->assign(x.begin(), x.begin() + n_nodes);
  w_y3->assign(w.begin(), w.begin() + n_nodes);
  w_plain->resize(n_nodes);
  for (int i = 0; i < n_nodes; ++i) {
    (*w_plain)[i] = (*w_y3)[i] / (x[i] * x[i] * x[i]);
  }
}

namespace {

/** One solve, with the other species' radiation placed by z_other (unused without it). */
NeutrinoMatricesResult SolveOnce(const NeutrinoMatricesInput& input, double z_other) {
  class_test_severe(input.samples < 4, "the density-matrix stage needs at least 4 samples");
  class_test_severe(!(input.x_end > input.x_start && input.x_start > 0.0),
                    "the density-matrix stage needs 0 < x_start < x_end");
  Solver solver(input);
  solver.SetOtherRadiationScale(z_other);
  const int neq = solver.Size();
  std::vector<double> state(neq);
  solver.Initial(state.data());

  NeutrinoMatricesResult result;
  BbnStageSamples all;
  all.y = solver.Nodes();
  std::vector<int> used(neq, 1);
  auto derivs = [&solver](double x, double* y, double* dy) { solver.Derivs(x, y, dy); };
  auto output = [&solver, &all](double x, double* y, double* /*dy*/, int /*index*/) {
    solver.Sample(x, y, &all);
  };
  auto jacobian = [&solver](double x, double* y, double* dy, double* jac) {
    solver.Jacobian(x, y, dy, jac);
  };
  /* The first sample is the start itself. */
  solver.Sample(input.x_start, state.data(), &all);

  /* Legs of samples log-spaced in x: to x_end, and on, at the same density, until the pairs
     are gone (m_e/T_gamma = x/z >= 25), which a stage must reach to be continued by free
     streaming. After a low reheating z ends well above the standard 1.4: at T_RH = 2 MeV,
     x = 35 is only m_e/T = 17.5. */
  constexpr double kPairsGone = 25.0;
  const double per_efold      = (input.samples - 1) / std::log(input.x_end / input.x_start);
  double x_from               = input.x_start;
  double x_to                 = input.x_end;
  for (int leg = 0; leg < 8; ++leg) {
    const int n = std::max(2, static_cast<int>(std::ceil(per_efold * std::log(x_to / x_from))) + 1);
    std::vector<double> grid(n);
    for (int k = 0; k < n; ++k) {
      grid[k] = x_from * std::pow(x_to / x_from, k / (n - 1.0));
    }
    grid.back() = x_to;
    EvolverOptions options;
    options.rtol               = input.rtol;
    options.abstol             = 1.0; /* every variable is O(1): errors are absolute below 1 */
    options.x_sampling         = grid.data() + 1;
    options.x_sampling_size    = n - 1;
    options.used_in_output     = used.data();
    options.output             = output;
    options.exact_sample_every = input.exact_sample_every;
    EvolverStats stats;
    options.stats = &stats;
    if (input.analytic_jacobian) {
      options.jacobian = jacobian;
    }
    /* The RMS norm, as fortepiano-opt's Radau. With the inverted ordering the MSW resonance
       of Delta m^2_31 < 0 sweeps the momenta from the lowest (at T_gamma ~ 8 MeV) to the
       highest (~1 MeV), and after a reheating below about 2 MeV the neutrinos are still being
       made then, mostly as nu_e, so that the flavour coherences of the momenta at resonance
       oscillate with a large amplitude. In the max norm the one most oscillating component
       set the step: at T_RH = 1 MeV, 9494 steps against 233 with the normal ordering. In the
       RMS norm 609, with N_eff and Y_p unchanged to 1e-7 and D/H to 2e-6 [measured
       2026-12-19]. */
    options.error_norm = EvolverErrorNorm::rms_norm;
    evolver_radau5(derivs, x_from, x_to, state.data(), neq, options);
    result.stats.Add(stats);
    result.me_over_t_end = x_to / all.z.back();
    if (result.me_over_t_end >= kPairsGone) {
      break;
    }
    x_from = x_to;
    x_to   = 1.2 * kPairsGone * all.z.back();
  }
  class_test(result.me_over_t_end < kPairsGone,
             "the density matrices did not reach m_e/T = %g",
             kPairsGone);
  result.neff = solver.Neff(state.data());
  result.y    = solver.Nodes();
  solver.FinalSpectra(state.data(), &result);
  solver.KernelCounts(&result);
  result.z_other = z_other;
  result.solves  = 1;

  /* The stage from the photons' hottest sample on. */
  std::size_t first = 0;
  for (std::size_t i = 1; i < all.ln_a.size(); ++i) {
    if (all.z[i] * std::exp(-all.ln_a[i]) > all.z[first] * std::exp(-all.ln_a[first])) {
      first = i;
    }
  }
  const std::size_t n_y = all.y.size();
  BbnStageSamples& s    = result.stage;
  s.y                   = all.y;
  s.ln_a.assign(all.ln_a.begin() + first, all.ln_a.end());
  s.z.assign(all.z.begin() + first, all.z.end());
  s.w.assign(all.w.begin() + first, all.w.end());
  s.rho_rad.assign(all.rho_rad.begin() + first, all.rho_rad.end());
  s.rho_nu.assign(all.rho_nu.begin() + first, all.rho_nu.end());
  s.f_nue.assign(all.f_nue.begin() + static_cast<std::ptrdiff_t>(first * n_y), all.f_nue.end());
  return result;
}

/* a^4 rho of the other species, in the stage's comoving units, at the stage's ln a (MeV^-1)
   with the photons' final comoving temperature z_end. */
double OtherRhoAt(const NeutrinoMatricesInput& input, double ln_a_mev, double z_end) {
  const double a_class = std::exp(ln_a_mev) * input.T_cmb * kKelvinInEv * 1.0e-6 / z_end;
  return kPi * kPi / 15.0 * std::pow(z_end, 4) * input.other_radiation(a_class);
}

}  // namespace

/* Without other radiation, one solve. With it, the radiation is placed by the photons' final
   comoving temperature z_end: CLASS gives it relative to today's photons. In the standard history
   z_end hardly depends on it, so one solve with the standard z_end (or z_end_guess) places it,
   and a second solve with the first one's own z_end follows only if the first left H wrong by
   more than kOtherRadiationTolerance. The samples' rho_rad finally carry the radiation at the
   final z_end exactly, so that the network's H is the background's.

   After a reheating it is refused: the scalar heats the photons and not the other radiation, so
   the amount during the reheating that a given amount today means depends on where the
   radiation comes from (there before the scalar decayed, or made by its decay, ...), which R(a)
   today does not say (docs/superpowers/specs/2026-12-18-bbn-neutrinos-to-background-design.md). */
NeutrinoMatricesResult SolveNeutrinoMatrices(const NeutrinoMatricesInput& input) {
  if (!input.other_radiation) {
    return SolveOnce(input, 0.0);
  }
  class_test_severe(input.reheating_mev > 0.0,
                    "the density-matrix stage: radiation of other species after a reheating "
                    "(T_RH = %g MeV) is not supported, since its amount during the reheating "
                    "depends on where it comes from",
                    input.reheating_mev);
  /* The H error a z_end estimate leaves: the other radiation's share of rho at the end of the
     stage (its largest), times the relative error of (z_end/z)^4, halved for H. */
  const auto h_error = [&input](const NeutrinoMatricesResult& r, double z_used) {
    const double ln_a  = r.stage.ln_a.back();
    const double other = OtherRhoAt(input, ln_a, r.z_end);
    const double share = other / r.stage.rho_rad.back();
    return 0.5 * share * std::fabs(std::pow(r.z_end / z_used, 4) - 1.0);
  };
  double z                      = input.z_end_guess > 0.0 ? input.z_end_guess : kStandardZEnd;
  NeutrinoMatricesResult result = SolveOnce(input, z);
  int solves                    = 1;
  if (h_error(result, z) > kOtherRadiationTolerance) {
    z      = result.z_end;
    result = SolveOnce(input, z);
    ++solves;
  }
  class_test(h_error(result, z) > kOtherRadiationTolerance,
             "the density-matrix stage: the photons' final temperature, which places the other "
             "species' radiation, did not settle in two solves (H off by %g)",
             h_error(result, z));
  /* The network's expansion: the other radiation at the final z_end exactly. */
  for (std::size_t i = 0; i < result.stage.ln_a.size(); ++i) {
    const double ln_a        = result.stage.ln_a[i];
    result.stage.rho_rad[i] += OtherRhoAt(input, ln_a, result.z_end) - OtherRhoAt(input, ln_a, z);
  }
  result.solves = solves;
  return result;
}

void SetNeutrinoMixing(NeutrinoOrdering ordering, NeutrinoMatricesInput* in) {
  const NeutrinoMatricesInput nufit70;
  if (ordering == NeutrinoOrdering::normal) {
    in->sin2_theta12 = nufit70.sin2_theta12;
    in->sin2_theta13 = nufit70.sin2_theta13;
    in->sin2_theta23 = nufit70.sin2_theta23;
    in->dm21         = nufit70.dm21;
    in->dm31         = nufit70.dm31;
    return;
  }
  in->sin2_theta12 = 0.3034;
  in->sin2_theta13 = 0.02244;
  in->sin2_theta23 = 0.548;
  in->dm21         = 7.437e-5;
  in->dm31         = -2.505e-3 + 7.437e-5;
}

namespace {

/** The masses with the lightest at m: m1 = m in the normal ordering, m3 = m in the inverted. */
std::array<double, 3> MassesWithLightest(double m, double dm21, double dm31) {
  if (dm31 > 0.0) {
    return {m, std::sqrt(m * m + dm21), std::sqrt(m * m + dm31)};
  }
  const double m1 = std::sqrt(m * m - dm31);
  return {m1, std::sqrt(m1 * m1 + dm21), m};
}

}  // namespace

double MinimalNeutrinoMassSum(double dm21, double dm31) {
  const std::array<double, 3> m = MassesWithLightest(0.0, dm21, dm31);
  return m[0] + m[1] + m[2];
}

std::array<double, 3> NeutrinoMasses(double sum, double dm21, double dm31) {
  class_test(!(sum >= 0.0), "the sum of the neutrino masses is %g eV; it cannot be negative", sum);
  class_test_severe(!(dm21 > 0.0 && dm31 != 0.0),
                    "the neutrino mass splittings are dm21 = %g and dm31 = %g eV^2",
                    dm21,
                    dm31);
  const double minimum = MinimalNeutrinoMassSum(dm21, dm31);
  if (sum <= minimum) {
    std::array<double, 3> m = MassesWithLightest(0.0, dm21, dm31);
    for (double& v : m) {
      v *= sum / minimum;
    }
    return m;
  }
  /* The sum grows monotonically with the lightest mass, which lies between 0 and sum / 3. */
  double low  = 0.0;
  double high = sum / 3.0;
  for (int i = 0; i < 200 && high - low > 1.0e-15 * sum; ++i) {
    const double mid                        = 0.5 * (low + high);
    const std::array<double, 3> m           = MassesWithLightest(mid, dm21, dm31);
    (m[0] + m[1] + m[2] < sum ? low : high) = mid;
  }
  return MassesWithLightest(0.5 * (low + high), dm21, dm31);
}

double NeutrinoMatricesJacobianError(const NeutrinoMatricesInput& input, double x) {
  Solver solver(input);
  const int neq = solver.Size();
  const auto n  = static_cast<std::size_t>(neq);
  std::vector<double> state(n);
  solver.Initial(state.data());
  std::vector<int> used(n, 1);
  std::vector<double> grid = {input.x_start, x};
  auto derivs = [&solver](double xx, double* y, double* dy) { solver.Derivs(xx, y, dy); };
  auto output = [](double, double*, double*, int) {};
  EvolverOptions options;
  options.rtol            = 1.0e-6;
  options.abstol          = 1.0;
  options.x_sampling      = grid.data();
  options.x_sampling_size = 2;
  options.used_in_output  = used.data();
  options.output          = output;
  evolver_radau5(derivs, input.x_start, x, state.data(), neq, options);

  std::vector<double> f(n);
  solver.Derivs(x, state.data(), f.data());
  std::vector<double> analytic(n * n);
  solver.Jacobian(x, state.data(), f.data(), analytic.data());
  std::vector<double> differenced(n * n);
  std::vector<double> plus(n);
  std::vector<double> minus(n);
  for (std::size_t j = 0; j < n; ++j) {
    const double step         = 1.0e-6 * std::max(std::fabs(state[j]), 1.0e-3);
    std::vector<double> moved = state;
    moved[j]                  = state[j] + step;
    solver.Derivs(x, moved.data(), plus.data());
    moved[j] = state[j] - step;
    solver.Derivs(x, moved.data(), minus.data());
    for (std::size_t i = 0; i < n; ++i) {
      differenced[i * n + j] = (plus[i] - minus[i]) / (2.0 * step);
    }
  }
  double worst = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    double scale = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      scale = std::max(scale, std::fabs(differenced[i * n + j]));
    }
    if (scale == 0.0) {
      continue;
    }
    for (std::size_t j = 0; j < n; ++j) {
      worst = std::max(worst, std::fabs(analytic[i * n + j] - differenced[i * n + j]) / scale);
    }
  }
  return worst;
}
