#include "ncdm_base_species.h"

#include <algorithm>
#include <cfloat>  // DBL_EPSILON, DBL_MAX
#include <cmath>
#include <cstring>

#include "background_module.h"
#include "errors.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "species_input.h"

// ─────────────────────────────────────────────────────────────────────────────
// Constructors + BuildQuadratureAndMass
// ─────────────────────────────────────────────────────────────────────────────

// rho_nu_rel_ is a pure function of T_cmb_ (the Stefan-Boltzmann-type closed form
// for one standard massless neutrino, g=2, T_nu = (4/11)^(1/3) T_cmb) — it needs
// nothing from the quadrature/PSD, so both constructors set it here rather than in
// InitQuadrature. Load-bearing for DeferInit subclasses (DrPsdSpecies,
// WdmDecayProductSpecies) that build their own grid and never call
// BuildQuadratureAndMass/InitQuadrature: leaving it to InitQuadrature left
// rho_nu_rel_ at its 0. default for them, so GetNeff()/PrintNeffInfo() divided by
// zero (materializing infinity(), which -ffast-math forbids) the moment either was
// reached — PrintNeffInfo is NOT gated behind NeffContribution's override and IS
// reached for DrPsdSpecies via CompositeSpecies::PrintNeffInfo's child loop.
static double RhoNuRelFromTcmb(double T_cmb) {
  return 56.0 / 45.0 * pow(_PI_, 6) * pow(4.0 / 11.0, 4.0 / 3.0) * _G_ / pow(_h_P_, 3) /
         pow(_c_, 7) * pow(_Mpc_over_m_, 2) * pow(T_cmb * _k_B_, 4);
}

NCDMBaseSpecies::NCDMBaseSpecies(std::string name,
                                 EnergyType energy_type,
                                 FileContent* pfc,
                                 const std::string& instance_name,
                                 const NcdmSettings& settings)
    : BaseSpecies(std::move(name), energy_type), T_cmb_(settings.T_cmb), h_(settings.h),
      rho_nu_rel_(RhoNuRelFromTcmb(settings.T_cmb)) {
  ReadParametersByInstance(pfc, instance_name, settings);
  BuildQuadratureAndMass(settings);
}

NCDMBaseSpecies::NCDMBaseSpecies(std::string name,
                                 EnergyType energy_type,
                                 FileContent* pfc,
                                 const std::string& instance_name,
                                 const NcdmSettings& settings,
                                 DeferInit /*defer*/)
    : BaseSpecies(std::move(name), energy_type), T_cmb_(settings.T_cmb), h_(settings.h),
      rho_nu_rel_(RhoNuRelFromTcmb(settings.T_cmb)) {
  ReadParametersByInstance(pfc, instance_name, settings);
  // Caller (subclass) is responsible for BuildQuadratureAndMass after setting up its PSD.
}

void NCDMBaseSpecies::BuildQuadratureAndMass(const NcdmSettings& settings) {
  InitQuadrature(settings);

  if (m_in_eV_ != 0.0) {
    M_ = m_in_eV_ / _k_B_ * _eV_ / T_ / T_cmb_;
    double rho_ncdm;
    ComputeMomenta(0., nullptr, &rho_ncdm, nullptr, nullptr, nullptr);
  }
  else {
    M_ = 0.;
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// ReadParametersByInstance — read parameters for one species via SpeciesInput
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ReadParametersByInstance(FileContent* pfc,
                                               const std::string& instance_name,
                                               const NcdmSettings& settings) {
  SpeciesInput input(pfc, instance_name);

  // Common scalar fields. get_or() leaves the member at its in-class default on a
  // miss, so defaults like T_ncdm_default = 0.71611 are set as in-class member
  // initialisers rather than fixed up here.
  m_in_eV_             = input.get_or("m", m_in_eV_);
  T_                   = input.get_or("T", T_);
  deg_                 = input.get_or("deg", deg_);
  Omega0_              = input.get_or("Omega", Omega0_);
  omega0_              = input.get_or("omega", omega0_);
  ksi_                 = input.get_or("ksi", ksi_);
  quadrature_strategy_ = input.get_or("quadrature_strategy", quadrature_strategy_);
  input_q_size_        = input.get_or("momenta_bins", input_q_size_);
  input_q_size_bg_     = input.get_or("momenta_bins_bg", input_q_size_);
  qmax_                = input.get_or("max_q", qmax_);
  l_max_input_         = input.get_l_max("l_max");

  // PSD file: a single-instance flag and an optional filename.
  int use_psd_file = input.get_or("use_psd_file", 0);
  got_file_        = (use_psd_file != 0);
  if (got_file_) {
    if (auto filename = input.get<std::string>("psd_filename")) {
      psd_file_ = std::move(*filename);
    }
    else {
      class_stop_severe("species '%s': use_psd_file=1 but psd_filename is missing",
                        instance_name.c_str());
    }
  }

  // Resolve omega/Omega conflict (matches existing semantics).
  if (omega0_ != 0.0) {
    class_test_severe(Omega0_ != 0.0,
                      "species '%s': both Omega and omega specified — choose one",
                      instance_name.c_str());
    Omega0_ = omega0_ / settings.h / settings.h;
  }
  else {
    omega0_ = Omega0_ * settings.h * settings.h;
  }

  // Ultra-relativistic default: if both Omega and m are zero, give a tiny mass.
  if ((Omega0_ == 0.0) && (m_in_eV_ == 0.0)) {
    m_in_eV_ = 1.e-5;
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// InitQuadrature
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::InitQuadrature(const NcdmSettings& settings) {
  DistributionParams pbadist;
  pbadist.sp        = this;
  pbadist.tablesize = 0;

  // If file-based PSD, read file and build spline table
  if (got_file_) {
    FILE* psdfile = fopen(psd_file_.c_str(), "r");
    class_test(psdfile == nullptr, "Could not open file %s!", psd_file_.c_str());
    double tmp1;
    double tmp2;
    int row    = 0;
    int status = fscanf(psdfile, "%lf %lf", &tmp1, &tmp2);
    while (status == 2) {
      ++row;
      status = fscanf(psdfile, "%lf %lf", &tmp1, &tmp2);
    }
    // A line that is not two numbers is an error, not the end of the table.
    class_test(status != EOF,
               "Line %d of PSD file '%s' is not two numbers",
               row + 1,
               psd_file_.c_str());
    rewind(psdfile);
    pbadist.tablesize = row;
    class_test(pbadist.tablesize < 2,
               "PSD file '%s' has %d data row(s); need at least 2 for spline interpolation",
               psd_file_.c_str(),
               row);

    pbadist.q.resize(pbadist.tablesize);
    pbadist.f0.resize(pbadist.tablesize);
    pbadist.d2f0.resize(pbadist.tablesize);
    status = 2;
    for (row = 0; row < pbadist.tablesize && status == 2; row++) {
      status = fscanf(psdfile, "%lf %lf", &pbadist.q[row], &pbadist.f0[row]);
    }
    fclose(psdfile);
    class_test(status != 2, "Could not read line %d of PSD file '%s'", row, psd_file_.c_str());
    array_spline_table_lines(pbadist.q.data(),
                             pbadist.tablesize,
                             pbadist.f0.data(),
                             1,
                             pbadist.d2f0.data(),
                             _SPLINE_EST_DERIV_);
  }

  // Grey-body subclasses fill these and select a GB-specific default strategy;
  // for all other species gb.active stays false and strategy == quadrature_strategy_.
  GBQuadParams gb;
  // Virtual on purpose: from this class's own constructor it runs the base version (gb stays
  // inactive); DeferInit subclasses call InitQuadrature after construction, where it reaches
  // their override.
  FillQuadratureParams(gb);  // NOLINT(clang-analyzer-optin.cplusplus.VirtualCall)
  int strategy = quadrature_strategy_;
  if (strategy == qm_auto && gb.active) {
    strategy = DefaultQuadratureStrategy();
  }

  auto distribution_function = [&pbadist](double q, double* f0) {
    DistributionFunction(&pbadist, q, f0);
  };

  normalise_drivers_ = settings.normalise_drivers;

  // Handle perturbation quadrature
  dlnf0_dlnq_cut_ = 0.;
  if (strategy == qm_auto) {
    q_.resize(_QUADRATURE_MAX_);
    w_.resize(_QUADRATURE_MAX_);
    int q_size;
    get_qsampling(q_.data(),
                  w_.data(),
                  &q_size,
                  _QUADRATURE_MAX_,
                  settings.tol_ncdm,
                  pbadist.q.data(),
                  pbadist.tablesize,
                  TestFunction,
                  distribution_function);
    q_.resize(q_size);
    w_.resize(q_size);

    q_bg_.resize(_QUADRATURE_MAX_BG_);
    w_bg_.resize(_QUADRATURE_MAX_BG_);
    int q_size_bg;
    get_qsampling(q_bg_.data(),
                  w_bg_.data(),
                  &q_size_bg,
                  _QUADRATURE_MAX_BG_,
                  settings.tol_ncdm_bg,
                  pbadist.q.data(),
                  pbadist.tablesize,
                  TestFunction,
                  distribution_function);
    q_bg_.resize(q_size_bg);
    w_bg_.resize(q_size_bg);
  }
  else {
    // Manual sampling
    q_.resize(input_q_size_);
    w_.resize(input_q_size_);
    std::vector<double> dq(input_q_size_);
    get_qsampling_manual(q_.data(),
                         w_.data(),
                         dq.data(),
                         input_q_size_,
                         qmax_,
                         static_cast<enum quadrature_method>(strategy),
                         pbadist.q.data(),
                         pbadist.tablesize,
                         distribution_function,
                         gb);
    if (strategy == qm_trapz) {
      dlnf0_dlnq_cut_ = -q_.back() / dq.back();
    }

    q_bg_.resize(input_q_size_bg_);
    w_bg_.resize(input_q_size_bg_);
    std::vector<double> dq_bg_dummy(input_q_size_bg_);
    get_qsampling_manual(q_bg_.data(),
                         w_bg_.data(),
                         dq_bg_dummy.data(),
                         input_q_size_bg_,
                         qmax_,
                         static_cast<enum quadrature_method>(strategy),
                         pbadist.q.data(),
                         pbadist.tablesize,
                         distribution_function,
                         gb);
  }

  // Compute dlnf0_dlnq_
  dlnf0_dlnq_.resize(q_.size());
  for (int index_q = 0; index_q < static_cast<int>(q_.size()); index_q++) {
    double q = q_[index_q];
    double f0;
    DistributionFunction(&pbadist, q, &f0);

    double dq   = 1.;
    double f0m2 = 0.;
    double f0p2 = 0.;
    for (int tolexp = _PSD_DERIVATIVE_EXP_MIN_; tolexp < _PSD_DERIVATIVE_EXP_MAX_; tolexp++) {
      if (index_q == 0) {
        dq = std::min((0.5 - DBL_EPSILON) * q, 2 * exp(tolexp) * (q_[index_q + 1] - q));
      }
      else if (index_q == static_cast<int>(q_.size()) - 1) {
        dq = exp(tolexp) * 2.0 * (q_[index_q] - q_[index_q - 1]);
      }
      else {
        dq = exp(tolexp) * (q_[index_q + 1] - q_[index_q - 1]);
      }

      DistributionFunction(&pbadist, q - 2 * dq, &f0m2);
      DistributionFunction(&pbadist, q + 2 * dq, &f0p2);
      if (fabs((f0p2 - f0m2) / f0) > sqrt(DBL_EPSILON)) {
        break;
      }
    }

    double f0m1;
    double f0p1;
    DistributionFunction(&pbadist, q - dq, &f0m1);
    DistributionFunction(&pbadist, q + dq, &f0p1);
    double df0dq = (+f0m2 - 8 * f0m1 + 8 * f0p1 - f0p2) / 12.0 / dq;
    if (fabs(f0) == 0.) {
      dlnf0_dlnq_[index_q] = -q;
    }
    else {
      dlnf0_dlnq_[index_q] = q / f0 * df0dq;
    }
  }
  if (!dlnf0_dlnq_.empty()) {
    dlnf0_dlnq_.back() += dlnf0_dlnq_cut_;
  }

  // Compute factor_
  factor_ = deg_ * 4 * _PI_ * pow(T_cmb_ * T_ * _k_B_, 4) * 8 * _PI_ * _G_ / 3. /
            pow(_h_P_ / 2. / _PI_, 3) / pow(_c_, 7) * _Mpc_over_m_ * _Mpc_over_m_;

  // rho_nu_rel_ is set once at construction (see RhoNuRelFromTcmb above) — it is a
  // pure function of T_cmb_, which never changes, so it needs no recomputation here.
}

// ─────────────────────────────────────────────────────────────────────────────
// InitDistribution — file reading done inline in InitQuadrature
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::InitDistribution(FileContent* /*pfc*/, int /*species_index*/) {}

// ─────────────────────────────────────────────────────────────────────────────
// EvaluatePsdAnalytic — virtual, overridable Fermi-Dirac PSD
// ─────────────────────────────────────────────────────────────────────────────

double NCDMBaseSpecies::EvaluatePsdAnalytic(double q) const {
  // Fermi-Dirac with chemical potential.
  return 1.0 / pow(2 * _PI_, 3) * (1. / (exp(q - ksi_) + 1.) + 1. / (exp(q + ksi_) + 1.));
}

// ─────────────────────────────────────────────────────────────────────────────
// DistributionFunction
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::DistributionFunction(DistributionParams* p, double q, double* f0) {
  const NCDMBaseSpecies* sp = p->sp;

  if (p->tablesize > 0) {
    int lastidx = p->tablesize - 1;
    if (q < p->q[0]) {
      *f0 = p->f0[0];
    }
    else if (q > p->q[lastidx]) {
      double qlast   = p->q[lastidx];
      double f0last  = p->f0[lastidx];
      double dqlast  = qlast - p->q[lastidx - 1];
      double df0last = f0last - p->f0[lastidx - 1];
      *f0            = f0last * exp(-(qlast - q) * df0last / f0last / dqlast);
    }
    else {
      array_interpolate_spline(p->q.data(),
                               p->tablesize,
                               p->f0.data(),
                               p->d2f0.data(),
                               1,
                               q,
                               &p->last_index,
                               f0,
                               1);
    }
  }
  else {
    *f0 = sp->EvaluatePsdAnalytic(q);
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// TestFunction
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::TestFunction(double q, double* test) {
  double c = 2.0 / (3.0 * _zeta3_);
  double d = 120.0 / (7.0 * pow(_PI_, 4));
  double e = 2.0 / (45.0 * _zeta5_);
  *test    = pow(2.0 * _PI_, 3) / 6.0 * (c * q * q - d * q * q * q - e * q * q * q * q);

  // The original polynomial exactly tests massless and non-relativistic
  // moments, but a low-order FD Gaussian rule can integrate it exactly while
  // still undersampling the relativistic/non-relativistic transition in the
  // perturbation hierarchy. Weight the selector by an intermediate-energy
  // factor so the automatic grid also samples that transition.
  if (q > 0.) {
    *test *= std::sqrt(q * q + 0.5) / q;
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// ComputeMomentaMass — background momenta integration at given M
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ComputeMomentaMass(double M,
                                         double z,
                                         double* n,
                                         double* rho,
                                         double* p,
                                         double* drho_dM,
                                         double* pseudo_p) const {
  double factor2     = factor_ * pow(1 + z, 4);
  const double* qvec = q_bg_.data();
  const double* wvec = w_bg_.data();
  int qsize          = static_cast<int>(q_bg_.size());

  if (n != nullptr) {
    *n = 0.;
  }
  if (rho != nullptr) {
    *rho = 0.;
  }
  if (p != nullptr) {
    *p = 0.;
  }
  if (drho_dM != nullptr) {
    *drho_dM = 0.;
  }
  if (pseudo_p != nullptr) {
    *pseudo_p = 0.;
  }

  for (int index_q = 0; index_q < qsize; index_q++) {
    double q2      = qvec[index_q] * qvec[index_q];
    double epsilon = sqrt(q2 + M * M / (1. + z) / (1. + z));
    if (n != nullptr) {
      *n += q2 * wvec[index_q];
    }
    if (rho != nullptr) {
      *rho += q2 * epsilon * wvec[index_q];
    }
    if (p != nullptr) {
      *p += q2 * q2 / 3. / epsilon * wvec[index_q];
    }
    if (drho_dM != nullptr) {
      *drho_dM += q2 * M / (1. + z) / (1. + z) / epsilon * wvec[index_q];
    }
    if (pseudo_p != nullptr) {
      *pseudo_p += pow(q2 / epsilon, 3) / 3. * wvec[index_q];
    }
  }

  if (n != nullptr) {
    *n *= factor2 / (1. + z);
  }
  if (rho != nullptr) {
    *rho *= factor2;
  }
  if (p != nullptr) {
    *p *= factor2;
  }
  if (drho_dM != nullptr) {
    *drho_dM *= factor2;
  }
  if (pseudo_p != nullptr) {
    *pseudo_p *= factor2;
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// ComputeMomenta — uses stored M_
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ComputeMomenta(
    double z, double* n, double* rho, double* p, double* drho_dM, double* pseudo_p) const {
  ComputeMomentaMass(M_, z, n, rho, p, drho_dM, pseudo_p);
}

// ─────────────────────────────────────────────────────────────────────────────
// ComputeMomentaDeg — same as ComputeMomentaMass but with variable degeneracy
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ComputeMomentaDeg(double deg,
                                        double z,
                                        double* n,
                                        double* rho,
                                        double* p,
                                        double* drho_ddeg,
                                        double* pseudo_p) const {
  double factor2     = deg * 4 * _PI_ * pow(T_cmb_ * T_ * _k_B_, 4) * 8 * _PI_ * _G_ / 3. /
                       pow(_h_P_ / 2. / _PI_, 3) / pow(_c_, 7) * _Mpc_over_m_ * _Mpc_over_m_ *
                       pow(1 + z, 4);
  const double* qvec = q_bg_.data();
  const double* wvec = w_bg_.data();
  int qsize          = static_cast<int>(q_bg_.size());

  if (n != nullptr) {
    *n = 0.;
  }
  if (rho != nullptr) {
    *rho = 0.;
  }
  if (p != nullptr) {
    *p = 0.;
  }
  if (pseudo_p != nullptr) {
    *pseudo_p = 0.;
  }

  for (int index_q = 0; index_q < qsize; index_q++) {
    double q2      = qvec[index_q] * qvec[index_q];
    double epsilon = sqrt(q2 + M_ * M_ / (1. + z) / (1. + z));
    if (n != nullptr) {
      *n += q2 * wvec[index_q];
    }
    if (rho != nullptr) {
      *rho += q2 * epsilon * wvec[index_q];
    }
    if (p != nullptr) {
      *p += q2 * q2 / 3. / epsilon * wvec[index_q];
    }
    if (pseudo_p != nullptr) {
      *pseudo_p += pow(q2 / epsilon, 3) / 3.0 * wvec[index_q];
    }
  }

  if (n != nullptr) {
    *n *= factor2 / (1. + z);
  }
  if (rho != nullptr) {
    *rho *= factor2;
  }
  if (p != nullptr) {
    *p *= factor2;
  }
  if (pseudo_p != nullptr) {
    *pseudo_p *= factor2;
  }

  // rho is linear in deg
  if (drho_ddeg != nullptr) {
    *drho_ddeg = (rho != nullptr) ? (*rho / deg) : 0.;
    if (rho == nullptr) {
      // Compute rho separately if needed
      double rho_tmp = 0.;
      for (int index_q = 0; index_q < qsize; index_q++) {
        double q2       = qvec[index_q] * qvec[index_q];
        double epsilon  = sqrt(q2 + M_ * M_ / (1. + z) / (1. + z));
        rho_tmp        += q2 * epsilon * wvec[index_q];
      }
      *drho_ddeg = rho_tmp * factor2 / deg;
    }
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// MFromOmega — Newton iteration to find dimensionless mass from Omega
// ─────────────────────────────────────────────────────────────────────────────

double NCDMBaseSpecies::MFromOmega(double H0, double Omega0, double tol_M_ncdm) const {
  int maxiter = 50;
  double rho0 = H0 * H0 * Omega0;
  double M    = 0;
  double rho;
  double n;
  ComputeMomentaMass(M, 0., &n, &rho, nullptr, nullptr, nullptr);

  class_test(rho0 < rho,
             "The value of Omega for this species, %g, is less than for a massless species! "
             "It should be at least %g. Check your input.",
             Omega0,
             Omega0 * rho / rho0);

  M = rho0 / n;  // zeroth order guess (strict NR limit)
  for (int iter = 1; iter <= maxiter; iter++) {
    double drhodM;
    ComputeMomentaMass(M, 0., nullptr, &rho, nullptr, &drhodM, nullptr);
    double deltaM = (rho0 - rho) / drhodM;
    if ((M + deltaM) < 0.0) {
      deltaM = -M / 2.0;
    }
    M += deltaM;
    if (fabs(deltaM / M) < tol_M_ncdm) {
      return M;
    }
  }
  class_stop("Newton iteration could not converge on a mass for some reason.");
  return 0.;
}

// ─────────────────────────────────────────────────────────────────────────────
// GetOmega0, GetNeff, GetIni, GetRescalingFactor, GetRescaledParameters
// ─────────────────────────────────────────────────────────────────────────────

double NCDMBaseSpecies::GetOmega0() const {
  return Omega0_;
}

double NCDMBaseSpecies::GetNeff(double z) const {
  double rho_ncdm_rel;
  ComputeMomentaMass(0., z, nullptr, &rho_ncdm_rel, nullptr, nullptr, nullptr);
  return rho_ncdm_rel / rho_nu_rel_;
}

double NCDMBaseSpecies::GetIni(double a, double tol_ncdm_initial_w) const {
  double rho_ncdm;
  double p_ncdm;
  bool converged = false;
  for (int counter = 0; counter < _MAX_IT_; counter++) {
    ComputeMomenta(1. / a - 1.0, nullptr, &rho_ncdm, &p_ncdm, nullptr, nullptr);
    if (fabs(p_ncdm / rho_ncdm - 1. / 3.) <= tol_ncdm_initial_w) {
      converged = true;
      break;
    }
    a *= _SCALE_BACK_;
  }
  class_test(converged == false,
             "Search for initial scale factor a such that ncdm species is relativistic failed.");
  return a;
}

double NCDMBaseSpecies::GetRescalingFactor(const double* lnf_array) const {
  double lnN = DBL_MAX;
  for (int index_q = 0; index_q < static_cast<int>(q_.size()); index_q++) {
    lnN = std::min(lnN, -lnf_array[index_q]);
  }
  return lnN + 400.;
}

std::tuple<double, double> NCDMBaseSpecies::GetRescaledParameters(double a,
                                                                  const double* lnf_array) const {
  // dq_ (decay_dr quadrature step) is only in DNCDMSpecies; base is a no-op.
  (void) a;
  (void) lnf_array;
  return {0., 0.};
}

// ─────────────────────────────────────────────────────────────────────────────
// ComputeDq — dq_[i] = w_bg_[i] / f0(q_bg_[i]) for decay_dr species
// ─────────────────────────────────────────────────────────────────────────────

std::vector<double> NCDMBaseSpecies::ComputeDq() const {
  DistributionParams pbadist;
  pbadist.sp        = this;
  pbadist.tablesize = 0;
  // (file-based PSD would need re-reading; DNCDM always uses Fermi-Dirac so tablesize==0)

  const int qsize = static_cast<int>(q_bg_.size());
  std::vector<double> dq(qsize);
  for (int i = 0; i < qsize; i++) {
    double f0 = 0.;
    DistributionFunction(&pbadist, q_bg_[i], &f0);
    dq[i] = (f0 != 0.) ? w_bg_[i] / f0 : 0.;
  }
  return dq;
}

// ─────────────────────────────────────────────────────────────────────────────
// SetOmega0, SetDegAndFactor, SetDeg_from_Omega_ini
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::SetOmega0(double Omega0, double h) {
  Omega0_ = Omega0;
  omega0_ = Omega0 * h * h;
}

void NCDMBaseSpecies::SetDegAndFactor(double deg) {
  deg_    = deg;
  factor_ = deg_ * 4 * _PI_ * pow(T_cmb_ * T_ * _k_B_, 4) * 8 * _PI_ * _G_ / 3. /
            pow(_h_P_ / 2. / _PI_, 3) / pow(_c_, 7) * _Mpc_over_m_ * _Mpc_over_m_;
}

void NCDMBaseSpecies::SetDeg_from_Omega_ini(double z_ini, double H0, double Omega_ini) {
  double rho_deg1;
  ComputeMomentaDeg(1.0, z_ini, nullptr, &rho_deg1, nullptr, nullptr, nullptr);
  double Omega_deg1 = rho_deg1 * pow(1 + z_ini, -4.0) / H0 / H0;
  deg_              = Omega_ini / Omega_deg1;
  factor_           = deg_ * 4 * _PI_ * pow(T_cmb_ * T_ * _k_B_, 4) * 8 * _PI_ * _G_ / 3. /
                      pow(_h_P_ / 2. / _PI_, 3) / pow(_c_, 7) * _Mpc_over_m_ * _Mpc_over_m_;
}

// ─────────────────────────────────────────────────────────────────────────────
// Print methods
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::PrintNeffInfo() const {
  if (got_file_) {
    printf(" -> ncdm species read from file %s\n", psd_file_.c_str());
  }
  double rho_ncdm_rel;
  ComputeMomentaMass(0., 0., nullptr, &rho_ncdm_rel, nullptr, nullptr, nullptr);
  printf(
      " -> ncdm species sampled with %d (resp. %d) points for purpose of background "
      "(resp. perturbation) integration. In the relativistic limit it gives Delta N_eff = %g\n",
      static_cast<int>(q_bg_.size()),
      static_cast<int>(q_.size()),
      rho_ncdm_rel / rho_nu_rel_);
}

void NCDMBaseSpecies::PrintMassInfo() const {
  printf(" -> non-cold dark matter species has m_i = %e eV (so m_i / omega_i = %e eV)\n",
         m_in_eV_,
         m_in_eV_ * deg_ / omega0_);
}

void NCDMBaseSpecies::WarnIfNonlinearUnreliable(double m_ev_threshold) const {
  const double m_ncdm_in_electronvolt = GetMassInElectronvolt();
  if (m_ncdm_in_electronvolt > m_ev_threshold) {
    fprintf(stdout,
            "Warning: Halofit and HMcode are proved to work for CDM, and also with a small "
            "HDM component. But it sounds like you are running with a WDM component of mass "
            "%f eV, which makes the use of Halofit suspicious.\n",
            m_ncdm_in_electronvolt);
  }
}

/* lambda_fs = int v dtau over the stored background, v = sqrt(3 P/rho) the rms velocity of the
   particles (1 while relativistic, <q^2>^(1/2) / (a m) once not). Before the first row the
   species is relativistic, so that stretch adds tau there. The integral converges in matter
   domination, so it is dominated by the time the species becomes non-relativistic: 1/lambda_fs
   is 4e-4/Mpc for 0.06 eV neutrinos, 2.6/Mpc for 1 keV thermal warm dark matter. */
std::vector<double> NCDMBaseSpecies::FreeStreamingWavenumbers() const {
  const int bg_size              = bgm_->bg_size_;
  const double* table            = bgm_->background_table_.data();
  const std::vector<double>& tau = bgm_->tau_table_;
  auto velocity                  = [&](int index_tau) {
    const double* pvecback = table + static_cast<size_t>(index_tau) * bg_size;
    return sqrt(std::max(3. * P(pvecback) / Rho(pvecback), 0.));
  };
  double lambda_fs = tau[0] * velocity(0);
  for (int index_tau = 1; index_tau < bgm_->bt_size_; index_tau++) {
    lambda_fs += 0.5 * (velocity(index_tau - 1) + velocity(index_tau)) *
                 (tau[index_tau] - tau[index_tau - 1]);
  }
  return {1. / lambda_fs};
}

// ─────────────────────────────────────────────────────────────────────────────
// RegisterTensorPerturbationIndices (layout-based)
// Reads ppr->l_max_ncdm and q_size() directly; no caller pre-setup required.
// Thread-safe: layout/pv are per-thread.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::RegisterTensorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                        perturb_vector* /*pv*/,
                                                        const precision* ppr,
                                                        int& index_pt,
                                                        const perturb_workspace* /*ppw*/,
                                                        int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);

  /* NCDM tensor slots are only reserved when tensor_method == tm_exact.
     Other tensor methods (photons-only, massless approximation) do not
     need NCDM tensor multipoles. */
  if (ppt_ == nullptr || ppt_->tensor_method != tm_exact) {
    return;
  }

  layout.l_max  = LMax(ppr);
  layout.q_size = q_size();

  layout.index_per_q.clear();
  layout.index_per_q.reserve(layout.q_size);
  for (int iq = 0; iq < layout.q_size; ++iq) {
    layout.index_per_q.push_back(index_pt + iq * (layout.l_max + 1));
  }

  index_pt += layout.total_size();
}

// ─────────────────────────────────────────────────────────────────────────────
// MarkUsedInSources
// NCDM multipoles l > 2 do not enter source functions.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::MarkUsedInSources(const BaseSpecies::PerturbLayout& base,
                                        const perturb_workspace* /*ppw*/,
                                        int* used_in_sources) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  /* NCDMBaseSpecies scalar mask: multipoles l > 2 do not enter source functions. */
  if (layout.q_size < 0) {
    return;
  }
  for (int iq = 0; iq < layout.q_size; ++iq) {
    const int b = layout.index_per_q[iq];
    for (int l = 0; l <= layout.l_max; ++l) {
      if (l > 2) {
        used_in_sources[b + l] = 0;
      }
    }
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// PerturbSynchronousToNewtonian
// Per-q synchronous→Newtonian gauge shift for all NCDM-family species.
// delta_ur/theta_ur are the shared free-streaming radiation IC, gauge-shifted
// as radiation (delta: -4ℋα; theta: +k²α). shear_ur/l3_ur are gauge-invariant.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::PerturbSynchronousToNewtonian(const BaseSpecies::PerturbLayout& base,
                                                    double* y,
                                                    const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }
  const double* pvecback = ctx.ppw->pvecback.data();
  const double delta_ur  = ctx.delta_ur - 4. * ctx.a_prime_over_a * ctx.alpha;
  const double theta_ur  = ctx.theta_ur + ctx.k * ctx.k * ctx.alpha;
  const int lmax         = layout.l_max;
  for (int index_q = 0; index_q < layout.q_size; ++index_q) {
    const int idx           = layout.index_per_q[index_q];
    const double q          = q_[index_q];
    const double epsilon    = std::sqrt(q * q + ctx.a * ctx.a * M_ * M_);
    const double dlnf0_dlnq = GetDlnf0Dlnq(index_q, pvecback);
    y[idx + 0]              = -0.25 * delta_ur * dlnf0_dlnq;
    if (lmax >= 1) {
      y[idx + 1] = -epsilon / 3. / q / ctx.k * theta_ur * dlnf0_dlnq;
    }
    if (lmax >= 2) {
      y[idx + 2] = -0.5 * ctx.ppw->s_l[2] * ctx.shear_ur * dlnf0_dlnq;
    }
    if (lmax >= 3) {
      y[idx + 3] = -0.25 * ctx.l3_ur * dlnf0_dlnq;
    }
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// CopyPerturbationsAcrossSwitch
// Default slot-by-slot migration for NCDM-family species whose layout shape
// never changes (DNCDMSpecies, WdmDecayProductSpecies). The reallocated vector
// arrives zero-initialized, so skipping this restarts the hierarchy from zero
// mid-integration (#372). NCDMSpecies overrides for its fluid-approximation
// collapse and delegates back here when the shape is unchanged.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::CopyPerturbationsAcrossSwitch(const BaseSpecies::PerturbLayout& old_base,
                                                    const BaseSpecies::PerturbLayout& new_base,
                                                    const double* old_y,
                                                    double* new_y,
                                                    const PerturbSwitchContext& /*ctx*/) const {
  const auto& old_l = static_cast<const PerturbLayout&>(old_base);
  const auto& new_l = static_cast<const PerturbLayout&>(new_base);
  if (old_l.q_size < 0 || new_l.q_size < 0) {
    return;
  }
  for (int iq = 0; iq < new_l.q_size; ++iq) {
    const int old_idx = old_l.index_per_q[iq];
    const int new_idx = new_l.index_per_q[iq];
    for (int l = 0; l <= new_l.l_max; ++l) {
      new_y[new_idx + l] = old_y[old_idx + l];
    }
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// PerturbTensorDerivs (layout-based)
// Ports the per-species tensor Boltzmann hierarchy from perturb_derivs.
// GetDlnf0Dlnq is supplied by the concrete subclass:
//   NCDMSpecies → static dlnf0_dlnq_[iq]
//   DNCDMSpecies → pvecback[bg_dlnfdlnq_index + iq]
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::PerturbTensorDerivs(const BaseSpecies::PerturbLayout& base,
                                          double /*tau*/,
                                          const double* y,
                                          double* dy,
                                          const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }

  const perturb_workspace* ppw = ppaw.ppw;
  const perturb_vector* pv     = ppw->pv.get();
  const double* pvecback       = ppw->pvecback.data();
  const double* s_l            = ppw->s_l.data();
  const double k               = ppaw.k;
  const double a               = pvecback[bgm_->index_bg_a_];
  const double a2              = a * a;
  const double cotKgen         = ppw->cotKgen;
  const int lmax               = layout.l_max;

  for (int iq = 0; iq < layout.q_size; ++iq) {
    const double q              = q_[iq];
    const double dlnf0_dlnq     = GetDlnf0Dlnq(iq, pvecback);
    const double epsilon        = std::sqrt(q * q + a2 * M_ * M_);
    const double qk_div_epsilon = k * q / epsilon;
    const int ncdm_idx          = layout.index_per_q[iq];

    dy[ncdm_idx] = -qk_div_epsilon * y[ncdm_idx + 1] -
                   0.25 * _SQRT6_ * y[pv->index_pt_gwdot] * dlnf0_dlnq;

    for (int l = 1; l < lmax; ++l) {
      dy[ncdm_idx + l] = qk_div_epsilon / (2. * l + 1.0) *
                         (l * s_l[l] * y[ncdm_idx + (l - 1)] -
                          (l + 1.) * s_l[l + 1] * y[ncdm_idx + (l + 1)]);
    }

    dy[ncdm_idx + lmax] = qk_div_epsilon * y[ncdm_idx + lmax - 1] -
                          (1. + lmax) * k * cotKgen * y[ncdm_idx + lmax];
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// GetW0ForGwSource  (base-class version: static quadrature weight)
// DNCDMSpecies overrides to use pvecback[bg_lnf_index + iq].
// ─────────────────────────────────────────────────────────────────────────────

double NCDMBaseSpecies::GetW0ForGwSource(int iq, const double* /*pvecback*/) const {
  return w_[iq];
}

// ─────────────────────────────────────────────────────────────────────────────
// ApplyTensorInitialConditions
//
// The hierarchy has Psi_0' = ... - sqrt(6)/4 h' dlnf0/dlnq where a massless species has
// F_0' = ... + sqrt(6) h', so Psi_0 = -1/4 dlnf0/dlnq F_0 while both are of order (k tau)^2.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ApplyTensorInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                   double* y,
                                                   double f0,
                                                   const double* pvecback) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }
  for (int iq = 0; iq < layout.q_size; ++iq) {
    y[layout.index_per_q[iq]] = -0.25 * f0 * GetDlnf0Dlnq(iq, pvecback);
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// ContributeTensorGwSource
// Ports the per-species GW source integral from perturb_total_stress_energy.
// Uses the species's NCDMBaseSpecies::PerturbLayout slot from ppw->pv.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::ContributeTensorGwSource(const BaseSpecies::PerturbLayout& base,
                                               double a,
                                               const double* y,
                                               perturb_workspace* ppw) const {
  const auto& layout     = static_cast<const PerturbLayout&>(base);
  const double* pvecback = ppw->pvecback.data();
  const double a2        = a * a;
  const double factor    = factor_ * std::pow(1. / a, 4);

  double gwncdm = 0.;
  for (int iq = 0; iq < layout.q_size; ++iq) {
    const int idx        = layout.index_per_q[iq];
    const double w0      = GetW0ForGwSource(iq, pvecback);
    const double q       = q_[iq];
    const double q2      = q * q;
    const double epsilon = std::sqrt(q2 + M_ * M_ * a2);

    gwncdm += q2 * q2 / epsilon * w0 *
              (1. / 15. * y[idx] + 2. / 21. * y[idx + 2] + 1. / 35. * y[idx + 4]);
  }

  gwncdm         *= -_SQRT6_ * 4 * a2 * factor;
  ppw->gw_source += gwncdm;
}

// ─────────────────────────────────────────────────────────────────────────────
// Vector modes, vector_method = exact (Cyril Pitrou, class_public v3.4.0)
//
// The massless hierarchy of the ur in the optimal basis at speed q/epsilon. The metric terms are
// derived here rather than taken from class_public, which marks its synchronous one "TBC": in the
// synchronous gauge the metric changes q through dq/dtau = -q h'_ij n^i n^j / 2, so its term is the
// massless one times -1/4 dlnf0/dlnq, without the q/epsilon class_public has (as for the tensor
// hierarchy above). The Newtonian gauge follows by the boost v_newt = v_sync + V, which moves the
// momenta by epsilon n.V: Psi_0^newt = Psi_0^sync + 2 sqrt(2) (epsilon/q) V (1/4 dlnf0/dlnq), so
// its derivative brings (epsilon/q) V' and V d(epsilon/q)/dtau = V (a'/a) a^2 M^2/(q epsilon).
// Both reduce to the ur equations for M -> 0.
// ─────────────────────────────────────────────────────────────────────────────

void NCDMBaseSpecies::RegisterVectorPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                                        perturb_vector* /*pv*/,
                                                        const precision* ppr,
                                                        int& index_pt,
                                                        const perturb_workspace* /*ppw*/,
                                                        int /*gauge*/) {
  auto& layout = static_cast<PerturbLayout&>(base);
  if (ppt_ == nullptr || ppt_->vector_method != vm_exact) {
    return;
  }
  layout.l_max  = LMax(ppr);
  layout.q_size = q_size();
  layout.index_per_q.clear();
  layout.index_per_q.reserve(layout.q_size);
  for (int iq = 0; iq < layout.q_size; ++iq) {
    layout.index_per_q.push_back(index_pt + iq * (layout.l_max + 1));
  }
  index_pt += layout.total_size();
}

void NCDMBaseSpecies::PerturbVectorDerivs(const BaseSpecies::PerturbLayout& base,
                                          double /*tau*/,
                                          const double* y,
                                          double* dy,
                                          const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }

  const perturb_workspace* ppw = ppaw.ppw;
  const perturb_vector* pv     = ppw->pv.get();
  const double* pvecback       = ppw->pvecback.data();
  const double* s_l            = ppw->s_l.data();
  const double k               = ppaw.k;
  const double a               = pvecback[bgm_->index_bg_a_];
  const double a2              = a * a;
  const double a_prime_over_a  = pvecback[bgm_->index_bg_H_] * a;
  const double cotKgen         = ppw->cotKgen;
  const int lmax               = layout.l_max;
  const double V               = y[pv->index_pt_V];
  const double V_prime         = ppw->pvecmetric[ppw->index_mt_V_prime];
  const bool newtonian         = (ppt_->gauge == possible_gauges::newtonian);
  const double ssqrt3 = std::sqrt(1. -
                                  2. * ppaw.perturbations_module->GetBackground()->K / (k * k));

  for (int iq = 0; iq < layout.q_size; ++iq) {
    const double q                   = q_[iq];
    const double minus_quarter_dlnf0 = -0.25 * GetDlnf0Dlnq(iq, pvecback);
    const double epsilon             = std::sqrt(q * q + a2 * M_ * M_);
    const double qk_div_epsilon      = k * q / epsilon;
    const int idx                    = layout.index_per_q[iq];

    dy[idx]     = -qk_div_epsilon * y[idx + 1];
    dy[idx + 1] = qk_div_epsilon / 3. * (y[idx] - 2. * s_l[2] * y[idx + 2]);
    if (newtonian) {
      dy[idx] -= 2. * _SQRT2_ * minus_quarter_dlnf0 *
                 (epsilon / q * V_prime + a_prime_over_a * a2 * M_ * M_ / (q * epsilon) * V);
    }
    else {
      dy[idx + 1] += minus_quarter_dlnf0 * 4. / (3. * _SQRT2_) * ssqrt3 * (-k * V);
    }

    for (int l = 2; l < lmax; ++l) {
      dy[idx + l] = qk_div_epsilon / (2. * l + 1.) *
                    (l * s_l[l] * y[idx + l - 1] - (l + 1.) * s_l[l + 1] * y[idx + l + 1]);
    }
    dy[idx + lmax] = qk_div_epsilon * s_l[lmax] * y[idx + lmax - 1] -
                     (1. + lmax) * k * cotKgen * y[idx + lmax];
  }
}

void NCDMBaseSpecies::ApplyVectorInitialConditions(const BaseSpecies::PerturbLayout& base,
                                                   double* y,
                                                   const double* F,
                                                   double V_newtonian,
                                                   const double* pvecback) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }
  const double a = pvecback[bgm_->index_bg_a_];
  for (int iq = 0; iq < layout.q_size; ++iq) {
    const double minus_quarter_dlnf0 = -0.25 * GetDlnf0Dlnq(iq, pvecback);
    for (int l = 0; l < 4 && l <= layout.l_max; ++l) {
      y[layout.index_per_q[iq] + l] = minus_quarter_dlnf0 * F[l];
    }
    /* The boost to the Newtonian frame with the epsilon/q of this bin. Leaving it at 1 (the
       massless shift) is a dipole error of order (a M/q)^2 V_ini that never decays while V does:
       24% in V at a = 0.01 for m = 0.5 eV in the oct mode, and the gauges disagree. */
    const double q             = q_[iq];
    const double epsilon       = std::sqrt(q * q + a * a * M_ * M_);
    y[layout.index_per_q[iq]] += minus_quarter_dlnf0 * (-2. * _SQRT2_) * epsilon / q * V_newtonian;
  }
}

void NCDMBaseSpecies::ContributeVectorStress(const BaseSpecies::PerturbLayout& base,
                                             double a,
                                             double ssqrt3,
                                             const double* y,
                                             perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (layout.q_size <= 0 || layout.index_per_q.empty()) {
    return;
  }
  const double* pvecback = ppw->pvecback.data();
  const double a2        = a * a;
  const double factor    = factor_ * std::pow(1. / a, 4);

  /* as for the ur: a^2 p pi = -1/3 a^2 (6 sqrt(2)/5) / sqrt(1-2K/k^2) * [rho (F_1 + F_3)], with
     rho F_l -> the momentum integral of q^4/epsilon Psi_l */
  double sum = 0.;
  for (int iq = 0; iq < layout.q_size; ++iq) {
    const int idx        = layout.index_per_q[iq];
    const double q       = q_[iq];
    const double epsilon = std::sqrt(q * q + M_ * M_ * a2);
    sum += q * q * q * q / epsilon * GetW0ForGwSource(iq, pvecback) * (y[idx + 1] + y[idx + 3]);
  }
  ppw->vector_source_pi += -1. / 3. * a2 * 6. * _SQRT2_ / 5. / ssqrt3 * factor * sum;
}

// ── Transfer-source registration (#309) ──────────────────────────────────────

void NCDMBaseSpecies::RegisterTransferSourceIndices(int& index_tp,
                                                    const SourceRequestContext& ctx) {
  class_define_index(index_tp_delta_, ctx.wants_density, index_tp, 1);
  class_define_index(index_tp_theta_, ctx.wants_velocity, index_tp, 1);
}

double NCDMBaseSpecies::BackgroundDensityOverH0Sq(double a, double H0) const {
  double rho = 0.;
  ComputeMomenta(1. / a - 1., nullptr, &rho, nullptr, nullptr, nullptr);
  return rho / (H0 * H0);
}
