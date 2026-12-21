#include "bbn_solver.h"

#include <cmath>
#include <memory>
#include <vector>

#include "bbn_neutrino.h"
#include "bbn_plasma.h"
#include "bbn_rates.h"
#include "bbn_weak.h"
#include "constants.h"
#include "errors.h"
#include "evolver_ndf15.h"

namespace {

/* ---------------------------------------------------------------------------
   The decoupling: the photon-pair plasma and the neutrinos, without baryons,
   against tau = ln(T9_ini / T9).
   --------------------------------------------------------------------------- */

/** ln a, with a = 1 at T9_initial. */
constexpr int kDecLnA = 0;
/** r_nu = a T_nu / T_initial: 1 at the start, where the neutrinos are in
 *  equilibrium, and constant once they have decoupled. Free streaming alone keeps
 *  it at 1, so it moves only through the heating; T_nu is r_nu T_initial / a. With a
 *  in MeV^-1, as the stage has it, r_nu is a T_nu. */
constexpr int kDecNu  = 1;
constexpr int kDecNeq = 2;

/* ---------------------------------------------------------------------------
   The network: the time and the abundances on a stage, against x = ln a, with a
   in MeV^-1 as in bbn_stage.h. The abundances run in kNuclides order, which is why
   that enum is documented as part of the interface.
   --------------------------------------------------------------------------- */

constexpr int kNetTime = 0;
constexpr int kNetY    = 1;
constexpr int kNetNeq  = kNetY + kBbnNumNuclides;
/** A history row: x, then the state vector. */
constexpr int kHistoryStride = 1 + kNetNeq;

/** Standard-Model neutrino flavours, which share one temperature in the decoupling. */
constexpr double kStandardNeutrinos = 3.0;

/** (8/7)(11/4)^(4/3): N_eff per unit rho_nu/rho_gamma. */
const double kNeffPerRatio = 8.0 / 7.0 * std::pow(11.0 / 4.0, 4.0 / 3.0);

/** The pairs are gone, for the purpose of continuing a stage by free streaming,
 *  below this temperature in units of m_e: their density is then ~e^-20 of the
 *  photons'. */
constexpr double kPairsGone = 20.0;

/** Photon temperature in MeV at the decoupling's coordinate tau = ln(T9_ini / T9). */
inline double TemperatureMeV(double tau, double T9_initial) {
  return MeVFromT9(T9_initial * std::exp(-tau));
}

/** Everything the decoupling's right-hand side needs. */
struct DecouplingWorkspace {
  const BbnInput* input               = nullptr;
  const BbnPlasma* plasma             = nullptr;
  const BbnNeutrinoTransfer* neutrino = nullptr; /**< null -> instantaneous decoupling */
  double T9_initial                   = 0.0;
  double T_initial_mev                = 0.0;
  std::vector<double> lna; /**< ln a at each sample */
  std::vector<double> rnu; /**< r_nu at each sample */
};

/** The densities of the decoupling at photon temperature T, scale factor a (= 1 at
 *  the start) and neutrino ratio r_nu. */
struct DecouplingDensities {
  BbnEmState em{};
  double rho_nu  = 0.0; /**< the three Standard-Model flavours, heated */
  double rho_rad = 0.0; /**< everything: em, the neutrinos, delta_neff and rho_extra */
};

DecouplingDensities Densities(double T, double a, double r_nu, const DecouplingWorkspace& ws) {
  /* The Standard-Model neutrinos start in equilibrium with the plasma and are
     heated by it as they decouple. Radiation beyond them has free-streamed since
     before the start, at the instantaneous-decoupling temperature. */
  const double T_free = ws.T_initial_mev / a;
  DecouplingDensities d;
  d.em                   = ws.plasma->ElectromagneticState(T);
  d.rho_nu               = BbnPlasma::RhoNeutrino(r_nu * T_free, kStandardNeutrinos);
  const double rho_free  = BbnPlasma::RhoNeutrino(T_free, ws.input->delta_neff);
  const double rho_extra = ws.input->rho_extra ? ws.input->rho_extra(a) : 0.0;
  d.rho_rad              = d.em.rho + d.rho_nu + rho_free + rho_extra;
  return d;
}

/** The decoupling's right-hand side, in tau = ln(T9_ini/T9).
 *
 *  Per unit time first, converted at the end by dividing by dtau/dt. Energy
 *  conservation of the photon-pair plasma, which loses Q to the neutrinos:
 *      dT/dt = [ -3H(rho + p) - Q ] / (d rho/dT),
 *  and d(a T_nu)/dt = a Q / (d rho_nu/d T_nu), the free-streaming -H T_nu cancelling
 *  against the growth of a. With rho_nu ~ T_nu^4 that is dr_nu/dt = r_nu Q / 4 rho_nu. */
void DecouplingDerivs(double tau, double* y, double* dy, const DecouplingWorkspace& ws) {
  const double T9   = ws.T9_initial * std::exp(-tau);
  const double T    = MeVFromT9(T9);
  const double a    = std::exp(y[kDecLnA]);
  const double r_nu = y[kDecNu];

  const DecouplingDensities d = Densities(T, a, r_nu, ws);
  const double H              = BbnPlasma::HubbleFromRho(d.rho_rad);
  const double T_nu           = r_nu * ws.T_initial_mev / a;
  const double heating        = ws.neutrino != nullptr ? ws.neutrino->Rate(T, T_nu) : 0.0;

  const double dT_dt    = (-3.0 * H * (d.em.rho + d.em.pressure) - heating) / d.em.drho_dT;
  const double dr_nu_dt = r_nu * heating / (4.0 * d.rho_nu);

  /* tau = ln(T9_ini/T9) increases as the universe cools, so dtau/dt > 0. */
  const double dtau_dt = -dT_dt / T;
  class_test(!(dtau_dt > 0.0),
             "BBN temperature stopped decreasing at T9=%g (dtau/dt=%g); the "
             "integration variable is no longer monotonic",
             T9,
             dtau_dt);

  dy[kDecLnA] = H / dtau_dt;
  dy[kDecNu]  = dr_nu_dt / dtau_dt;
}

/** n points evenly spaced from 0 to end, the last one exactly end.
 *
 *  end * i / (n - 1.0) can round one ULP past end at i = n - 1, depending on the
 *  build: without -ffast-math it does for 7 of 64 (T9_initial, T9_final) pairs at 400
 *  points, while -ffast-math multiplies by the reciprocal and lands on or below it. ndf15
 *  ends exactly on the end and writes a sample only once it has reached it, so a point
 *  past the end was never written. The history then kept a zero last row, and the
 *  weak-rate table a last node at the starting T_nu, which moved Y_p by more than 1e-8
 *  at 455 nodes (code review of #534; bbn_solver_test covers both in a build without
 *  -ffast-math). */
std::vector<double> SampleGrid(double end, int n) {
  std::vector<double> grid(n);
  for (int i = 0; i < n; ++i) {
    grid[i] = end * i / (n - 1.0);
  }
  grid.back() = end;
  return grid;
}

/** The decoupling stage's momenta: quadratic in the index, dense where a Fermi-Dirac
 *  spectrum bends and sparse in its exponential tail, out to y = 60, where the weak
 *  integrals stop for a thermal spectrum. */
std::vector<double> StageMomenta(int n) {
  constexpr double kYMax = 60.0;
  std::vector<double> y(n);
  for (int j = 0; j < n; ++j) {
    const double u = j / (n - 1.0);
    y[j]           = kYMax * u * u;
  }
  y.back() = kYMax;
  return y;
}

/** The checks both entry points need. */
void CheckCommonInput(const BbnInput& input) {
  class_test_severe(!(input.T9_initial > input.T9_final),
                    "BBN needs T9_initial (%g) above T9_final (%g)",
                    input.T9_initial,
                    input.T9_final);
  class_test_severe(!(input.tolerance > 0.),
                    "BBN needs a positive integration tolerance, got %g",
                    input.tolerance);
  class_test_severe(input.neutrino_heating && input.neutrino_rates_file.empty(),
                    "BBN neutrino heating requires the decoupling rate file");
  /* The samples carry the stage's splines and the weak-rate table, and a cubic
     needs four. */
  class_test_severe(input.weak_table_points < 4,
                    "BBN weak_table_points must be at least 4, got %d",
                    input.weak_table_points);
  class_test_severe(input.stage_momenta < 4,
                    "BBN stage_momenta must be at least 4, got %d",
                    input.stage_momenta);
  /* A physical parameter a sampler varies, so it rejects the point. */
  class_test(!(input.electron_mass > 0.),
             "BBN needs a positive electron mass, got m_e/m_e,lab = %g",
             input.electron_mass);
}

BbnPlasmaOptions PlasmaOptions(const BbnInput& input) {
  BbnPlasmaOptions options;
  options.electron_mass_mev = input.electron_mass * kElectronMassMeV;
  options.qed               = input.qed_plasma;
  return options;
}

/* ---------------------------------------------------------------------------
   The network on a stage.
   --------------------------------------------------------------------------- */

struct NetworkWorkspace {
  const BbnRates* rates         = nullptr;
  const BbnNeutrinoStage* stage = nullptr;
  const BbnWeakTable* weak      = nullptr;
  double eta_end                = 0.0; /**< eta at the end, = today */
  double z_end                  = 0.0; /**< a T_gamma at the end */
  std::vector<double> history;         /**< flattened rows of (x, the state vector) */
};

/** The network's right-hand side, in x = ln a.
 *
 *  The stage gives T_gamma and the energy density of everything but the baryons.
 *  n_b a^3 is constant and n_gamma ~ T_gamma^3, so eta = eta_end (z_end/z)^3, z = a T_gamma. */
void NetworkDerivs(double x, double* y, double* dy, const NetworkWorkspace& ws) {
  const BbnStageState s = ws.stage->At(x);
  const double T        = s.T_gamma;
  const double T9       = T / MeVFromT9(1.0);
  const double ratio    = ws.z_end / s.z;
  const double eta      = ws.eta_end * ratio * ratio * ratio;
  const double* Y       = &y[kNetY];

  const double n_gamma_cm3 = BbnPlasma::NumberDensityPhoton(T);
  const double n_b_cm3     = eta * n_gamma_cm3;
  const double n_b_mev3    = n_b_cm3 * BbnPlasma::InvCm3ToMeV3();

  double sum_Y  = 0.0;
  double sum_Ym = 0.0;
  for (int i = 0; i < kBbnNumNuclides; ++i) {
    sum_Y  += Y[i];
    sum_Ym += Y[i] * kNuclides[i].atomic_mass_mev;
  }
  const double rho_b = n_b_mev3 * (sum_Ym + 1.5 * T * sum_Y);
  const double H     = BbnPlasma::HubbleFromRho(s.rho_rad + rho_b);

  /* --- abundance rates, per second ------------------------------------------ */
  double dYdt[kBbnNumNuclides] = {0.0};

  double lambda_np = 0.0;
  double lambda_pn = 0.0;
  ws.weak->Rates(x, &lambda_np, &lambda_pn);
  const double weak_flow  = lambda_np * Y[kNucN] - lambda_pn * Y[kNucP];
  dYdt[kNucN]            -= weak_flow;
  dYdt[kNucP]            += weak_flow;

  for (int r = 0; r < kBbnNumReactions; ++r) {
    const BbnReaction& rxn = kReactions[r];

    /* Flows are reactions per baryon per second. The n_b power is one less
       than the number of particles on that side, because dividing the reaction
       density by n_b turns each Y back into a number density except one. */
    /* One fit evaluation per reaction: the reverse rate is that same forward
       rate times a detailed-balance ratio, so calling BbnRates::Reverse would
       re-evaluate the REACLIB exponential sum a second time for nothing. */
    const double lambda_forward = ws.rates->Forward(r, T9);

    double forward = ReactionPrefactor(rxn.reactants, rxn.n_reactants) * lambda_forward;
    for (int i = 0; i < rxn.n_reactants; ++i) {
      forward *= Y[rxn.reactants[i]];
    }
    for (int i = 1; i < rxn.n_reactants; ++i) {
      forward *= n_b_cm3;
    }

    double reverse = ReactionPrefactor(rxn.products, rxn.n_products) * lambda_forward *
                     ws.rates->ReverseOverForward(r, T9);
    for (int i = 0; i < rxn.n_products; ++i) {
      reverse *= Y[rxn.products[i]];
    }
    for (int i = 1; i < rxn.n_products; ++i) {
      reverse *= n_b_cm3;
    }

    const double net = forward - reverse;
    for (int i = 0; i < rxn.n_reactants; ++i) {
      dYdt[rxn.reactants[i]] -= net;
    }
    for (int i = 0; i < rxn.n_products; ++i) {
      dYdt[rxn.products[i]] += net;
    }
  }

  dy[kNetTime] = 1.0 / H;
  for (int i = 0; i < kBbnNumNuclides; ++i) {
    dy[kNetY + i] = dYdt[i] / H;
  }
}

/** Thermal number-density scale (m T / 2 pi hbar^2)^{3/2} in cm^-3, for the Saha
 *  initial conditions. Deliberately the same expression detailed balance uses. */
double ThermalScale(const BbnNuclide& nuc, double T_mev) {
  const double theta = NuclearMassMeV(nuc) * T_mev / (2.0 * _PI_);
  return std::pow(theta, 1.5) / BbnPlasma::InvCm3ToMeV3();
}

/** Nuclear statistical equilibrium abundances at the starting temperature.
 *
 *  n and p come from the stationary point of the ACTUAL weak rates rather than a
 *  Boltzmann factor, so the initial condition is consistent with the integrand the
 *  solver will use -- and with the stage's spectrum, which matters once the electron
 *  neutrinos are underpopulated. Everything heavier follows from Saha with the
 *  proton and neutron densities eliminated in favour of their abundances. */
void SahaInitialConditions(
    double lambda_np, double lambda_pn, double T_mev, double n_b_cm3, double* Y) {
  Y[kNucN] = lambda_pn / (lambda_np + lambda_pn);
  Y[kNucP] = 1.0 - Y[kNucN];

  const double n_n    = Y[kNucN] * n_b_cm3;
  const double n_p    = Y[kNucP] * n_b_cm3;
  const double base_n = n_n / (kNuclides[kNucN].g * ThermalScale(kNuclides[kNucN], T_mev));
  const double base_p = n_p / (kNuclides[kNucP].g * ThermalScale(kNuclides[kNucP], T_mev));

  for (int i = 0; i < kBbnNumNuclides; ++i) {
    if (i == kNucN || i == kNucP) {
      continue;
    }
    const BbnNuclide& nuc = kNuclides[i];
    const int Z           = nuc.Z;
    const int N           = nuc.A - nuc.Z;

    /* Binding energy. Atomic masses are correct here: the Z electrons appear on
       both sides and cancel. */
    const double binding = Z * kNuclides[kNucP].atomic_mass_mev +
                           N * kNuclides[kNucN].atomic_mass_mev - nuc.atomic_mass_mev;

    const double n_i = nuc.g * ThermalScale(nuc, T_mev) * std::pow(base_p, Z) *
                       std::pow(base_n, N) * std::exp(binding / T_mev);
    Y[i]             = n_i / n_b_cm3;
  }
}

/** The n <-> p rates along the network's range, at the stage's own samples so that
 *  the spectrum is never interpolated in time
 *  (docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md). The table starts
 *  at the last sample at or before x_start, and continues past the stage's last
 *  sample, where the stage free-streams, at that sample's spacing. */
BbnWeakTable WeakTableOnStage(const BbnWeakRates& weak,
                              const BbnNeutrinoStage& stage,
                              double x_start,
                              double x_end) {
  const int n_samples = stage.Samples();
  int first           = 0;
  while (first + 1 < n_samples && stage.LnA(first + 1) <= x_start) {
    ++first;
  }

  std::vector<double> x;
  std::vector<int> sample;
  for (int i = first; i < n_samples; ++i) {
    x.push_back(stage.LnA(i));
    sample.push_back(i);
    if (stage.LnA(i) >= x_end) {
      break;
    }
  }
  const int last    = n_samples - 1;
  const double step = stage.LnA(last) - stage.LnA(last - 1);
  /* An x_end within rounding of the last sample is the last sample: T9_final is
     reached through exp(-ln(T9_ini/T9_final)), which can land an ULP either side, and
     a node an ULP away would put a zero-width interval into the spline. The table
     holds its end value beyond its last node. */
  if (x_end - x.back() > 1.0e-9 * step) {
    /* Free streaming past the last sample, at its spacing, ending exactly on x_end. */
    const int extra   = static_cast<int>(std::ceil((x_end - x.back()) / step));
    const double from = x.back();
    for (int k = 1; k <= extra; ++k) {
      x.push_back(k == extra ? x_end : from + (x_end - from) * k / extra);
      sample.push_back(last);
    }
  }
  /* A cubic spline needs four nodes; a range that falls inside one sample interval
     gets them from the samples around it. */
  while (x.size() < 4 && sample.front() > 0) {
    sample.insert(sample.begin(), sample.front() - 1);
    x.insert(x.begin(), stage.LnA(sample.front()));
  }
  class_test_severe(x.size() < 4,
                    "BBN: the neutrino stage gives only %zu weak-rate nodes over the network",
                    x.size());

  std::vector<double> np(x.size());
  std::vector<double> pn(x.size());
  for (std::size_t k = 0; k < x.size(); ++k) {
    const double ln_a = x[k];
    const int i       = sample[k];
    const double T    = stage.TGamma(ln_a);
    weak.Rates(
        T,
        [&stage, i, ln_a](double energy_mev) {
          BbnNeutrinoOccupation o;
          o.f = stage.Occupation(i, ln_a, energy_mev, &o.d1, &o.d2);
          return o;
        },
        stage.TailTemperature(i, ln_a),
        &np[k],
        &pn[k]);
  }
  return {x, np, pn};
}

/** The history of the last pass as a table: the state vector in CLASS's units.
 *
 *  z comes from the scale factor. After T9_final (0.86 keV) the pairs are long gone, so
 *  T_g a is constant from there to today and 1 + z = (T_final / T_cmb) a_final / a.
 *
 *  t is cosmic time. The state counts it from the start, where the universe is
 *  radiation dominated, so the table adds t_initial = 1/(2H) there: 0.010 s at T9 = 100.
 *  The muons, which the decoupling leaves out, make that start uncertain by an
 *  estimated 1e-4 s or less. 1/(2H) holds for radiation only: a rho_extra that is not
 *  radiation at T9_initial and matters there shifts the whole column. Nothing in CLASS
 *  sets one.
 *
 *  T_nu is the temperature of a thermal spectrum with the stage's neutrino energy
 *  density: for the momentum-averaged decoupling, its own T_nu. */
OutputTable HistoryTable(const NetworkWorkspace& ws,
                         const BbnInput& input,
                         const std::vector<double>& T_rows_mev) {
  /* The Y_i titles, in kNuclides order. */
  static constexpr const char* kAbundanceColumns[kBbnNumNuclides] =
      {"Y_n", "Y_p", "Y_D", "Y_T", "Y_He3", "Y_He4", "Y_Li6", "Y_Li7", "Y_Be7"};

  const int rows            = input.history_rows;
  const double* last        = &ws.history[static_cast<std::size_t>(rows - 1) * kHistoryStride];
  const double x_final      = last[0];
  const double one_plus_z_f = input.T9_final * 1.0e9 / input.T_cmb;

  /* dt/dx is 1/H. */
  std::vector<double> y_first(ws.history.begin() + 1, ws.history.begin() + kHistoryStride);
  std::vector<double> dy_first(kNetNeq);
  NetworkDerivs(ws.history[0], y_first.data(), dy_first.data(), ws);
  const double t_initial = 0.5 * dy_first[kNetTime];

  /* rho_nu of three thermal flavours at T = 1 MeV, for the energy-equivalent T_nu. */
  const double rho_nu_unit = BbnPlasma::RhoNeutrino(1.0, kStandardNeutrinos);

  OutputTable table("BBN");
  table.ReserveRows(static_cast<std::size_t>(rows));
  table.AddNote("Y_i = n_i / n_b, the number of nuclei of species i per baryon.");
  table.AddNote(
      "T_nu is the temperature of three thermal neutrino flavours with the neutrinos'\n"
      "energy density.");
  table.AddNote(
      "Abundances far below the evolver's absolute error floor (1e-15) are noise and can come\n"
      "out slightly NEGATIVE: the solver does not resolve them, and does not need to. Every\n"
      "abundance is comfortably positive by the time it matters: the smallest one reported\n"
      "as a result, Li7+Be7, ends near 5e-10.");
  for (int r = 0; r < rows; ++r) {
    const double* row     = &ws.history[static_cast<std::size_t>(r) * kHistoryStride];
    const double x        = row[0];
    const double* y       = row + 1;
    const BbnStageState s = ws.stage->At(x);
    const double ratio    = ws.z_end / s.z;
    table.Set("z", one_plus_z_f * std::exp(x_final - x) - 1.0);
    table.Set("t [s]", t_initial + y[kNetTime]);
    table.Set("T_g [K]", T_rows_mev[r] / MeVFromT9(1.0) * 1.0e9);
    table.Set("T_nu/T_g", std::pow(s.rho_nu / rho_nu_unit, 0.25) / s.T_gamma);
    table.Set("eta", ws.eta_end * ratio * ratio * ratio);
    for (int i = 0; i < kBbnNumNuclides; ++i) {
      table.Set(kAbundanceColumns[i], y[kNetY + i]);
    }
    table.EndRow();
  }
  return table;
}

}  // namespace

BbnDecoupling SolveNeutrinoDecoupling(const BbnInput& input) {
  CheckCommonInput(input);

  const BbnPlasma plasma(PlasmaOptions(input));
  std::unique_ptr<BbnNeutrinoTransfer> neutrino;
  if (input.neutrino_heating) {
    neutrino = std::make_unique<BbnNeutrinoTransfer>(input.neutrino_rates_file,
                                                     plasma.ElectronMassMeV());
  }

  const int n_samples = input.weak_table_points;
  DecouplingWorkspace ws;
  ws.input         = &input;
  ws.plasma        = &plasma;
  ws.neutrino      = neutrino.get();
  ws.T9_initial    = input.T9_initial;
  ws.T_initial_mev = MeVFromT9(input.T9_initial);
  ws.lna.assign(n_samples, 0.0);
  ws.rnu.assign(n_samples, 1.0);

  std::vector<double> y(kDecNeq, 0.0);
  y[kDecNu] = 1.0;

  std::vector<int> used_in_output(kDecNeq, 1);
  const double tau_end          = std::log(input.T9_initial / input.T9_final);
  const std::vector<double> tau = SampleGrid(tau_end, n_samples);

  auto derivs = [&ws](double t, double* y_t, double* dy) { DecouplingDerivs(t, y_t, dy, ws); };
  auto output = [&ws](double /*tau*/, double* y_t, double* /*dy*/, int index) {
    ws.lna[index] = y_t[kDecLnA];
    ws.rnu[index] = y_t[kDecNu];
  };

  EvolverOptions options;
  options.rtol            = input.tolerance;
  options.used_in_output  = used_in_output.data();
  options.output          = output;
  options.x_sampling      = tau.data();
  options.x_sampling_size = n_samples;

  evolver_ndf15(derivs, 0.0, tau_end, y.data(), kDecNeq, options);

  /* The stage, in its units: a in MeV^-1, so a = a_here / T_initial, and the
     comoving densities are a^4 rho. The neutrinos are thermal at a T_nu = r_nu. */
  BbnDecoupling result;
  BbnStageSamples& stage = result.stage;
  stage.y                = StageMomenta(input.stage_momenta);
  const double ln_T_ini  = std::log(ws.T_initial_mev);
  for (int i = 0; i < n_samples; ++i) {
    const double T              = TemperatureMeV(tau[i], input.T9_initial);
    const double a              = std::exp(ws.lna[i]);
    const double r_nu           = ws.rnu[i];
    const double a_mev          = a / ws.T_initial_mev;
    const double a2             = a_mev * a_mev;
    const DecouplingDensities d = Densities(T, a, r_nu, ws);
    stage.ln_a.push_back(ws.lna[i] - ln_T_ini);
    stage.z.push_back(a_mev * T);
    stage.rho_rad.push_back(a2 * a2 * d.rho_rad);
    stage.rho_nu.push_back(a2 * a2 * d.rho_nu);
    /* Stored against its own temperature, the thermal spectrum's ratio is 1 exactly. */
    stage.w.push_back(r_nu);
    for (double y_j : stage.y) {
      const double e = std::exp(-y_j / r_nu);
      stage.f_nue.push_back(e / (1.0 + e));
    }
  }

  const double z_end   = stage.z.back();
  result.neff_standard = kNeffPerRatio * stage.rho_nu.back() / BbnPlasma::RhoPhoton(z_end);
  result.aT_ratio      = z_end / stage.z.front();
  return result;
}

BbnResult SolveBbn(const BbnInput& input) {
  class_test_severe(input.rates_file.empty(), "BBN solve requires a reaction-rate file");
  CheckCommonInput(input);
  return SolveBbn(input, BbnNeutrinoStage(SolveNeutrinoDecoupling(input).stage));
}

BbnResult SolveBbn(const BbnInput& input, const BbnNeutrinoStage& stage) {
  class_test_severe(input.rates_file.empty(), "BBN solve requires a reaction-rate file");
  CheckCommonInput(input);
  /* The first and the last row are the two ends of the integration. */
  class_test_severe(input.history_rows < 2,
                    "BBN history_rows must be at least 2, got %d",
                    input.history_rows);
  /* Numeric physical inputs, so these reject the point rather than aborting --
     a sampler can reach them, unlike the configuration checks above. */
  class_test(!(input.omega_b > 0.), "BBN needs a positive omega_b, got %g", input.omega_b);
  class_test(!(input.T_cmb > 0.), "BBN needs a positive T_cmb, got %g K", input.T_cmb);
  class_test(!(input.tau_n > 0.), "BBN needs a positive neutron lifetime, got %g s", input.tau_n);

  /* The stage must cover the network: from T9_initial, where the network starts in
     equilibrium, to T9_final, or to where free streaming can continue it. */
  const double T_initial_mev = MeVFromT9(input.T9_initial);
  const double T_final_mev   = MeVFromT9(input.T9_final);
  const int last_sample      = stage.Samples() - 1;
  const double T_first_stage = stage.TGamma(stage.LnA(0));
  const double T_last_stage  = stage.TGamma(stage.LnA(last_sample));
  class_test_severe(T_first_stage < T_initial_mev * (1.0 - 1.0e-12),
                    "BBN: the neutrino stage starts at T_gamma = %g MeV, below the network's "
                    "start at T9_initial = %g (%g MeV)",
                    T_first_stage,
                    input.T9_initial,
                    T_initial_mev);
  const double m_e_mev = input.electron_mass * kElectronMassMeV;
  class_test_severe(T_last_stage > T_final_mev && m_e_mev / T_last_stage < kPairsGone,
                    "BBN: the neutrino stage ends at T_gamma = %g MeV (m_e/T = %g), before "
                    "T9_final and before the pairs are gone (m_e/T >= %g), so it cannot be "
                    "continued by free streaming",
                    T_last_stage,
                    m_e_mev / T_last_stage,
                    kPairsGone);

  const BbnRates rates(input.rates_file);
  const BbnWeakRates weak(input.tau_n,
                          input.electron_mass,
                          256,
                          {input.weak_radiative, input.weak_finite_mass});

  /* The history rows, evenly spaced in ln T, and where the stage has those
     temperatures. The first and the last are the ends of the integration. */
  const int rows = input.history_rows;
  std::vector<double> T_rows(rows);
  std::vector<double> x_rows(rows);
  const std::vector<double> ln_T_steps = SampleGrid(std::log(input.T9_initial / input.T9_final),
                                                    rows);
  for (int r = 0; r < rows; ++r) {
    T_rows[r] = r == rows - 1 ? T_final_mev : T_initial_mev * std::exp(-ln_T_steps[r]);
    x_rows[r] = stage.LnAAt(T_rows[r]);
  }
  T_rows.front()       = T_initial_mev;
  x_rows.front()       = stage.LnAAt(T_initial_mev);
  const double x_start = x_rows.front();
  const double x_end   = x_rows.back();

  const BbnWeakTable weak_table = WeakTableOnStage(weak, stage, x_start, x_end);

  NetworkWorkspace ws;
  ws.rates = &rates;
  ws.stage = &stage;
  ws.weak  = &weak_table;
  ws.z_end = stage.Z(x_end);

  std::vector<int> used_in_output(kNetNeq, 1);
  std::vector<double> y(kNetNeq, 0.0);

  /* omega_b fixes the baryon MASS density; eta is a NUMBER ratio. The conversion
     divides by the mean mass per baryon, sum_i Y_i m_i, which depends on the final
     composition and so depends weakly on the answer -- about 0.2% between a
     helium-free and a helium-rich mixture. Iterating removes that entirely
     instead of hiding it in a fixed omega_b-to-eta coefficient. */
  const double rho_crit_cgs_per_h2 = 1.87847e-29; /* g cm^-3 */
  const double T_cmb_mev           = input.T_cmb * _k_B_ / _eV_ * 1.0e-6;
  const double n_gamma_today       = BbnPlasma::NumberDensityPhoton(T_cmb_mev);
  const double mev_to_gram         = 1.0e6 * _eV_ / (_c_ * _c_) * 1.0e3;

  BbnResult result;
  result.abundances.assign(kBbnNumNuclides, 0.0);

  /* First guess at the mean mass per baryon, for a hydrogen-plus-helium mixture
     with helium mass fraction kGuessYp:
         <m> = 1 / [ (1-Y)/m_H + 4Y/m_He ].
     Starting from pure hydrogen instead is 0.18% out and costs an extra pass; the
     guess below is within ~3e-5 of every composition this solver produces, so one
     correction pass suffices. It is only a starting point -- the loop measures the
     real value and the break criterion, not the guess, sets the accuracy. */
  constexpr double kGuessYp = 0.245;
  double mean_mass_mev      = 1.0 / ((1.0 - kGuessYp) / kNuclides[kNucP].atomic_mass_mev +
                                     4.0 * kGuessYp / kNuclides[kNucHe4].atomic_mass_mev);
  double eta_target         = 0.0;

  auto derivs = [&ws](double x, double* y_x, double* dy) { NetworkDerivs(x, y_x, dy, ws); };
  auto output = [&ws](double x, double* y_x, double* /*dy*/, int index) {
    double* row = &ws.history[static_cast<std::size_t>(index) * kHistoryStride];
    row[0]      = x;
    for (int i = 0; i < kNetNeq; ++i) {
      row[1 + i] = y_x[i];
    }
  };

  EvolverOptions options;
  options.rtol            = input.tolerance;
  options.used_in_output  = used_in_output.data();
  options.output          = output;
  options.x_sampling      = x_rows.data();
  options.x_sampling_size = rows;

  /* --- the network, refining the mean baryon mass --------------------------- */
  for (int iteration = 0; iteration < 8; ++iteration) {
    eta_target = rho_crit_cgs_per_h2 * input.omega_b / (mean_mass_mev * mev_to_gram) /
                 n_gamma_today;
    /* After T9_final the pairs are long gone and nothing heats the photons, so eta
       at the end is eta today. */
    ws.eta_end = eta_target;

    /* Every pass records the history and the last one's is kept. ndf15 interpolates
       to the samples instead of stepping to them, so the cost is not measurable
       against a 3% noise (docs/superpowers/specs/2026-12-04-bbn-history-output-design.md). */
    ws.history.assign(static_cast<std::size_t>(rows) * kHistoryStride, 0.0);

    const BbnStageState start = stage.At(x_start);
    const double ratio        = ws.z_end / start.z;
    const double eta_initial  = eta_target * ratio * ratio * ratio;
    double lambda_np          = 0.0;
    double lambda_pn          = 0.0;
    weak_table.Rates(x_start, &lambda_np, &lambda_pn);
    y.assign(kNetNeq, 0.0);
    SahaInitialConditions(lambda_np,
                          lambda_pn,
                          start.T_gamma,
                          eta_initial * BbnPlasma::NumberDensityPhoton(start.T_gamma),
                          &y[kNetY]);

    evolver_ndf15(derivs, x_start, x_end, y.data(), kNetNeq, options);

    double new_mean = 0.0;
    for (int i = 0; i < kBbnNumNuclides; ++i) {
      new_mean += y[kNetY + i] * kNuclides[i].atomic_mass_mev;
    }
    const double shift = std::fabs(new_mean - mean_mass_mev) / mean_mass_mev;
    mean_mass_mev      = new_mean;
    /* eta is inversely proportional to the mean mass, and D/H -- the most
       eta-sensitive output -- responds as dln(D/H)/dln(eta) ~ -1.6. Converging
       this to 1e-8 therefore pins eta far below every other error in the problem.
       The previous 1e-12 bought nothing and cost two further passes. */
    if (shift < 1.0e-8) {
      break;
    }
  }

  result.eta_final = eta_target;

  /* --- report -------------------------------------------------------------- */
  for (int i = 0; i < kBbnNumNuclides; ++i) {
    result.abundances[i] = y[kNetY + i];
  }

  const double Y_p   = y[kNetY + kNucP];
  const double Y_he4 = y[kNetY + kNucHe4];

  result.Yp_nucleon = 4.0 * Y_he4;
  result.Yp_mass    = Y_he4 * kNuclides[kNucHe4].atomic_mass_mev / mean_mass_mev;
  result.DoverH     = y[kNetY + kNucD] / Y_p;
  /* Tritium beta-decays to He3, and Be7 electron-captures to Li7, both long after
     BBN freezes out; the observable quantities are the sums. */
  result.He3overH = (y[kNetY + kNucHe3] + y[kNetY + kNucT]) / Y_p;
  result.Li7overH = (y[kNetY + kNucLi7] + y[kNetY + kNucBe7]) / Y_p;
  result.Li6overH = y[kNetY + kNucLi6] / Y_p;
  result.eta10    = result.eta_final * 1.0e10;

  const BbnStageState end = stage.At(x_end);
  result.neff_standard    = kNeffPerRatio * end.rho_nu / BbnPlasma::RhoPhoton(end.T_gamma);
  result.aT_ratio         = end.z / stage.Z(x_start);
  result.time_final       = y[kNetTime];

  result.history = HistoryTable(ws, input, T_rows);

  return result;
}
