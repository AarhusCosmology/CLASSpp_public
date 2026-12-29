// An ultra-light axion (m_ula, Omega_ula) and NEDE's trigger as fuzzy dark matter
// (Omega_trigger_NEDE). The checks:
//
// 1. The private solve against an independent integration of the Klein-Gordon equation, in a fixed
//    radiation + matter universe, for a tracer to m/H = 2000: the effective fluid's density there
//    against the field's cycle average, and the matching error shrinking with the switch epoch as
//    Passaglia & Hu's (m/H_*)^-3 (2201.10238 fig. 3).
// 2. The background matching against TriggerCLASS's closed form (background.c), and the
//    perturbation matching against its closed form (perturbations.c): the same scheme, solved
//    differently.
// 3. Continuity, d rho/d ln a = -3 (rho + p), on both sides of the switch (#517's lesson).
// 4. A standalone axion through a whole run: Omega_ula is reached, and the private H is the main
//    background's.
// 5. NEDE: z_c_NEDE and log10_z_c_NEDE place the transition there, Omega_trigger_NEDE is the
//    trigger's density today, and H(z_star) = H_over_m m_NEDE in the main background, with the
//    trigger in it.
// 6. The refusals.
//
// See docs/superpowers/specs/2026-11-29-nede-trigger-dark-matter-design.md.
#include "ultralight_axion.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "background.h"
#include "background_module.h"
#include "cosmology.h"
#include "nede_species.h"
#include "parser.h"
#include "perturbations_module.h"
#include "test_util.h"

namespace {

/* A radiation + matter universe in units of H0 = 1: H^2 = Omega_r a^-4 + Omega_m a^-3. */
constexpr double kOmegaR = 9e-5;
constexpr double kOmegaM = 0.3;
double H2Fixed(double a) {
  return kOmegaR / (a * a * a * a) + kOmegaM / (a * a * a);
}

UlaProblem TracerProblem(const UlaOtherExpansion& others, double m, double m_over_H_switch) {
  UlaProblem pr;
  pr.m               = m;
  pr.phi_ini         = 1.;
  pr.tracer          = true;
  pr.m_over_H_switch = m_over_H_switch;
  pr.H0              = 1.;
  pr.others          = &others;
  return pr;
}

/* The field's density averaged over its last oscillations before m/H = m_over_H_end, times a^3,
   by RK4 in ln a with 2000 steps per radian of phase, from frozen at m/H = 1e-6. */
double CycleAveragedRhoA3(double m, double m_over_H_end, double& ln_a_end) {
  auto H   = [](double ln_a) { return std::sqrt(H2Fixed(std::exp(ln_a))); };
  auto rhs = [&](double ln_a, double phi, double u, double& dphi, double& du) {
    const double h = H(ln_a);
    dphi           = u / h;
    du             = -3. * u - m * m * phi / h;
  };
  /* start: m/H = 1e-6, deep in radiation domination */
  double ln_a = std::log(std::sqrt(std::sqrt(kOmegaR) * 1e-6 / m));
  double phi  = 1.;
  double u    = -m * m / (5. * H(ln_a));
  /* average rho a^3 over the last 20 periods, weighted by the time spent (d ln a / H) */
  double sum    = 0.;
  double weight = 0.;
  bool stop     = false;
  while (!stop) {
    const double moh = m / H(ln_a);
    const double h   = std::min(1e-3, 5e-4 / moh);
    double k1p       = 0.;
    double k1u       = 0.;
    double k2p       = 0.;
    double k2u       = 0.;
    double k3p       = 0.;
    double k3u       = 0.;
    double k4p       = 0.;
    double k4u       = 0.;
    rhs(ln_a, phi, u, k1p, k1u);
    rhs(ln_a + 0.5 * h, phi + 0.5 * h * k1p, u + 0.5 * h * k1u, k2p, k2u);
    rhs(ln_a + 0.5 * h, phi + 0.5 * h * k2p, u + 0.5 * h * k2u, k3p, k3u);
    rhs(ln_a + h, phi + h * k3p, u + h * k3u, k4p, k4u);
    phi                  += h / 6. * (k1p + 2. * k2p + 2. * k3p + k4p);
    u                    += h / 6. * (k1u + 2. * k2u + 2. * k3u + k4u);
    ln_a                 += h;
    const double moh_new  = m / H(ln_a);
    /* 20 periods = 40 pi rad, at m/H rad per e-fold */
    if (moh_new > m_over_H_end * std::exp(-2. * 40. * _PI_ / m_over_H_end)) {
      const double dt  = h / H(ln_a);
      sum             += (u * u + m * m * phi * phi) / 6. * std::exp(3. * ln_a) * dt;
      weight          += dt;
    }
    stop = moh_new >= m_over_H_end;
  }
  ln_a_end = ln_a;
  return sum / weight;
}

/* 1. */
void CheckAgainstKleinGordon() {
  const UlaOtherExpansion others(H2Fixed, std::log(1e-14), 0.1);
  /* m = 1e11 H0 switches deep in radiation domination (a = 1e-6 at m/H = 10), m = 1e4 H0 in matter
     domination (a = 1.5e-3, five times a_eq) */
  for (double m : {1e11, 1e4}) {
    double ln_a_end;
    const double reference = CycleAveragedRhoA3(m, 2000., ln_a_end);
    std::vector<double> error;
    for (double moh : {10., 20., 40.}) {
      const UlaSolution s = SolveUla(TracerProblem(others, m, moh));
      error.push_back(s.RhoAt(ln_a_end) * std::exp(3. * ln_a_end) / reference - 1.);
    }
    std::printf(
        "1. m = %g H0: rho_ef a^3 at m/H = 2000 against the field's cycle average: switch "
        "at 10 %.1e, 20 %.1e, 40 %.1e\n",
        m,
        error[0],
        error[1],
        error[2]);
    /* Passaglia & Hu: < 1e-3 at 10, falling as (m/H_*)^-3 for a tracer, down to this comparison's
       floor of ~1e-6 (the cycle average over 20 periods, and its own O((H/m)^2) = 2.5e-7). Measured:
       -6.3e-4, 7.1e-5, 4.2e-7 in radiation domination; -5.7e-5, -3.0e-6, -1.3e-6 in matter
       domination, where w = (3/2)(H/m)^2 gave -3.6e-3, -9.1e-4, -2.3e-4. */
    assert(std::fabs(error[0]) < 1e-3);
    assert(std::fabs(error[1]) < std::fabs(error[0]) / 4.);
    assert(std::fabs(error[2]) < std::max(std::fabs(error[1]) / 4., 2e-6));
  }
}

/* 2. */
void CheckMatchingAgainstTriggerClass() {
  /* An arbitrary state in CLASS units: phi, conformal phi', H, conformal H', a, m. */
  const double m = 150.;
  const double a = 5e-4;
  for (double H : {15., 30.}) {
    const double phi     = 0.3;
    const double phi_p   = -0.4 * a * m * phi;  // conformal
    const double H_p     = -1.7 * a * H * H;    // conformal dH/dtau
    const double dH_dlna = H_p / (a * H);
    UlaSolution s;
    s.m = m;
    MatchUlaBackground(m, H, dH_dlna, phi, phi_p / a, s);
    /* TriggerCLASS background.c, after its fluid switch */
    const double factor  = 6. * H * H /
                           (9. * std::pow(H, 4) - 4. * (4. * H * H * m * m + H_p * H_p / (a * a)));
    const double phi_c_p = factor * (4. * H * m * phi + 3. * H * H * phi_p / a / m +
                                     2. * H_p * phi_p / (a * a) / m);
    const double phi_s_p = factor * (3. * H * H * phi - 2. * H_p / a * phi + 4. * H * phi_p / a);
    const double phi_s   = phi_p / a / m - phi_c_p;
    const double rho = 0.5 * m * m *
                       (phi * phi + phi_s * phi_s + 0.5 * (phi_c_p * phi_c_p + phi_s_p * phi_s_p) -
                        phi * phi_s_p + phi_s * phi_c_p) /
                       3.;
    const double db  = std::max({std::fabs(s.dphi_c - phi_c_p),
                                 std::fabs(s.dphi_s - phi_s_p),
                                 std::fabs(s.phi_s - phi_s),
                                 std::fabs(s.rho_ef_switch / rho - 1.)});

    /* TriggerCLASS perturbations.c, at its trigger fluid switch, for one mode */
    background pba{};
    pba.H0 = 1.;
    s.fl_w = {1.5 * (H / m) * (H / m)};
    const UltraLightAxionSpecies sp("ULA", "ula", pba, s);
    double dp = 0.;
    for (double k : {0.01, 0.1, 0.5}) {
      const double dphi     = 2e-3;
      const double dphi_p   = -1.5e-3 * a * m;
      const double hL_prime = 3.2e-2;
      const double phi_c    = phi;
      const double den =
          -8. * std::pow(H * k, 2) * m +
          a * a * m * (9. * std::pow(H, 4) - 4. * (4. * std::pow(H * m, 2) + std::pow(H_p / a, 2)));
      const double ddphi_c_p =
          H / den *
          (2. * k * k * (3. * H * H * dphi + 2. * H_p / a * dphi - 4. * H * dphi_p / a) +
           a * a * m *
               (2. * hL_prime / a * H_p / a * (phi_c_p + phi_s) +
                3. * H * H * m * (hL_prime / a / m * (phi_c_p + phi_s) + 8. * dphi) +
                18. * std::pow(H, 3) * dphi_p / a / m +
                4. * H * m *
                    (hL_prime / a * (phi_c - phi_s_p) + 3. * H_p / a / m * dphi_p / a / m)));
      const double ddphi_s_p =
          -H / (a * a) / m / den *
          (-4. * H * std::pow(k, 4) * dphi -
           2. * std::pow(a * k, 2) * m *
               (H * m * (hL_prime / a / m * (phi_c_p + phi_s) + 4. * dphi) +
                3. * H * H * dphi_p / a / m + 2. * H_p / a * dphi_p / a / m) -
           std::pow(a * a * m, 2) *
               (2. * hL_prime / a * H_p / a * (-phi_c + phi_s_p) + 18. * std::pow(H, 3) * dphi +
                4. * H * m * (hL_prime / a * (phi_c_p + phi_s) - 3. * H_p / a / m * dphi) +
                3. * H * H * m *
                    (hL_prime / a / m * phi_c - hL_prime / a / m * phi_s_p + 8. * dphi_p / a / m)));
      const double ddphi_s     = dphi_p / a / m - ddphi_c_p;
      const double drho        = 0.5 * m * m *
                                 (phi_s * ddphi_c_p - phi_c * ddphi_s_p + ddphi_c_p * phi_c_p +
                                  ddphi_s_p * phi_s_p + ddphi_s * (2. * phi_s + phi_c_p) +
                                  dphi * (2. * phi_c - phi_s_p)) /
                                 3.;
      const double rho_p_theta = k * k * m / (2. * a) *
                                 (dphi * (phi_s + phi_c_p) + ddphi_s * (-phi_c + phi_s_p)) / 3.;
      const double w           = s.fl_w.front();
      double delta;
      double theta;
      sp.MatchPerturbations(k, a, dphi, dphi_p, hL_prime, delta, theta);
      dp = std::max({dp,
                     std::fabs(delta / (drho / s.rho_ef_switch) - 1.),
                     std::fabs(theta / (rho_p_theta / ((1. + w) * s.rho_ef_switch)) - 1.)});
    }
    std::printf(
        "2. H = %g: matching against TriggerCLASS's closed forms: background %.1e, "
        "perturbations %.1e\n",
        H,
        db,
        dp);
    assert(db < 1e-12);
    assert(dp < 1e-11);
  }
}

/* 3. */
void CheckContinuity() {
  const UlaOtherExpansion others(H2Fixed, std::log(1e-12), 0.1);
  UlaProblem pr       = TracerProblem(others, 1e5, 10.);
  pr.tracer           = false;
  pr.phi_ini          = 1e-3;
  const UlaSolution s = SolveUla(pr);
  double before       = 0.;
  double after        = 0.;
  const double h      = 1e-5;
  for (double x = s.kg_ln_a[1]; x < s.fl_ln_a.back() - 0.1; x += 0.0123) {
    if (std::fabs(x - s.ln_a_switch) < 2. * h) {
      continue;
    }
    const double drho = (s.RhoAt(x + h) - s.RhoAt(x - h)) / (2. * h);
    double p;
    if (x < s.ln_a_switch) {
      double phi;
      double u;
      s.FieldAt(x, phi, u);
      p      = (u * u - pr.m * pr.m * phi * phi) / 6.;
      before = std::max(before, std::fabs(drho + 3. * (s.RhoAt(x) + p)) / s.RhoAt(x));
    }
    else {
      double ln_rho;
      double w;
      double dw;
      s.FluidAt(x, ln_rho, w, dw);
      p     = w * s.RhoAt(x);
      after = std::max(after, std::fabs(drho + 3. * (s.RhoAt(x) + p)) / s.RhoAt(x));
    }
  }
  std::printf("3. continuity |d rho/d ln a + 3(rho + p)|/rho: field %.1e, fluid %.1e\n",
              before,
              after);
  /* Both are the interpolation between nodes (4.0e-6 and 5.0e-7 measured): of phi and u at 0.025 rad
     per node, and of ln rho at 0.02 in ln a just after the switch, where w ~ 0.015 still falls fast. */
  assert(before < 1e-5);
  assert(after < 1e-6);
}

/* The main background's H against the private one, at the solve's nodes after a_min. */
double PrivateHAgainstMain(Cosmology& cosmo, const UlaSolution& s, double a_min) {
  const auto& bg = cosmo.GetBackgroundModule();
  double d       = 0.;
  for (size_t i = 0; i < s.fl_ln_a.size(); ++i) {
    if (s.fl_ln_a[i] > std::log(a_min) && s.fl_ln_a[i] < 0.) {
      const double z = std::exp(-s.fl_ln_a[i]) - 1.;
      d = std::max(d, std::fabs(s.fl_H[i] / bg->GetBackgroundAtZ(z)[bg->index_bg_H_] - 1.));
    }
  }
  return d;
}

/* 4. */
void CheckStandalone() {
  for (const char* closure : {"Lambda closes", "Omega_Lambda given"}) {
    FileContent fc = Quiet();
    fc.set("m_ula", "1e-24");
    fc.set("omega_ula", "0.01");
    if (std::string(closure) != "Lambda closes") {
      fc.set("Omega_Lambda", "0.7");
      fc.set("Omega_k", "-0.0");
    }
    Cosmology cosmo(fc);
    const auto* ula = dynamic_cast<const UltraLightAxionSpecies*>(
        cosmo.GetBackgroundModule()->all_species_.at("ULA").get());
    assert(ula != nullptr);
    const double h     = cosmo.GetDerivedParameter("h");
    const double omega = ula->GetOmega0() * h * h;
    const double dH    = PrivateHAgainstMain(cosmo, ula->solution(), 1e-4);
    std::
        printf("4. m_ula = 1e-24 eV (%s): omega_ula %.10f (target 0.01), private H - main H %.1e\n",
               closure,
               omega,
               dH);
    assert(std::fabs(omega / 0.01 - 1.) < 1e-9);
    assert(dH < 1e-6);
  }
}

/* The H that the field was solved with, from its Klein-Gordon equation H (du/d ln a + 3 u) = -m^2 phi
   at the nodes, against the main background's. Not just before the switch to the fluid: the density
   steps there, and the spline of the main table rings. */
double FieldHAgainstMain(Cosmology& cosmo, const UlaSolution& s, double a_min) {
  const auto& bg = cosmo.GetBackgroundModule();
  double d       = 0.;
  for (size_t i = 0; i < s.kg_ln_a.size(); ++i) {
    const double force = s.m * s.m * s.kg_phi[i];
    if (s.kg_ln_a[i] < std::log(a_min) || s.kg_ln_a[i] > std::min(0., s.ln_a_switch - 0.3)) {
      continue;
    }
    const double z = std::exp(-s.kg_ln_a[i]) - 1.;
    const double H = bg->GetBackgroundAtZ(z)[bg->index_bg_H_];
    d              = std::max(d,
                              std::fabs(H * (s.kg_du[i] + 3. * s.kg_u[i]) + force) /
                                  (std::fabs(3. * H * s.kg_u[i]) + std::fabs(force)));
  }
  return d;
}

/* The axion's own H has every density law of the dark energy, also of the one that closes the budget:
   it took them all for a cosmological constant, and the gauges differed by up to 3% in TT. */
void CheckBesideDarkEnergy() {
  using Inputs                                 = std::vector<std::pair<const char*, const char*>>;
  const std::pair<const char*, Inputs> cases[] = {
      {"Lambda", {}},
      {"early dark energy",
       {{"fluid_equation_of_state", "pheno_axion"},
        {"n_pheno_axion", "3"},
        {"log10_axion_ac", "-3.5"},
        {"fraction_fld_ac", "0.1"},
        {"Theta_initial_fld", "2.8"}}},
      {"w0 and wa beside Lambda", {{"Omega_fld", "0.3"}, {"w0_fld", "-0.7"}, {"wa_fld", "-0.5"}}},
      {"w0 and wa, closing", {{"Omega_Lambda", "0"}, {"w0_fld", "-0.7"}, {"wa_fld", "-0.5"}}},
      {"PEDE, closing", {{"Omega_Lambda", "0"}, {"fluid_equation_of_state", "PEDE"}}},
      {"Lambda with a sign switch", {{"z_switch_lambda", "1.7"}}},
  };
  for (const auto& [name, inputs] : cases) {
    for (const char* m : {"1e-32", "1e-27"}) {
      FileContent fc = Quiet();
      fc.set("m_ula", m);
      fc.set("Omega_ula", "0.02");
      for (const auto& [key, value] : inputs) {
        fc.set(key, value);
      }
      Cosmology cosmo(fc);
      const auto& bg  = cosmo.GetBackgroundModule();
      const auto* ula = dynamic_cast<const UltraLightAxionSpecies*>(
          bg->all_species_.at("ULA").get());
      assert(ula != nullptr);
      const double dH = FieldHAgainstMain(cosmo, ula->solution(), 1e-5);
      std::printf("4. m_ula = %s eV beside %s: the field's H - main H %.1e\n", m, name, dH);
      assert(dH < 1e-4);  // 3e-5 measured with the sign switch, else 1e-8
    }
  }
}

/* A scalar field that closes the budget has no density before the background is solved: refused, as
   it is beside Lambda. */
void CheckScalarFieldClosing() {
  FileContent fc = Quiet();
  fc.set("m_ula", "1e-27");
  fc.set("Omega_ula", "0.02");
  fc.set("Omega_Lambda", "0");
  fc.set("Omega_fld", "0");
  fc.set("Omega_scf", "-1");
  fc.set("attractor_ic_scf", "yes");
  fc.set("scf_parameters", "1, 0, 0, 0");
  bool refused = false;
  try {
    Cosmology cosmo(fc);
    cosmo.GetBackgroundModule();
  }
  catch (const std::exception& e) {
    refused = std::string(e.what()).find("cannot give its density") != std::string::npos;
    std::printf("4. beside a closing scalar field: %s\n", e.what());
  }
  assert(refused);
}

/* 5. */
void CheckNede() {
  for (const char* key : {"z_c_NEDE", "log10_z_c_NEDE"}) {
    FileContent fc = Quiet();
    fc.set("f_NEDE", "0.1");
    fc.set(key, std::string(key) == "z_c_NEDE" ? "3000" : "3.4771212547196626");
    fc.set("Omega_trigger_NEDE", "0.01");
    Cosmology cosmo(fc);
    const double z_star = cosmo.GetDerivedParameter("NEDE.z_star");
    const double m      = cosmo.GetDerivedParameter("NEDE.m_NEDE");
    const auto& bg      = cosmo.GetBackgroundModule();
    const double Omega  = bg->GetOmega0Species("NEDE_trigger");
    /* The transition is where everything but NEDE, the trigger included, is H_*^2 (1 - f_NEDE) in
       the main background. Read without NEDE, whose kink there the table's spline rings at. */
    const auto* nede = dynamic_cast<const NEDESpecies*>(bg->all_species_.at("NEDE").get());
    assert(nede != nullptr);
    const std::vector<double> v = bg->GetBackgroundAtZ(z_star);
    const double H_star         = 0.2 * m;
    const double rest           = (v[bg->index_bg_rho_tot_] - v[nede->fluid().bg_rho_index()]) /
                                  (0.9 * H_star * H_star);
    std::printf(
        "5. %s: z_star %.10g, Omega_trigger %.10g, rest of the universe at z_star over "
        "H_*^2 (1 - f_NEDE) - 1 = %.1e\n",
        key,
        z_star,
        Omega,
        rest - 1.);
    assert(std::fabs(z_star / 3000. - 1.) < 1e-12);
    assert(std::fabs(Omega / 0.01 - 1.) < 1e-9);
    assert(std::fabs(rest - 1.) < 1e-6);
  }
}

/* 6. */
void CheckRefusals() {
  FileContent no_mass = Quiet();
  no_mass.set("Omega_ula", "0.01");
  ExpectThrow<std::invalid_argument>(no_mass, "needs 'm_ula'");
  FileContent both = Quiet();
  both.set("m_ula", "1e-22");
  both.set("Omega_ula", "0.01");
  both.set("omega_ula", "0.01");
  ExpectThrow<std::invalid_argument>(both, "exactly one of 'Omega_ula' and 'omega_ula'");
  FileContent mass = Quiet();
  mass.set("m_ula", "0");
  mass.set("Omega_ula", "0.01");
  ExpectThrow<std::runtime_error>(mass, "m_ula = 0 must be positive");
  FileContent beside = Quiet();
  beside.set("m_ula", "1e-22");
  beside.set("Omega_ula", "0.01");
  beside.set("f_NEDE", "0.1");
  beside.set("z_c_NEDE", "3000");
  ExpectThrow<std::invalid_argument>(beside, "cannot be combined with it");
  FileContent iso = Quiet();
  iso.set("m_ula", "1e-22");
  iso.set("Omega_ula", "0.01");
  iso.set("ic", "ad,cdi");
  ExpectThrow<std::invalid_argument>(iso, "only adiabatic initial conditions", true);

  FileContent nede = Quiet();
  nede.set("f_NEDE", "0.1");
  FileContent none = nede;
  ExpectThrow<std::invalid_argument>(none, "exactly one of 'm_NEDE'");
  FileContent two = nede;
  two.set("m_NEDE", "150");
  two.set("z_c_NEDE", "3000");
  ExpectThrow<std::invalid_argument>(two, "exactly one of 'm_NEDE'");
  FileContent negative = nede;
  negative.set("z_c_NEDE", "3000");
  negative.set("Omega_trigger_NEDE", "-0.01");
  ExpectThrow<std::runtime_error>(negative, "must not be negative");
  FileContent early = nede;
  early.set("z_c_NEDE", "3000");
  early.set("ula_switch_m_over_H", "4");
  ExpectThrow<std::runtime_error>(early, "must exceed 1/H_over_m_NEDE");
  FileContent alone = Quiet();
  alone.set("Omega_trigger_NEDE", "0.01");
  ExpectThrow<std::invalid_argument>(alone, "did not read input parameter(s): Omega_trigger_NEDE");
  FileContent iso_nede = nede;
  iso_nede.set("z_c_NEDE", "3000");
  iso_nede.set("Omega_trigger_NEDE", "0.01");
  iso_nede.set("ic", "ad,cdi");
  ExpectThrow<std::invalid_argument>(iso_nede, "only adiabatic initial conditions", true);
  std::printf("6. refusals: ok\n");
}

}  // namespace

int main() {
  CheckAgainstKleinGordon();
  CheckMatchingAgainstTriggerClass();
  CheckContinuity();
  CheckStandalone();
  CheckBesideDarkEnergy();
  CheckScalarFieldClosing();
  CheckNede();
  CheckRefusals();
  std::printf("ultralight_axion_test: all checks passed\n");
  return 0;
}
