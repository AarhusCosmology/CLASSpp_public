#include "fluid.h"

#include <cmath>
#include <stdexcept>
#include <string>

#include "axion_ede_fluid.h"
#include "background.h"
#include "background_module.h"
#include "errors.h"
#include "parser.h"
#include "perturbations.h"
#include "perturbations_module.h"
#include "ppf_fluid.h"
#include "species_collection.h"

FluidSpecies::FluidSpecies(const background& pba,
                           double omega0_fld,
                           equation_of_state fluid_eos,
                           double w0_fld,
                           double wa_fld,
                           double cs2_fld,
                           double Delta_pede)
    : DeltaThetaSpecies("Fluid", EnergyType::DarkEnergy, "fld"), pba_(pba), Omega0_fld_(omega0_fld),
      fluid_eos_(fluid_eos), w0_fld_(w0_fld), wa_fld_(wa_fld), cs2_fld_(cs2_fld),
      Delta_pede_(Delta_pede) {}

void FluidSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_, true, index_bg, 1);
  class_define_index(index_bg_w_fld_, true, index_bg, 1);
  class_define_index(index_bg_dw_over_da_fld_, true, index_bg, 1);
}

void FluidSpecies::ComputeBackground(double a, const double* /*pvecback_B*/, double* pvecback) {
  // Compute w(a) ourselves rather than having the module pre-fill the slots.
  double w_fld;
  double dw_over_da_fld;
  double integral_fld;
  ComputeWFld(a, &w_fld, &dw_over_da_fld, &integral_fld);
  pvecback[index_bg_w_fld_]          = w_fld;
  pvecback[index_bg_dw_over_da_fld_] = dw_over_da_fld;
  /* rho_fld(a) = rho_fld,0 exp(int_a^1 3(1+w) da/a), in closed form for every equation of
     state ComputeWFld implements. Integrating it as an ODE instead lost closure at a = 1
     whenever w0 + wa << -1, because the density then climbs ~100 decades from a_ini: at
     tol_background_integration = 1e-7, |H(z=0)/H0 - 1| reached 2.6e-4 near the DESI
     best fit and 6e-2 at wa = -3.6. */
  pvecback[index_bg_rho_] = GetOmega0() * pow(pba_.H0, 2) * exp(integral_fld);
}

double FluidSpecies::P(const double* pvecback) const {
  return pvecback[index_bg_w_fld_] * pvecback[index_bg_rho_];
}

double FluidSpecies::PPrime(double a,
                            double H,
                            const double* /*pvecback_B*/,
                            const double* pvecback) const {
  const double w_fld          = pvecback[index_bg_w_fld_];
  const double dw_over_da_fld = pvecback[index_bg_dw_over_da_fld_];
  return a * H * (a * dw_over_da_fld - 3. * (1. + w_fld) * w_fld) * pvecback[index_bg_rho_];
}

void FluidSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_fld", pvecback[index_bg_rho_]);
  row.Set("(.)w_fld", pvecback[index_bg_w_fld_]);
}

void FluidSpecies::PerturbDerivs(const BaseSpecies::PerturbLayout& base,
                                 double /*tau*/,
                                 const double* y,
                                 double* dy,
                                 const perturb_parameters_and_workspace& ppaw) const {
  const auto& layout              = static_cast<const PerturbLayout&>(base);
  const perturb_workspace* ppw    = ppaw.ppw;
  const PerturbScalarContext& ctx = ppw->scalar_ctx;

  const double a                 = ctx.a;
  const double a_prime_over_a    = ctx.a_prime_over_a;
  const double k2                = ctx.k2;
  const double metric_continuity = ctx.metric_continuity;
  const double metric_euler      = ctx.metric_euler;

  const double w_fld          = ppw->pvecback[index_bg_w_fld_];
  const double dw_over_da_fld = ppw->pvecback[index_bg_dw_over_da_fld_];
  const double one_plus_w     = OnePlusW(a, w_fld);
  const double ca2            = Ca2(a, a_prime_over_a, w_fld, dw_over_da_fld);
  const double cs2            = Cs2(k2, a);

  dy[layout.idx_delta] = -one_plus_w * (y[layout.idx_theta] + metric_continuity) -
                         3. * (cs2 - w_fld) * a_prime_over_a * y[layout.idx_delta] -
                         9. * one_plus_w * (cs2 - ca2) * a_prime_over_a * a_prime_over_a *
                             y[layout.idx_theta] / k2;

  dy[layout.idx_theta] = -(1. - 3. * cs2) * a_prime_over_a * y[layout.idx_theta] +
                         cs2 * k2 / one_plus_w * y[layout.idx_delta] + metric_euler;
}

void FluidSpecies::ApplyInitialConditions(const BaseSpecies::PerturbLayout& base,
                                          double* y,
                                          const PerturbIcContext& ctx) {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  if (ctx.index_ic != ctx.p_mod->index_ic_ad_) {
    return;
  }
  if (layout.idx_delta < 0 || layout.idx_theta < 0) {
    return;
  }

  double w_fld;
  double dw_over_da;
  double integral;
  ComputeWFld(ctx.a, &w_fld, &dw_over_da, &integral);
  const double cs2 = Cs2(ctx.k * ctx.k, ctx.a);

  y[layout.idx_delta] = -ctx.ktau_two / 4. * (1. + w_fld) * (4. - 3. * cs2) /
                        (4. - 6. * w_fld + 3. * cs2) * ctx.ppr->curvature_ini * ctx.s2_squared;

  y[layout.idx_theta] = -ctx.k * ctx.ktau_three / 4. * cs2 / (4. - 6. * w_fld + 3. * cs2) *
                        ctx.ppr->curvature_ini * ctx.s2_squared;
}

void FluidSpecies::AddPerturbationOutput(OutputTable& row,
                                         const BaseSpecies::PerturbLayout& base,
                                         double /*tau*/,
                                         const double* y,
                                         const PerturbationsModule& mod,
                                         const perturb_workspace* ppw) const {
  const auto se = StressEnergy(base, ppw->pv.get(), y, ppw->pvecback.data(), ppw);
  row.Set("delta_rho_fld", se.delta_rho);
  row.Set("rho_plus_p_theta_fld", se.rho_plus_p_theta);
  row.Set("delta_p_fld", se.delta_p);
}

BaseSpecies::StressEnergyContribution FluidSpecies::StressEnergy(
    const BaseSpecies::PerturbLayout& base,
    const perturb_vector* /*pv*/,
    const double* y,
    const double* pvecback,
    const perturb_workspace* ppw) const {
  const auto& layout = static_cast<const PerturbLayout&>(base);
  StressEnergyContribution se;

  const double rho = pvecback[index_bg_rho_];
  const double w   = pvecback[index_bg_w_fld_];
  se.rho           = rho;
  se.p             = w * rho;
  if (layout.idx_delta < 0 || layout.idx_theta < 0) {
    return se;  // the PPF fluid, whose perturbations ComputePpf adds
  }

  const double k2             = ppw->scalar_ctx.k2;
  const double a              = ppw->scalar_ctx.a;
  const double a_prime_over_a = pvecback[bgm_->index_bg_H_] * a;
  const double cs2            = Cs2(k2, a);
  const double ca2            = Ca2(a, a_prime_over_a, w, pvecback[index_bg_dw_over_da_fld_]);
  const double theta          = y[layout.idx_theta];

  se.delta_rho        = rho * y[layout.idx_delta];
  se.rho_plus_p_theta = (se.rho + se.p) * theta;
  se.delta_p          = cs2 * se.delta_rho +
                        (cs2 - ca2) * (3. * a_prime_over_a * OnePlusW(a, w) * rho * theta / k2);
  return se;
}

void FluidSpecies::ComputeWFld(double a,
                               double* w_fld,
                               double* dw_over_da_fld,
                               double* integral_fld) const {
  switch (fluid_eos_) {
    case CLP:
      *w_fld          = w0_fld_ + wa_fld_ * (1. - a);
      *dw_over_da_fld = -wa_fld_;
      *integral_fld   = 3. * ((1. + w0_fld_ + wa_fld_) * log(1. / a) + wa_fld_ * (a - 1.));
      break;
    case PEDE: {
      /* (G)PEDE (H0 Olympics 2107.10291 sec. 2.5.2-3) has rho(a) = rho_0 [1 - tanh(x)] with
         x = Delta log10(1+z). It is written through t = e^{-2x} = a^{2 Delta/ln10}, so that
         1 + tanh(x) = 2/(1+t) and 1 - tanh(x) = 2t/(1+t): at a_ini x reaches 14 Delta, where
         1 - tanh(x) cancels to zero, and at a = 0 x is infinite but t is plain 0. The checks
         that ask for a = 0 read w alone; as in AxionEDEFluid, dw/da and the integral are set
         to 0 there instead of forming 0/0 and log(0). */
      const double t  = pow(a, 2. * Delta_pede_ / log(10.));
      *w_fld          = -1. - 2. * Delta_pede_ / (3. * log(10.) * (1. + t));
      *dw_over_da_fld = (a > 0.) ? 4. * Delta_pede_ * Delta_pede_ * t /
                                       (3. * a * pow(log(10.) * (1. + t), 2))
                                 : 0.;
      *integral_fld   = (a > 0.) ? log(2. * t / (1. + t)) : 0.;
      break;
    }
    case PhenoAxion:
      class_stop(
          "internal error: base FluidSpecies::ComputeWFld reached with PhenoAxion eos "
          "(AxionEDEFluid must override)");
  }
}

double FluidSpecies::BackgroundDensityOverH0Sq(double a, double /*H0*/) const {
  double w;
  double dw_over_da;
  double integral;
  ComputeWFld(a, &w, &dw_over_da, &integral);
  return GetOmega0() * exp(integral);
}

bool FluidSpecies::ReachesPhantomDivide() const {
  double w_ini;
  double w_0;
  double dw_over_da;
  double integral;
  ComputeWFld(0., &w_ini, &dw_over_da, &integral);
  ComputeWFld(1., &w_0, &dw_over_da, &integral);
  return (w_ini + 1.) * (w_0 + 1.) <= 0.;
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> FluidSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  // ── fluid_equation_of_state (string-keyed enum) ────────────────────────────
  equation_of_state fluid_eos = CLP;
  if (auto eos_opt = ctx.pfc->get<std::string>("fluid_equation_of_state")) {
    const std::string& eos_str = *eos_opt;
    if (eos_str.find("pheno_axion") != std::string::npos ||
        eos_str.find("PhenoAxion") != std::string::npos) {
      return CreatePhenoAxion(ctx);
    }
    if (eos_str.find("CLP") != std::string::npos || eos_str.find("clp") != std::string::npos) {
      fluid_eos = CLP;
    }
    else if (eos_str.find("PEDE") != std::string::npos ||
             eos_str.find("pede") != std::string::npos) {
      fluid_eos = PEDE;
    }
    else {
      class_stop_severe("incomprehensible input '%s' for the field 'fluid_equation_of_state'",
                        eos_str.c_str());
    }
  }

  // Resolve Omega0_fld: either the closure-budget override or pfc.
  double omega0_fld = 0.;
  if (ctx.omega0_closure_override.has_value()) {
    omega0_fld = *ctx.omega0_closure_override;
  }
  else {
    omega0_fld = ctx.pfc->get_or("Omega_fld", omega0_fld);
  }
  if (omega0_fld == 0.) {
    return result;
  }

  // ── numeric params ────────────────────────────────────────────────────────
  double w0_fld     = -1.;
  double wa_fld     = 0.;
  double cs2_fld    = 1.;
  double Delta_pede = 1.;  // the original PEDE; 0 is LambdaCDM
  cs2_fld           = ctx.pfc->get_or("cs2_fld", cs2_fld);
  if (fluid_eos == CLP) {
    w0_fld = ctx.pfc->get_or("w0_fld", w0_fld);
    wa_fld = ctx.pfc->get_or("wa_fld", wa_fld);
  }
  else {  // PEDE
    Delta_pede = ctx.pfc->get_or("Delta_pede", Delta_pede);
    class_test(Delta_pede < 0., "Delta_pede = %g must be >= 0", Delta_pede);
  }

  // ── PPF flag + sound-speed param ──────────────────────────────────────────
  bool use_ppf              = true;
  double c_gamma_over_c_fld = 0.4;
  use_ppf                   = ctx.pfc->get_yes("use_ppf", use_ppf);
  if (use_ppf) {
    c_gamma_over_c_fld = ctx.pfc->get_or("c_gamma_over_c_fld", c_gamma_over_c_fld);
  }

  std::unique_ptr<BaseSpecies> sp;
  if (use_ppf) {
    sp = std::make_unique<PpfFluid>(*ctx.pba,
                                    omega0_fld,
                                    fluid_eos,
                                    w0_fld,
                                    wa_fld,
                                    cs2_fld,
                                    Delta_pede,
                                    c_gamma_over_c_fld);
  }
  else {
    sp = std::make_unique<FluidSpecies>(*ctx.pba,
                                        omega0_fld,
                                        fluid_eos,
                                        w0_fld,
                                        wa_fld,
                                        cs2_fld,
                                        Delta_pede);
  }
  result.push_back({"Fluid", std::move(sp)});
  return result;
}

std::vector<Named> FluidSpecies::CreatePhenoAxion(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  class_test_severe(ctx.omega0_closure_override.has_value(),
                    "the pheno_axion fluid cannot be the budget-closure species (its density is "
                    "set by a_c and the EDE fraction); let Lambda close the budget");

  // ── n XOR w_fld_f ──────────────────────────────────────────────────────────
  const auto n_opt  = ctx.pfc->get<double>("n_pheno_axion");
  const auto wf_opt = ctx.pfc->get<double>("w_fld_f");
  class_test_severe(n_opt && wf_opt, "give only one of 'n_pheno_axion' and 'w_fld_f'");
  class_test_severe(!n_opt && !wf_opt, "pheno_axion needs 'n_pheno_axion' (or 'w_fld_f')");
  double n;
  double w_f;
  if (n_opt) {
    n = *n_opt;
    class_test(n < 1., "n_pheno_axion must be >= 1");
    w_f = AxionEDEFluid::WFinal(n);
  }
  else {
    w_f = *wf_opt;
    // w_f < 0 would give a derived n = (1+w_f)/(1-w_f) < 1, violating the model
    // requirement n >= 1 (and making the k->0 sound speed w_f negative).
    class_test(w_f < 0. || w_f >= 1.,
               "w_fld_f must lie in [0, 1) so that the derived n = (1+w_f)/(1-w_f) is >= 1");
    n = (1. + w_f) / (1. - w_f);
  }
  const double w_i = ctx.pfc->get_or("w_fld_i", -1.);
  const double nu  = ctx.pfc->get_or("nu_fld", 1.);
  class_test(nu <= 0., "nu_fld must be > 0");
  // w_i < -1 would make w(a) cross -1 on its way to w_f, which the true-fluid
  // equations cannot handle (AxionEDEFluid::ReachesPhantomDivide answers false
  // on the premise w(a) > -1 for all a > 0; w_i = -1 exactly is the designed
  // asymptote and stays safe because w(a) > w_i at every a > 0).
  class_test(w_i < -1., "w_fld_i must be >= -1 (w may not cross the phantom divide)");
  class_test(w_f <= w_i, "pheno_axion needs w_fld_f > w_fld_i");

  // ── a_c XOR log10_axion_ac ─────────────────────────────────────────────────
  const auto ac_opt     = ctx.pfc->get<double>("a_c");
  const auto log_ac_opt = ctx.pfc->get<double>("log10_axion_ac");
  class_test_severe(ac_opt && log_ac_opt, "give only one of 'a_c' and 'log10_axion_ac'");
  class_test_severe(!ac_opt && !log_ac_opt, "pheno_axion needs 'a_c' or 'log10_axion_ac'");
  const double a_c = ac_opt ? *ac_opt : std::pow(10., *log_ac_opt);
  class_test(a_c <= 0. || a_c >= 1., "a_c must lie in (0, 1)");

  // ── Theta_initial_fld (required; enters only the omega_axion calibration) ──
  const auto theta_opt = ctx.pfc->get<double>("Theta_initial_fld");
  class_test_severe(!theta_opt, "pheno_axion requires 'Theta_initial_fld'");
  class_test(*theta_opt <= 0. || *theta_opt >= _PI_,
             "pheno_axion requires Theta_initial_fld in (0, pi)");

  // ── density: exactly one of Omega_fld / Omega_fld_ac / fraction_fld_ac ────
  const auto om0_opt  = ctx.pfc->get<double>("Omega_fld");
  const auto omac_opt = ctx.pfc->get<double>("Omega_fld_ac");
  const auto frac_opt = ctx.pfc->get<double>("fraction_fld_ac");
  const int n_density = static_cast<int>(om0_opt.has_value()) +
                        static_cast<int>(omac_opt.has_value()) +
                        static_cast<int>(frac_opt.has_value());
  class_test_severe(n_density != 1,
                    "pheno_axion needs exactly one of 'Omega_fld', 'Omega_fld_ac', "
                    "'fraction_fld_ac'");

  double omega0_fld = 0.;
  if (om0_opt) {
    omega0_fld = *om0_opt;
  }
  else if (omac_opt) {
    omega0_fld = AxionEDEFluid::OmegaZeroFromOmegaAc(*omac_opt, a_c, nu, w_i, w_f);
  }
  else {
    // fraction f = rho_fld(a_c)/rho_tot(a_c): Omega_fld_ac = Omega_tot_others(a_c) f/(1-f),
    // with the other species scaled to a_c by EnergyType (AxiCLASS input.c:4157-4174;
    // Lambda is excluded there too — negligible at EDE-era a_c).
    const double f_ac = *frac_opt;
    class_test(f_ac <= 0. || f_ac >= 1., "fraction_fld_ac must lie in (0, 1)");
    // Programmer-error invariant: the caller wiring, not user input, controls whether
    // all_species is populated. This can only fire if ConstructSpecies fails to pass it.
    if (ctx.all_species == nullptr) {
      throw std::logic_error(
          "fraction_fld_ac needs the species collection (internal: all_species missing)");
    }
    double omega_tot_ac = 0.;
    for (const auto& sp : *ctx.all_species) {
      switch (sp->energy_type()) {
        case BaseSpecies::EnergyType::Radiation:
          omega_tot_ac += sp->GetOmega0() * std::pow(a_c, -4.);
          break;
        case BaseSpecies::EnergyType::Matter:
          omega_tot_ac += sp->GetOmega0() * std::pow(a_c, -3.);
          break;
        default:
          break;
      }
    }
    const double omega_ac = omega_tot_ac * f_ac / (1. - f_ac);
    omega0_fld            = AxionEDEFluid::OmegaZeroFromOmegaAc(omega_ac, a_c, nu, w_i, w_f);
  }
  class_test(omega0_fld <= 0.,
             "pheno_axion needs a positive fluid density: Omega_fld / Omega_fld_ac must be > 0");

  // ── PPF is meaningless here; cs2 is derived, not an input ──────────────────
  class_test_severe(ctx.pfc->get_yes("use_ppf"),
                    "use_ppf = yes is incompatible with pheno_axion (w > -1 always; the GDM "
                    "sound speed requires the true fluid equations)");
  class_test_severe(ctx.pfc->get<double>("cs2_fld").has_value(),
                    "cs2_fld is not an input for pheno_axion (the sound speed is the GDM "
                    "formula derived from n, a_c and Theta_initial_fld)");

  result.push_back(
      {"Fluid",
       std::make_unique<AxionEDEFluid>(*ctx.pba, omega0_fld, a_c, n, nu, w_i, w_f, *theta_opt)});
  return result;
}
