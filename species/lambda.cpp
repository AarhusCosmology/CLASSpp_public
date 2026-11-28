#include "lambda.h"

#include "background.h" /* for class_define_index, true */
#include "errors.h"
#include "sign_switching_lambda.h"

LambdaSpecies::LambdaSpecies(const background& pba, double omega0_lambda)
    : BaseSpecies("Lambda", EnergyType::DarkEnergy), Omega0_lambda_(omega0_lambda), H0_(pba.H0) {}

void LambdaSpecies::RegisterBackgroundIndices(int& index_bg) {
  class_define_index(index_bg_rho_lambda_, true, index_bg, 1);
  index_bg_rho_ = index_bg_rho_lambda_;
}

void LambdaSpecies::ComputeBackground(double /*a*/,
                                      const double* /*pvecback_B*/,
                                      double* pvecback) {
  pvecback[index_bg_rho_lambda_] = Omega0_lambda_ * H0_ * H0_;
}

double LambdaSpecies::Rho(const double* pvecback) const {
  return pvecback[index_bg_rho_lambda_];
}

double LambdaSpecies::P(const double* pvecback) const {
  return -pvecback[index_bg_rho_lambda_];
}

void LambdaSpecies::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  row.Set("(.)rho_lambda", pvecback[index_bg_rho_lambda_]);
}

// ── Factory ───────────────────────────────────────────────────────────────────

std::vector<Named> LambdaSpecies::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  // As the closure species (Omega_Lambda not given), Lambda is built in ConstructSpecies's
  // Pass 2 from omega0_closure_override. Given in the input, it is a fixed component built in
  // Pass 1 like any other, and another species closes the budget: the fluid, or the scalar
  // field with Omega_scf < 0. Until 2026-10-27 Lambda existed only as the closure species, so
  // Omega_Lambda = 0.3 with a fluid gave a fluid of 0.69 and no Lambda, without a word.
  const double omega0_lambda = ctx.omega0_closure_override.has_value()
                                   ? *ctx.omega0_closure_override
                                   : ctx.pfc->get_or("Omega_Lambda", 0.);
  const auto z_switch        = ctx.pfc->get<double>("z_switch_lambda");
  if (omega0_lambda == 0.) {
    /* Pass 1 of a run that Lambda closes reaches here too; only a run without Lambda is an error */
    class_test_severe(z_switch.has_value() && ctx.pba->closure_species != ClosureSpecies::Lambda,
                      "'z_switch_lambda' is given but there is no cosmological constant");
    return result;
  }

  if (z_switch) {
    const double eta = ctx.pfc->get_or("eta_switch_lambda",
                                       SignSwitchingLambdaSpecies::kDefaultEta);
    class_test_severe(*z_switch <= 0.,
                      "z_switch_lambda = %g must be positive (Lambda > 0 today)",
                      *z_switch);
    class_test_severe(eta <= 0., "eta_switch_lambda = %g must be positive", eta);
    /* rho + p != 0 around the switch: an unperturbed component there is a statement in one gauge only */
    const auto gauge = ctx.pfc->get<std::string>("gauge");
    class_test_severe(gauge && gauge->find("ew") != std::string::npos,
                      "the sign-switching Lambda (z_switch_lambda) is unperturbed in synchronous "
                      "gauge, as in the papers that define it: it is implemented for the "
                      "synchronous gauge only");
    result.push_back(
        {"Lambda",
         std::make_unique<SignSwitchingLambdaSpecies>(*ctx.pba, omega0_lambda, *z_switch, eta)});
    return result;
  }

  result.push_back({"Lambda", std::make_unique<LambdaSpecies>(*ctx.pba, omega0_lambda)});
  return result;
}
