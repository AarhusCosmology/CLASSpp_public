#include "type3_species.h"

#include <string>

#include "background_module.h"
#include "errors.h"
#include "perturbations.h"
#include "perturbations_module.h"

Type3Species::Type3Species(const background& pba,
                           double omega0_cdm,
                           std::unique_ptr<ScalarFieldSpecies> scf)
    : CompositeSpecies("CDM_SCF_Momentum", EnergyType::Other) {
  auto cdm = std::make_unique<CDMSpecies>(pba, omega0_cdm, /*coupled=*/true);
  cdm_     = cdm.get();
  scf_     = scf.get();
  children_.push_back(std::move(cdm));
  children_.push_back(std::move(scf));
}

void Type3Species::AddBackgroundOutput(OutputTable& row, const double* pvecback) const {
  cdm_->AddBackgroundOutput(row, pvecback);
  scf_->AddBackgroundOutput(row, pvecback);
}

// ── Coupling free functions (arXiv:1604.04222) ───────────────────────────────
double Type3CouplingDeltaPhiPrime(double beta, double phi_prime_bg, double theta_cdm) {
  return 2. * (beta / (1. - 2. * beta)) * phi_prime_bg * theta_cdm;
}

double Type3CouplingDeltaThetaCdm(double beta,
                                  double k2,
                                  double a_prime_over_a,
                                  double rho_cdm,
                                  double a2,
                                  double dV,
                                  double phi,
                                  double phi_dot,
                                  double phi_prime_bg,
                                  double theta_cdm) {
  const double phi_prime2 = phi_prime_bg * phi_prime_bg;
  const double W          = a2 * dV / (1. - 2. * beta);
  const double D          = 3. * rho_cdm * a2 - 2. * beta * phi_prime2;
  return 2. * beta *
         (W * (k2 * phi - 2. * phi_prime_bg * theta_cdm) - k2 * phi_prime_bg * phi_dot -
          3. * a_prime_over_a * phi_prime2 * theta_cdm) /
         D;
}

void Type3Species::AddCouplingDerivs(double /*tau*/,
                                     const double* y,
                                     double* dy,
                                     const perturb_parameters_and_workspace& ppaw) const {
  const double beta = scf_->beta();
  if (beta == 0.) {
    return;
  }

  const perturb_workspace* ppw    = ppaw.ppw;
  const perturb_vector* pv        = ppw->pv.get();
  const PerturbScalarContext& ctx = ppw->scalar_ctx;
  const auto& my                  = static_cast<const CompositeSpecies::PerturbLayout&>(
      *pv->species_layouts[collection_index_]);
  const auto& cdm_lay = cdm_layout(my);
  const auto& scf_lay = scf_layout(my);

  const double* pvecback    = ppw->pvecback.data();
  const double phi_prime_bg = pvecback[scf_->index_bg_phi_prime_scf()];
  const double theta_cdm    = y[cdm_lay.idx_theta];

  dy[scf_lay.idx_phi_prime] += Type3CouplingDeltaPhiPrime(beta, phi_prime_bg, theta_cdm);
  dy[cdm_lay.idx_theta] +=
      Type3CouplingDeltaThetaCdm(beta,
                                 ctx.k2,
                                 ctx.a_prime_over_a,
                                 cdm_->Rho(pvecback),
                                 ctx.a2,
                                 pvecback[scf_->index_bg_dV_scf()],
                                 y[scf_lay.idx_phi],
                                 scf_->DeltaPhiDot(scf_lay, pv, y, pvecback, ppw),
                                 phi_prime_bg,
                                 theta_cdm);
}

void Type3Species::RegisterPerturbationIndices(BaseSpecies::PerturbLayout& base,
                                               perturb_vector* pv,
                                               const precision* ppr,
                                               int& index_pt,
                                               const perturb_workspace* ppw,
                                               int gauge) {
  CompositeSpecies::RegisterPerturbationIndices(base, pv, ppr, index_pt, ppw, gauge);
  auto& my = static_cast<CompositeSpecies::PerturbLayout&>(base);
  static_cast<ScalarFieldSpecies::PerturbLayout&>(*my.child_layouts[kScf]).idx_theta_coupled =
      cdm_layout(my).idx_theta;
}

std::vector<Named> Type3Species::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;

  // Coupling active iff scf_veta is present and nonzero.
  auto veta_opt = ctx.pfc->get<double>("scf_veta");
  if (!veta_opt.has_value() || *veta_opt == 0.) {
    return result;
  }
  const double beta = *veta_opt;

  class_test(beta >= 0.5,
             "scf_veta (beta) must be < 1/2: beta >= 1/2 has a ghost / strong-coupling "
             "pathology.");

  // CDM Omega from the resolved coupled-species budget (same source CDMSpecies uses).
  const double omega0_cdm = (ctx.omega_budget && ctx.omega_budget->cdm.has_value())
                                ? *ctx.omega_budget->cdm
                                : 0.;

  // Build the scalar-field child via the shared scalar-field input path, then
  // hand its single instance to the composite. ScalarFieldSpecies::CreateAllForComposite
  // returns at most one "ScalarField" entry (with shooting state set); it must be
  // present here.
  std::vector<Named> scf_built = ScalarFieldSpecies::CreateAllForComposite(ctx, beta);
  class_test_severe(scf_built.empty(),
                    "scf_veta is set but no scalar field was configured (set Omega_scf > 0 and "
                    "scf_parameters; the coupled field cannot close the budget).");
  auto scf_ptr = std::unique_ptr<ScalarFieldSpecies>(
      static_cast<ScalarFieldSpecies*>(scf_built.front().species.release()));

  result.push_back({"CDM_SCF_Momentum",
                    std::make_unique<Type3Species>(*ctx.pba, omega0_cdm, std::move(scf_ptr))});
  return result;
}
