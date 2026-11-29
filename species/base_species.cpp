#include "base_species.h"

#include "ncdm_base_species.h"
#include "perturbations.h"

BudgetBucket BudgetBucketOf(const BaseSpecies& s) {
  // NCDM-family species carry EnergyType::Other (they tally into both rho_r and
  // rho_m), so route them by family, not energy_type. Same dynamic_cast idiom as
  // GetNcdmSpecies.
  if (dynamic_cast<const NCDMBaseSpecies*>(&s)) {
    return BudgetBucket::Ncdm;
  }
  switch (s.energy_type()) {
    case BaseSpecies::EnergyType::Radiation:
      return BudgetBucket::Radiation;
    case BaseSpecies::EnergyType::Matter:
      return BudgetBucket::NonRelativistic;
    case BaseSpecies::EnergyType::DarkEnergy:
    case BaseSpecies::EnergyType::Other:
      return BudgetBucket::Other;
  }
  return BudgetBucket::Other;  // unreachable; silences -Wreturn-type
}

void BaseSpecies::AddToEnergySplit(const double* pvecback, EnergySplit& split) const {
  const double rho = Rho(pvecback);
  const double p   = P(pvecback);
  switch (energy_type()) {
    case EnergyType::Radiation:
      split.rho_r += rho;
      break;
    case EnergyType::Matter:
      split.rho_m += rho;
      break;
    case EnergyType::Other:
      if (p < 0.) {
        split.rho_de += rho;
        split.p_de   += p;
      }
      else {
        split.rho_r += 3. * p;
        split.rho_m += rho - 3. * p;
      }
      break;
    case EnergyType::DarkEnergy:
      split.rho_de += rho;
      split.p_de   += p;
      break;
  }
}

int BaseSpecies::ApproximationRegime(const perturb_workspace* ppw, int which) const {
  return ppw->approx[ppw->species_approx_index[approx_owner_->collection_index_] +
                     approx_first_slot_ + which];
}

int BaseSpecies::ApproximationRegimeBefore(const PerturbSwitchContext& ctx, int which) const {
  return ctx.old_approx[ctx.ppw->species_approx_index[approx_owner_->collection_index_] +
                        approx_first_slot_ + which];
}

double BaseSpecies::BackgroundDensityOverH0Sq(double a, double /*H0*/) const {
  switch (energy_type()) {
    case EnergyType::Radiation:
      return GetOmega0() / (a * a * a * a);
    case EnergyType::Matter:
      return GetOmega0() / (a * a * a);
    case EnergyType::DarkEnergy:
      return GetOmega0();
    case EnergyType::Other:
      break;
  }
  class_stop_severe(
      "species '%s' cannot give its density before the background is solved, which NEDE "
      "and ultra-light axions need for their own solve",
      name().c_str());
}
