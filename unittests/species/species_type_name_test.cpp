// Pins each species' canonical type string and the kAllSpeciesFactories
// registry to the agreed set, so a rename or a missing override is caught.
#include <cassert>
#include <set>
#include <string>

#include "species/all_species.h"

int main() {
  // Per-species constants (the inherited-shadowing cases matter: GreyBody and
  // NCDMInt derive from NCDMSpecies and must declare their own kTypeName).
  assert(PhotonsSpecies::kTypeName == "photons");
  assert(BaryonsSpecies::kTypeName == "baryons");
  assert(CDMSpecies::kTypeName == "cdm");
  assert(UltraRelativisticSpecies::kTypeName == "ur");
  assert(MajoronSpecies::kTypeName == "majoron");
  assert(WZDRSpecies::kTypeName == "wzdr");
  assert(DCDM_DR_Species::kTypeName == "dcdm_dr");
  assert(NCDMSpecies::kTypeName == "ncdm_standard");
  assert(GreyBodyNCDMSpecies::kTypeName == "ncdm_greybody");
  assert(AxionNCDMSpecies::kTypeName == "ncdm_axion");
  assert(DNCDMSpecies::kTypeName == "ncdm_decay_dr");
  assert(DCDM_WDM_Species::kTypeName == "dcdm_wdm");
  assert(DCDM_WDM_DR_Species::kTypeName == "dcdm_wdm_dr");
  assert(WdmDecayProductSpecies::kTypeName == "dcdm_wdm");  // daughter shares the sector type
  assert(DrPsdSpecies::kTypeName == "dr_psd");
  assert(NCDMInteractingSpecies::kTypeName == "ncdm_self_interacting");
  assert(IDM_DR_IDR_Species::kTypeName == "idm_dr_idr");
  assert(IDM_DRMD_IDR_DRMD_Species::kTypeName == "idm_drmd_idr_drmd");
  assert(LambdaSpecies::kTypeName == "lambda");
  assert(FluidSpecies::kTypeName == "fluid");
  assert(IDM_IDE_Species::kTypeName == "idm_ide");
  assert(ScalarFieldSpecies::kTypeName == "scalar_field");
  assert(Type3Species::kTypeName == "cdm_scf_momentum");
  assert(ScalarTensorSpecies::kTypeName == "scalar_tensor");
  assert(ThawingGravitySpecies::kTypeName == "thawing_gravity");
  assert(BbnNeutrinoSector::kTypeName == "bbn_neutrinos");
  assert(UltraLightAxionSpecies::kTypeName == "ula");
  assert(NEDESpecies::kTypeName == "nede");

  // The factory registry carries exactly these type strings.
  std::set<std::string> names;
  for (const auto& e : kAllSpeciesFactories) {
    names.insert(std::string(e.name));
  }
  const std::set<std::string> expected = {
      "photons",
      "baryons",
      "cdm",
      "ur",
      "majoron",
      "wzdr",
      "dcdm_dr",
      "ncdm_standard",
      "ncdm_greybody",
      "ncdm_axion",
      "ncdm_decay_dr",
      "dcdm_wdm",
      "dcdm_wdm_dr",
      "dr_psd",
      "ncdm_self_interacting",
      "idm_dr_idr",
      "idm_drmd_idr_drmd",
      "lambda",
      "fluid",
      "idm_ide",
      "scalar_field",
      "cdm_scf_momentum",
      "scalar_tensor",
      "thawing_gravity",
      "bbn_neutrinos",
      "ula",
      "nede",
  };
  assert(names == expected);

  // ClosureSpeciesName routes through the same strings.
  assert(ClosureSpeciesName(ClosureSpecies::Lambda) == "lambda");
  assert(ClosureSpeciesName(ClosureSpecies::Fluid) == "fluid");
  assert(ClosureSpeciesName(ClosureSpecies::ScalarField) == "scalar_field");
  assert(ClosureSpeciesName(ClosureSpecies::InteractingDarkEnergy) == "idm_ide");
  assert(ClosureSpeciesName(ClosureSpecies::ThawingGravity) == "thawing_gravity");
  return 0;
}
