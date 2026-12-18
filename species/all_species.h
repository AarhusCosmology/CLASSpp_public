#pragma once
/**
 * Aggregator: include every species class and declare the constexpr factory
 * list iterated by InputModule::ConstructSpecies.
 *
 * Adding a new species: write the class, include its header here, add one
 * row to kAllSpeciesFactories below.
 *
 * Factory contract for dot-syntax input: a factory that builds a species from
 * an instance N reads "N.type" (FileContent::get marks it read), and reads it
 * for exactly the instances it builds. RejectUnbuiltSpeciesInstances
 * (species_input.h) runs after every factory and rejects any "N.type" left
 * unread, so a factory that builds N without reading it fails every such input.
 */
#include <array>
#include <string_view>

#include "axion_ncdm_species.h"
#include "baryons.h"
#include "base_species.h"
#include "bbn_neutrino_sector.h"
#include "cdm.h"
#include "dark_radiation_species.h"
#include "dcdm.h"
#include "dcdm_dr_species.h"
#include "dcdm_wdm_dr_species.h"
#include "dcdm_wdm_species.h"
#include "dncdm_dr_species.h"
#include "dncdm_inv_species.h"
#include "dr_psd_species.h"
#include "fluid.h"
#include "greybody_ncdm_species.h"
#include "idm_dr.h"
#include "idm_dr_idr_species.h"
#include "idm_drmd.h"
#include "idm_drmd_idr_drmd_species.h"
#include "idm_ide_species.h"
#include "idr.h"
#include "idr_drmd.h"
#include "lambda.h"
#include "majoron_species.h"
#include "ncdm_interacting_species.h"
#include "ncdm_species.h"
#include "nede_species.h"
#include "photons.h"
#include "scalar_field.h"
#include "scalar_tensor_species.h"
#include "species_build_context.h"
#include "thawing_gravity_species.h"
#include "type3_species.h"
#include "ultra_relativistic.h"
#include "ultralight_axion.h"
#include "wzdr_species.h"

struct SpeciesFactoryEntry {
  std::string_view name;
  std::vector<Named> (*create_all)(const SpeciesBuildContext&);
};

// NOTE: each entry name is the species' kTypeName (the .ini `type =` value).
// This is deliberately distinct from a species' collection registration key
// (CamelCase, e.g. all_species_.at("Lambda")), which lives in each CreateAll.
inline constexpr std::array kAllSpeciesFactories = {
    SpeciesFactoryEntry{PhotonsSpecies::kTypeName, &PhotonsSpecies::CreateAll},
    SpeciesFactoryEntry{BaryonsSpecies::kTypeName, &BaryonsSpecies::CreateAll},
    SpeciesFactoryEntry{CDMSpecies::kTypeName, &CDMSpecies::CreateAll},
    SpeciesFactoryEntry{UltraRelativisticSpecies::kTypeName, &UltraRelativisticSpecies::CreateAll},
    SpeciesFactoryEntry{MajoronSpecies::kTypeName, &MajoronSpecies::CreateAll},
    SpeciesFactoryEntry{WZDRSpecies::kTypeName, &WZDRSpecies::CreateAll},
    SpeciesFactoryEntry{DCDM_DR_Species::kTypeName, &DCDM_DR_Species::CreateAll},
    SpeciesFactoryEntry{NCDMSpecies::kTypeName, &NCDMSpecies::CreateAll},
    SpeciesFactoryEntry{GreyBodyNCDMSpecies::kTypeName, &GreyBodyNCDMSpecies::CreateAll},
    SpeciesFactoryEntry{AxionNCDMSpecies::kTypeName, &AxionNCDMSpecies::CreateAll},
    SpeciesFactoryEntry{DNCDMSpecies::kTypeName, &DNCDM_DR_Species::CreateAll},
    SpeciesFactoryEntry{DCDM_WDM_Species::kTypeName, &DCDM_WDM_Species::CreateAll},
    SpeciesFactoryEntry{DCDM_WDM_DR_Species::kTypeName, &DCDM_WDM_DR_Species::CreateAll},
    SpeciesFactoryEntry{DrPsdSpecies::kTypeName, &DrPsdSpecies::CreateAll},
    SpeciesFactoryEntry{NCDMInteractingSpecies::kTypeName, &NCDMInteractingSpecies::CreateAll},
    SpeciesFactoryEntry{IDM_DR_IDR_Species::kTypeName, &IDM_DR_IDR_Species::CreateAll},
    SpeciesFactoryEntry{IDM_DRMD_IDR_DRMD_Species::kTypeName,
                        &IDM_DRMD_IDR_DRMD_Species::CreateAll},
    SpeciesFactoryEntry{LambdaSpecies::kTypeName, &LambdaSpecies::CreateAll},
    SpeciesFactoryEntry{FluidSpecies::kTypeName, &FluidSpecies::CreateAll},
    SpeciesFactoryEntry{IDM_IDE_Species::kTypeName, &IDM_IDE_Species::CreateAll},
    SpeciesFactoryEntry{ScalarFieldSpecies::kTypeName, &ScalarFieldSpecies::CreateAll},
    SpeciesFactoryEntry{Type3Species::kTypeName, &Type3Species::CreateAll},
    // Before NEDE, which then asks it for a density it cannot give and refuses to run.
    SpeciesFactoryEntry{ScalarTensorSpecies::kTypeName, &ScalarTensorSpecies::CreateAll},
    SpeciesFactoryEntry{ThawingGravitySpecies::kTypeName, &ThawingGravitySpecies::CreateAll},
    // After every species with a closed-form density, whose radiation joins the neutrino
    // density matrices' expansion; before the two below, which see the neutrinos' density.
    SpeciesFactoryEntry{BbnNeutrinoSector::kTypeName, &BbnNeutrinoSector::CreateAll},
    // After every species with a closed-form density, from which it solves its background.
    SpeciesFactoryEntry{UltraLightAxionSpecies::kTypeName, &UltraLightAxionSpecies::CreateAll},
    // Last: it locates its transition from the densities of the species built before it.
    SpeciesFactoryEntry{NEDESpecies::kTypeName, &NEDESpecies::CreateAll},
};

/** Maps the closure-species enum to the matching factory entry name. */
constexpr std::string_view ClosureSpeciesName(ClosureSpecies cs) {
  switch (cs) {
    case ClosureSpecies::Lambda:
      return LambdaSpecies::kTypeName;
    case ClosureSpecies::Fluid:
      return FluidSpecies::kTypeName;
    case ClosureSpecies::ScalarField:
      return ScalarFieldSpecies::kTypeName;
    case ClosureSpecies::InteractingDarkEnergy:
      return IDM_IDE_Species::kTypeName;
    case ClosureSpecies::ThawingGravity:
      return ThawingGravitySpecies::kTypeName;
    case ClosureSpecies::None:
      return "";
  }
  return "";
}
