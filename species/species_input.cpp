#include "species/species_input.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "errors.h"
#include "species/all_species.h"

SpeciesInput::SpeciesInput(FileContent* pfc, std::string instance_name)
    : pfc_(pfc), instance_name_(std::move(instance_name)) {
  if (!pfc_) {
    throw std::logic_error("SpeciesInput: null FileContent*");
  }
  class_test_severe(instance_name_.empty(), "SpeciesInput: empty instance name");
}

std::string SpeciesInput::qualify(const std::string& field) const {
  return instance_name_ + "." + field;
}

double SpeciesInput::get_decay_rate() const {
  const auto Gamma         = get<double>("Gamma");
  const auto log10Gamma    = get<double>("log10Gamma");
  const auto lifetime      = get<double>("lifetime");
  const auto log10lifetime = get<double>("log10lifetime");

  const int n_provided = static_cast<int>(Gamma.has_value()) +
                         static_cast<int>(log10Gamma.has_value()) +
                         static_cast<int>(lifetime.has_value()) +
                         static_cast<int>(log10lifetime.has_value());
  class_test_severe(n_provided != 1,
                    "species '%s': specify exactly one of Gamma, log10Gamma, lifetime, "
                    "log10lifetime",
                    instance_name_.c_str());

  double Gamma_kms_mpc;
  if (Gamma) {
    Gamma_kms_mpc = *Gamma;
  }
  else if (log10Gamma) {
    Gamma_kms_mpc = std::pow(10., *log10Gamma);
  }
  else {
    const double years = lifetime ? *lifetime : std::pow(10., *log10lifetime);
    Gamma_kms_mpc      = 1. / years / (365 * 24 * 60 * 60) * _Mpc_over_m_ * 1e-3;
  }
  return Gamma_kms_mpc * (1.e3 / _c_);
}

namespace {

struct DotFieldMap {
  std::string_view dot;
  std::string_view legacy;
};

struct SingleInstanceSpec {
  std::string_view type;
  std::vector<DotFieldMap> fields;
};

// Module-owned: which named species are single-instance, and how each clean
// dot-field maps to its legacy key. Keyed by the species' canonical kTypeName.
// ScalarField is absent: it is multi-instance (#346), and ScalarFieldSpecies::CreateAll
// reads its <N>.* fields itself.
const std::vector<SingleInstanceSpec>& SingleInstanceTable() {
  static const std::vector<SingleInstanceSpec> table = {
      {PhotonsSpecies::kTypeName,
       {{"Omega", "Omega_g"}, {"T_cmb", "T_cmb"}, {"hierarchy", "hierarchy"}}},
      {BaryonsSpecies::kTypeName, {{"Omega", "Omega_b"}}},
      {CDMSpecies::kTypeName, {{"Omega", "Omega_cdm"}}},
      {UltraRelativisticSpecies::kTypeName,
       {{"N", "N_ur"}, {"Omega", "Omega_ur"}, {"omega", "omega_ur"}}},
      {LambdaSpecies::kTypeName,
       {{"Omega", "Omega_Lambda"},
        {"z_switch", "z_switch_lambda"},
        {"eta_switch", "eta_switch_lambda"},
        {"c_gamma_over_c", "c_gamma_over_c_lambda"}}},
      {FluidSpecies::kTypeName,
       {{"Omega", "Omega_fld"},
        {"w0", "w0_fld"},
        {"wa", "wa_fld"},
        {"cs2", "cs2_fld"},
        {"c_gamma_over_c", "c_gamma_over_c_fld"},
        {"use_ppf", "use_ppf"},
        {"equation_of_state", "fluid_equation_of_state"}}},
  };
  return table;
}

}  // namespace

bool AsksForNewtonianGauge(const FileContent& fc) {
  const std::string gauge = fc.get<std::string>("gauge").value_or("");
  auto names              = [&gauge](std::initializer_list<const char*> spellings) {
    return std::any_of(spellings.begin(), spellings.end(), [&gauge](const char* spelling) {
      return gauge.find(spelling) != std::string::npos;
    });
  };
  return names({"newtonian", "Newtonian", "new"}) && !names({"synchronous", "Synchronous", "sync"});
}

bool NeedsExchangeRates(const FileContent& fc) {
  return AsksForNewtonianGauge(fc) ||
         !fc.get<std::string>("k_output_values").value_or("").empty() ||
         fc.get_yes("Nbody gauge transfer functions");
}

void RequireDensitiesInAdvance(const FileContent& fc, const char* species) {
  class_test_severe(fc.get<double>("Omega_idm_eff") || fc.get<double>("omega_idm_eff"),
                    "%s cannot be combined with interacting dark energy (Omega_idm_eff): its "
                    "background would be solved without the interacting dark matter",
                    species);
  class_test_severe(fc.get<double>("lambda_tg").has_value(),
                    "%s cannot be combined with thawing gravity (lambda_tg): its background "
                    "would be solved with General Relativity's Friedmann equation",
                    species);
}

void RequireSynchronousGauge(const FileContent& fc, const std::string& who) {
  class_test_severe(AsksForNewtonianGauge(fc),
                    "%s supports the synchronous gauge only",
                    who.c_str());
}

std::vector<std::string> CollectInstanceFieldValues(FileContent* pfc,
                                                    const std::vector<std::string>& instances,
                                                    const std::string& field) {
  std::vector<std::string> values(instances.size());
  for (size_t i = 0; i < instances.size(); ++i) {
    SpeciesInput input(pfc, instances[i]);
    if (auto v = input.get<std::string>(field)) {
      values[i] = *v;
    }
  }
  return values;
}

bool AnyInstanceFieldValue(const std::vector<std::string>& values) {
  return std::any_of(values.begin(), values.end(), [](const std::string& value) {
    return !value.empty();
  });
}

bool SynthesiseIdenticalScalarField(FileContent* pfc,
                                    const std::vector<std::string>& instances,
                                    const std::string& dot_field,
                                    const std::string& legacy_key,
                                    const std::string& species_description) {
  const std::vector<std::string> values = CollectInstanceFieldValues(pfc, instances, dot_field);
  if (!AnyInstanceFieldValue(values)) {
    return false;
  }

  for (const auto& value : values) {
    class_test_severe(value.empty(),
                      "dot-syntax field '%s' must be specified for all %s if provided for any of "
                      "them",
                      dot_field.c_str(),
                      species_description.c_str());
  }

  const std::string& first = values.front();
  for (const auto& value : values) {
    class_test_severe(value != first,
                      "%s must be identical for all %s",
                      dot_field.c_str(),
                      species_description.c_str());
  }

  auto existing_value = pfc->get<std::string>(legacy_key);
  class_test_severe(existing_value.has_value() && *existing_value != first,
                    "input sets both '%s' and dot-syntax field '%s' with different values",
                    legacy_key.c_str(),
                    dot_field.c_str());

  pfc->set(legacy_key, first);
  return true;
}

void TranslateSingleInstanceDotSyntax(FileContent* pfc) {
  if (!pfc) {
    throw std::logic_error("TranslateSingleInstanceDotSyntax: null FileContent*");
  }
  // A reparse of an already translated FileContent (pk_eq's w0_eff copies, shooting
  // steps) still consumes the dot keys, but copies nothing: the legacy key is the
  // live copy by then, and a caller that overrode it meant to.
  const bool reparse = pfc->single_instance_translated();
  for (const auto& spec : SingleInstanceTable()) {
    const std::string type(spec.type);
    const auto instances = pfc->instances_with("type", type);
    if (instances.empty()) {
      continue;
    }
    if (instances.size() > 1) {
      std::string joined;
      for (size_t i = 0; i < instances.size(); ++i) {
        joined += (i ? ", " : "") + instances[i];
      }
      class_stop_severe("species type '%s' is single-instance but was given %zu times (%s)",
                        type.c_str(),
                        instances.size(),
                        joined.c_str());
    }
    SpeciesInput input(pfc, instances.front());
    (void) input.get<std::string>("type");  // consume "<name>.type"
    for (const auto& fm : spec.fields) {
      const std::string dot(fm.dot);
      auto value = input.get<std::string>(dot);  // consumes "<name>.<dot>" if present
      if (!value || reparse) {
        continue;
      }
      const std::string legacy(fm.legacy);
      auto existing = pfc->get<std::string>(legacy);
      class_test_severe(existing && *existing != *value,
                        "input sets both legacy key '%s' and dot-syntax '%s.%s' with different "
                        "values",
                        legacy.c_str(),
                        instances.front().c_str(),
                        dot.c_str());
      pfc->set(
          legacy,
          *value);  // set() resets the read flag so the downstream consumer still sees this key
    }
  }
  pfc->set_single_instance_translated();
}

namespace {

bool IsSpeciesType(const std::string& name) {
  return std::any_of(kAllSpeciesFactories.begin(),
                     kAllSpeciesFactories.end(),
                     [&name](const auto& entry) { return entry.name == name; });
}

std::string SpeciesTypeList() {
  std::string out;
  for (const auto& entry : kAllSpeciesFactories) {
    out += (out.empty() ? "" : ", ") + std::string(entry.name);
  }
  return out;
}

}  // namespace

void RejectUnbuiltSpeciesInstances(const FileContent& fc) {
  // Collect first, judge second: the orphan test asks whether "N.type" exists
  // anywhere in the input, which is not known until the whole input is seen.
  struct DotEntry {
    std::string key;
    std::string instance;
    std::string field;
    std::string value;
    bool read;
  };
  std::vector<DotEntry> entries;
  std::set<std::string> declared;  // instances that have an "N.type" line
  fc.for_each([&](const std::string& key, const std::string& value, bool read) {
    const auto dot = key.find('.');
    if (dot == std::string::npos) {
      return;
    }
    DotEntry e{key, key.substr(0, dot), key.substr(dot + 1), value, read};
    if (e.field == "type") {
      declared.insert(e.instance);
    }
    entries.push_back(std::move(e));
  });

  std::vector<std::string> problems;
  std::vector<std::pair<std::string, std::string>> orphans;  // instance -> its keys, in input order
  for (const auto& e : entries) {
    if (e.field == "type") {
      // An illegal name is rejected even when the key was read: no factory can
      // build it (instances_with skips it), but a key-pattern scan may still read it.
      if (!FileContent::is_instance_name(e.instance)) {
        problems.push_back("'" + e.key + "': '" + e.instance +
                           "' is not a legal instance name (letters, digits and '_', not "
                           "starting with a digit)");
      }
      else if (e.read) {
        continue;  // a factory built this instance
      }
      else if (!IsSpeciesType(e.value)) {
        problems.push_back("'" + e.key + " = " + e.value + "': '" + e.value +
                           "' is not a species type. Species types: " + SpeciesTypeList());
      }
      else {
        problems.push_back("'" + e.key + " = " + e.value + "': species type '" + e.value +
                           "' cannot be declared with '<instance>.type' yet; configure it "
                           "with its legacy input keys (see explanatory.ini)");
      }
    }
    else if (declared.count(e.instance) == 0) {
      auto it = orphans.begin();
      while (it != orphans.end() && it->first != e.instance) {
        ++it;
      }
      if (it == orphans.end()) {
        orphans.emplace_back(e.instance, "'" + e.key + "'");
      }
      else {
        it->second += ", '" + e.key + "'";
      }
    }
  }
  for (const auto& [instance, keys] : orphans) {
    problems.push_back(keys + " set, but there is no '" + instance +
                       ".type', so no species is built from them");
  }

  if (problems.empty()) {
    return;
  }
  std::string listed;
  for (const auto& p : problems) {
    listed += "\n  - " + p;
  }
  class_stop_severe(
      "dot-syntax species input that builds no species (the run would silently compute a "
      "cosmology without it):%s",
      listed.c_str());
}
