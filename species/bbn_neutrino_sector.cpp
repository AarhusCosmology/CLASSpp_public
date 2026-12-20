#include "bbn_neutrino_sector.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../species/photons.h"
#include "../species/species_collection.h"
#include "arrays.h"
#include "background.h"
#include "errors.h"
#include "nonfinite.h"
#include "parser.h"
#include "precision.h"
#include "quadrature.h"

namespace {

constexpr double kPi = 3.141592653589793238463;
/* One species of neutrinos and antineutrinos against the photons, late: (7/8)(4/11)^(4/3). */
const double kNeffUnit = 7.0 / 8.0 * std::pow(4.0 / 11.0, 4.0 / 3.0);
/* The species keys. Find() looks for them, in this order. */
constexpr std::array<const char*, 4> kKeys = {"BbnNuMassless", "BbnNu1", "BbnNu2", "BbnNu3"};
/* As in the stage (bbn_stage.h): spectra are floored at this fraction of their largest value
   before their logarithm is splined, so that an f that is exactly 0 makes a mild kink. */
constexpr double kRelativeFloor = 1.0e-30;

/* Nodes of an eigenstate's default quadrature (Fermi-Dirac's Gaussian rule), for the background
   and the perturbations. Against a 160-node trapezoid to q = 40, at T_RH from 0.7 MeV to none
   and masses 0.06 or 3 x 0.2 eV: lensed TT, EE, phiphi within 7e-5, P(k) within 3e-4 (the
   reference's own spread), N_eff within 3e-5 and Omega_ncdm within 3e-4 (7e-5 from 3 MeV up),
   the level of CLASS's default quadrature for thermal neutrinos [measured 2026-12-18]. */
constexpr int kQuadratureNodes = 6;

/* ln(e^t + 1), without overflow. */
double LogOnePlusExp(double t) {
  return t > 0.0 ? t + std::log1p(std::exp(-t)) : std::log1p(std::exp(t));
}

/* The cubic spline through (x, y) with second derivatives dd, at u inside [x0, x_last]. */
double SplineAt(const std::vector<double>& x,
                const std::vector<double>& y,
                const std::vector<double>& dd,
                double u) {
  std::size_t hi = 1;
  while (hi + 1 < x.size() && x[hi] < u) {
    ++hi;
  }
  const std::size_t lo = hi - 1;
  const double h       = x[hi] - x[lo];
  const double a       = (x[hi] - u) / h;
  const double b       = (u - x[lo]) / h;
  return a * y[lo] + b * y[hi] +
         ((a * a * a - a) * dd[lo] + (b * b * b - b) * dd[hi]) * h * h / 6.0;
}

/* The stage depends on its inputs and on the other species' radiation; a shooting rebuilds
   the species at every step with the same of both, and an MCMC that rejects a proposed T_RH
   returns to the one before. So the last kRemembered solves are kept. */
struct StageKey {
  double reheating = 0.0, rtol = 0.0, x_start = 0.0, T_cmb = 0.0, y_max = 0.0;
  double dm31         = 0.0; /* the ordering's mixing, by its one splitting that differs in sign */
  int momenta         = 0;
  int exact_samples   = 0;
  double kernel_reuse = 0.0;
  std::vector<double> other; /* R at fixed scale factors across the stage */
  bool operator==(const StageKey& o) const {
    return reheating == o.reheating && rtol == o.rtol && x_start == o.x_start && T_cmb == o.T_cmb &&
           y_max == o.y_max && dm31 == o.dm31 && momenta == o.momenta &&
           exact_samples == o.exact_samples && kernel_reuse == o.kernel_reuse && other == o.other;
  }
  /* A strict weak ordering only when Finite(): a NaN compares false both ways. */
  bool operator<(const StageKey& o) const {
    return std::tie(reheating,
                    rtol,
                    x_start,
                    T_cmb,
                    y_max,
                    dm31,
                    momenta,
                    exact_samples,
                    kernel_reuse,
                    other) < std::tie(o.reheating,
                                      o.rtol,
                                      o.x_start,
                                      o.T_cmb,
                                      o.y_max,
                                      o.dm31,
                                      o.momenta,
                                      o.exact_samples,
                                      o.kernel_reuse,
                                      o.other);
  }
  /* Whether every number is finite, which nothing has made sure of here: the stage checks some
     of the input's numbers only when it is solved, and the other species' radiation is whatever
     their densities give. */
  bool Finite() const {
    for (double v : {reheating, rtol, x_start, T_cmb, y_max, dm31, kernel_reuse}) {
      if (IsNonFinite(v)) {
        return false;
      }
    }
    return FirstNonFinite(other.data(), static_cast<int>(other.size())) < 0;
  }
};

constexpr std::size_t kRemembered = 3;

std::shared_ptr<const NeutrinoMatricesResult> SolveRemembered(const NeutrinoMatricesInput& input,
                                                              const StageKey& key) {
  struct Solve {
    StageKey key;
    std::shared_ptr<const NeutrinoMatricesResult> result;
  };
  static std::mutex mutex;
  static std::vector<Solve> remembered; /* the most recently used first */
  /* Every key whose stage failed with a computation error, for the whole process. A sampler
     that holds T_RH fixed evaluates many cosmologies at it in a row (CLiENT with T_RH in a block
     of its own: 8 cosmologies x 4 nuisance sets = 32 calls on one rank), and a failing stage
     takes as long at every call as at the first, up to an hour at 50 momenta: one rank then
     needed 8 to 30 hours for its cluster while the others waited. The stage fails at a fraction
     of a percent of T_RH, so keeping every failure costs little. A map to the message rather
     than a set of keys, at the same cost, so that a refused call still says what went wrong.
     Only finite keys: operator< orders no others. A severe error is not kept: it is the input's
     structure, the machine or a bug, and bad_alloc is not even a property of the key. */
  static std::map<StageKey, std::string> failed;
  const std::scoped_lock lock(mutex);
  for (std::size_t i = 0; i < remembered.size(); ++i) {
    if (remembered[i].key == key) {
      std::rotate(remembered.begin(), remembered.begin() + i, remembered.begin() + i + 1);
      return remembered.front().result;
    }
  }
  const bool finite = key.Finite();
  if (finite) {
    const auto found = failed.find(key);
    if (found != failed.end()) {
      class_stop(
          "the density-matrix stage failed before at these settings (T_RH = %g MeV) and "
          "is not solved again in this process: %s",
          key.reheating,
          found->second.c_str());
    }
  }
  std::shared_ptr<const NeutrinoMatricesResult> result;
  try {
    result = std::make_shared<const NeutrinoMatricesResult>(SolveNeutrinoMatrices(input));
  }
  catch (const std::exception& e) {
    if (finite && IsComputationError(e)) {
      failed.emplace(key, e.what());
    }
    throw;
  }
  remembered.insert(remembered.begin(), Solve{key, result});
  if (remembered.size() > kRemembered) {
    remembered.pop_back();
  }
  return result;
}

}  // namespace

// ── The shared data ─────────────────────────────────────────────────────────

std::vector<double> BbnNeutrinoSectorData::Spectrum(int i) const {
  if (!averaged) {
    return stage->f_mass[i];
  }
  std::vector<double> mean(stage->y.size(), 0.0);
  for (std::size_t m = 0; m < mean.size(); ++m) {
    mean[m] = (stage->f_mass[0][m] + stage->f_mass[1][m] + stage->f_mass[2][m]) / 3.0;
  }
  return mean;
}

double BbnNeutrinoSectorData::Neff(int i) const {
  if (!averaged) {
    return stage->neff_mass[i];
  }
  return NeffTotal() / 3.0;
}

double BbnNeutrinoSectorData::NeffTotal() const {
  return stage->neff_mass[0] + stage->neff_mass[1] + stage->neff_mass[2];
}

// ── A massive eigenstate ────────────────────────────────────────────────────

BbnNeutrinoEigenstate::BbnNeutrinoEigenstate(FileContent* pfc,
                                             int eigenstate,
                                             const NcdmSettings& settings,
                                             const background* pba,
                                             std::shared_ptr<const BbnNeutrinoSectorData> sector)
    : NCDMSpecies(pfc,
                  "bbn_nu_" + std::to_string(eigenstate + 1),
                  settings,
                  pba,
                  nullptr,
                  NCDMBaseSpecies::DeferInit{}),
      sector_(std::move(sector)), eigenstate_(eigenstate) {
  /* The stage sets the distribution, and 'bbn_neutrino_mass_sum' with the ordering the mass: an
     instance key for them would be replaced, so it is refused. The quadrature keys stay. */
  const std::string instance = "bbn_nu_" + std::to_string(eigenstate + 1);
  for (const char* field :
       {"m", "T", "deg", "Omega", "omega", "ksi", "use_psd_file", "psd_filename"}) {
    class_test_severe(pfc->get<std::string>(instance + "." + field).has_value(),
                      "'%s.%s': the density matrices set the distributions of their mass "
                      "eigenstates, and 'bbn_neutrino_mass_sum' with 'bbn_neutrino_ordering' "
                      "their masses",
                      instance.c_str(),
                      field);
  }
  /* A fixed quadrature: Fermi-Dirac's Gaussian rule with kQuadratureNodes nodes, for the
     background and the perturbations alike, unless the instance's keys choose another. The
     automatic choice picks a rule and a number of nodes per spectrum, and switches between
     them as T_RH or the masses change (from 41 to 581 background nodes between neighbouring
     temperatures at T_RH = 1 MeV), which would put steps into a likelihood. */
  const auto given = [&](const char* field) {
    return pfc->get<std::string>(instance + "." + field).has_value();
  };
  if (!given("quadrature_strategy")) {
    quadrature_strategy_ = qm_FermiDirac;
  }
  if (!given("momenta_bins")) {
    input_q_size_ = kQuadratureNodes;
  }
  if (!given("momenta_bins_bg")) {
    input_q_size_bg_ = input_q_size_;
  }

  const NeutrinoMatricesResult& stage = *sector_->stage;
  const std::vector<double> f         = sector_->Spectrum(eigenstate);
  y_                                  = stage.y;

  /* Instant freeze-out's temperature, in the stage's y: the photons' a T_gamma at the end of the
     stage is z_end. */
  temperature_ = std::cbrt(4.0 / 11.0) * stage.z_end;

  /* ln r at the nodes, f floored as in the stage. */
  double largest = 0.0;
  for (double v : f) {
    largest = std::max(largest, v);
  }
  class_test_severe(!(largest > 0.0),
                    "bbn_neutrinos: mass eigenstate %d has no neutrinos at the end of the stage",
                    eigenstate + 1);
  const double floor = std::max(kRelativeFloor * largest, 1.0e-300);
  log_ratio_.resize(y_.size());
  log_ratio_dd_.resize(y_.size());
  for (std::size_t m = 0; m < y_.size(); ++m) {
    log_ratio_[m] = std::log(std::max(f[m], floor)) + LogOnePlusExp(y_[m] / temperature_);
  }
  array_spline_table_lines(y_.data(),
                           static_cast<int>(y_.size()),
                           log_ratio_.data(),
                           1,
                           log_ratio_dd_.data(),
                           _SPLINE_EST_DERIV_);
  ready_ = true;

  /* Instant freeze-out's temperature and degeneracy; the mass is the input's. */
  m_in_eV_ = sector_->masses[eigenstate];
  deg_     = 1.0;
  T_       = std::cbrt(4.0 / 11.0);
  BuildQuadratureAndMass(settings);
  ResolveMassOmegaClosure(settings);
}

double BbnNeutrinoEigenstate::EvaluatePsdAnalytic(double q) const {
  if (!ready_) {
    throw std::logic_error("BbnNeutrinoEigenstate::EvaluatePsdAnalytic called before its spectrum");
  }
  const double y     = std::clamp(q * temperature_, y_.front(), y_.back());
  const double ratio = std::exp(SplineAt(y_, log_ratio_, log_ratio_dd_, y));
  /* CLASS's normalisation (NCDMBaseSpecies::EvaluatePsdAnalytic): neutrinos and antineutrinos,
     over (2 pi)^3. */
  return 2.0 / (8.0 * kPi * kPi * kPi) * ratio / (std::exp(q) + 1.0);
}

// ── The massless eigenstates ────────────────────────────────────────────────

BbnNeutrinoMassless::BbnNeutrinoMassless(const background& pba,
                                         double omega0,
                                         std::shared_ptr<const BbnNeutrinoSectorData> sector)
    : UltraRelativisticSpecies(pba, omega0, "BbnNuMassless", "bbn_nu_massless"),
      sector_(std::move(sector)) {}

// ── The factory ─────────────────────────────────────────────────────────────

std::vector<Named> BbnNeutrinoSector::CreateAll(const SpeciesBuildContext& ctx) {
  std::vector<Named> result;
  if (!ctx.pba->bbn_neutrino_sector) {
    return result;
  }
  FileContent& pfc     = *ctx.pfc;
  const background& ba = *ctx.pba;
  const precision& pr  = *ctx.ppr;

  auto data = std::make_shared<BbnNeutrinoSectorData>();
  /* The masses follow from their sum and the ordering, with the splittings the density matrices
     oscillate with: the measured ones, NuFIT's best fit for the ordering. The default is the
     smallest sum of the normal ordering. A sum below the ordering's smallest is allowed (a
     sampler may start at zero): the smallest sum's masses are then scaled down. */
  bool inverted = false;
  pfc.read_choice("bbn_neutrino_ordering", inverted, {{"normal", false}, {"inverted", true}});
  data->ordering = inverted ? NeutrinoOrdering::inverted : NeutrinoOrdering::normal;
  NeutrinoMatricesInput mixing;
  SetNeutrinoMixing(data->ordering, &mixing);
  data->mass_sum = pfc.get_or("bbn_neutrino_mass_sum",
                              MinimalNeutrinoMassSum(mixing.dm21, mixing.dm31));
  class_test(!(data->mass_sum >= 0.0),
             "'bbn_neutrino_mass_sum' is the sum of the neutrino masses in eV and cannot be "
             "negative; got %g",
             data->mass_sum);
  data->masses = NeutrinoMasses(data->mass_sum, mixing.dm21, mixing.dm31);
  pfc.read_choice("bbn_neutrino_eigenstates",
                  data->averaged,
                  {{"mass", false}, {"averaged", true}});

  /* T_RH is a value a sampler varies, so a negative one rejects the point. */
  const double reheating = pfc.get_or("bbn_reheating_temperature", 0.0);
  class_test(!(reheating >= 0.0),
             "'bbn_reheating_temperature' is T_RH in MeV and must be positive, or 0 for no "
             "reheating; got %g",
             reheating);

  /* The other species' radiation, from every species built so far but the photons and matter.
     One that cannot give its density before the background is solved stops the run here. */
  std::vector<const BaseSpecies*> others;
  for (const auto& sp : *ctx.all_species) {
    if (dynamic_cast<const PhotonsSpecies*>(sp.get()) != nullptr ||
        sp->energy_type() == BaseSpecies::EnergyType::Matter) {
      continue;
    }
    try {
      (void) sp->BackgroundDensityOverH0Sq(1.0e-10, ba.H0);
    }
    catch (const std::exception& e) {
      class_stop_severe(
          "'bbn_neutrinos = density_matrix' adds the radiation of every other species to the "
          "expansion while the neutrinos decouple, but species '%s' cannot give its density "
          "before the background is solved (%s)",
          sp->name().c_str(),
          e.what());
    }
    others.push_back(sp.get());
  }
  const double omega_g = ba.Omega0_g;
  const double H0      = ba.H0;
  /* R(a) = a^4 rho(a) / rho_gamma,0, CLASS's a. */
  auto other_radiation = [others, omega_g, H0](double a) {
    double sum = 0.0;
    for (const BaseSpecies* sp : others) {
      sum += sp->BackgroundDensityOverH0Sq(a, H0);
    }
    return sum * a * a * a * a / omega_g;
  };

  NeutrinoMatricesInput input;
  SetNeutrinoMixing(data->ordering, &input);
  input.momenta            = pr.bbn_density_matrix_momenta;
  input.y_max              = pr.bbn_density_matrix_y_max;
  input.rtol               = pr.tol_bbn_density_matrix;
  input.reheating_mev      = reheating;
  input.threads            = static_cast<int>(ba.number_of_threads);
  input.x_start            = pr.bbn_density_matrix_x_start > 0. ? pr.bbn_density_matrix_x_start
                                                                : (reheating > 0. ? 0.001 : 0.01);
  input.T_cmb              = ba.T_cmb;
  input.exact_sample_every = pr.bbn_density_matrix_exact_samples;
  input.kernel_reuse       = pr.bbn_density_matrix_kernel_reuse;
  data->reheating_mev      = reheating;
  /* The scale factors at which the other radiation is probed: from before the stage starts
     after a reheating (T ~ 2 GeV) to after it ends (20 keV). */
  const std::array<double, 6> probes = {1.0e-13, 1.0e-12, 1.0e-11, 1.0e-10, 1.0e-9, 1.0e-8};
  if (reheating > 0.) {
    /* After a reheating the stage takes no other radiation: how much of it there was during the
       reheating depends on where it comes from, which its amount today does not say. So a
       species that is radiation then is refused; the threshold is the BBN check's
       (thermodynamics_module.cpp), up to which radiation may be missing from the stage. */
    for (const BaseSpecies* sp : others) {
      double most = 0.0;
      for (double a : probes) {
        most = std::max(most, sp->BackgroundDensityOverH0Sq(a, H0) * a * a * a * a / omega_g);
      }
      class_test_severe(most / kNeffUnit > 1.0e-3,
                        "after a reheating ('bbn_reheating_temperature' = %g MeV) the "
                        "density-matrix neutrinos take no radiation beside them, but species "
                        "'%s' is radiation then (N_eff %g): how much of it there was during the "
                        "reheating depends on where it comes from, which its amount today does "
                        "not say",
                        reheating,
                        sp->name().c_str(),
                        most / kNeffUnit);
    }
  }
  StageKey key{reheating,
               input.rtol,
               input.x_start,
               input.T_cmb,
               input.y_max,
               input.dm31,
               input.momenta,
               input.exact_sample_every,
               input.kernel_reuse,
               {}};
  bool any_other = false;
  for (double a : probes) {
    key.other.push_back(reheating > 0. ? 0.0 : other_radiation(a));
    any_other = any_other || key.other.back() != 0.0;
  }
  if (any_other) {
    input.other_radiation = other_radiation;
  }
  data->stage = SolveRemembered(input, key);
  if (any_other) {
    const NeutrinoMatricesResult& s = *data->stage;
    const double a_end = std::exp(s.stage.ln_a.back()) * ba.T_cmb * 8.617333262e-11 / s.z_end;
    data->other_radiation_neff = other_radiation(a_end) / kNeffUnit;
  }

  /* The species: one ncdm per massive eigenstate, one massless species for the rest. */
  std::shared_ptr<const BbnNeutrinoSectorData> shared = data;
  double massless_neff                                = 0.0;
  for (int i = 0; i < 3; ++i) {
    if (data->masses[i] > 0.0) {
      /* The instance's keys (its quadrature) are this factory's: say so, as a type line
         would, so that RejectUnbuiltSpeciesInstances does not take them for orphans. An
         instance that is not built (a massless eigenstate) keeps no type, and its keys are
         refused. */
      const std::string type_key = "bbn_nu_" + std::to_string(i + 1) + ".type";
      pfc.set(type_key, std::string(kTypeName));
      (void) pfc.get<std::string>(type_key);
      result.push_back({kKeys[i + 1],
                        std::make_unique<BbnNeutrinoEigenstate>(ctx.pfc,
                                                                i,
                                                                *ctx.ncdm_settings,
                                                                ctx.pba,
                                                                shared)});
    }
    else {
      massless_neff += data->Neff(i);
    }
  }
  if (massless_neff > 0.0) {
    result.push_back(
        {kKeys[0],
         std::make_unique<BbnNeutrinoMassless>(ba, massless_neff * kNeffUnit * omega_g, shared)});
  }
  return result;
}

double BbnNeutrinoSector::BackgroundNeff(const SpeciesCollection& species) {
  const BbnNeutrinoSectorData* data = Find(species);
  if (data == nullptr) {
    return 0.0;
  }
  double neff = 0.0;
  for (int i = 0; i < 3; ++i) {
    const auto* p  = species.find(kKeys[i + 1]);
    neff          += p != nullptr ? (*p)->NeffContribution(0.) : data->Neff(i);
  }
  return neff;
}

const BbnNeutrinoSectorData* BbnNeutrinoSector::Find(const SpeciesCollection& species) {
  for (const char* key : kKeys) {
    if (const auto* p = species.find(key)) {
      if (const auto* massless = dynamic_cast<const BbnNeutrinoMassless*>(p->get())) {
        return &massless->sector();
      }
      if (const auto* massive = dynamic_cast<const BbnNeutrinoEigenstate*>(p->get())) {
        return &massive->sector();
      }
    }
  }
  return nullptr;
}
