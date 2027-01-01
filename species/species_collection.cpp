#include "species_collection.h"

#include <algorithm>
#include <stdexcept>

void SpeciesCollection::insert(std::string key, Ptr species) {
  if (frozen_) {
    throw std::logic_error("SpeciesCollection::insert: called after freeze()");
  }
  if (!species) {
    throw std::invalid_argument("SpeciesCollection::insert: null species");
  }
  if (contains(key)) {
    throw std::invalid_argument("SpeciesCollection::insert: duplicate key '" + key + "'");
  }
  species_.push_back(Entry{std::move(key), std::move(species)});
}

void SpeciesCollection::freeze() {
  if (frozen_) {
    throw std::logic_error("SpeciesCollection::freeze: called twice");
  }
  std::ranges::sort(species_, {}, &Entry::key);
  /* Stamp each species with its sorted index so AddPerturbationOutput can look up
     its own layout in ppw->pv->species_layouts[collection_index_]. */
  for (std::size_t i = 0; i < species_.size(); ++i) {
    species_[i].species->collection_index_ = i;
  }
  /* Stamp the cached matter classification once, now that every species (and every
     composite child) is fully constructed. Composites recurse into their children. */
  for (auto& entry : species_) {
    entry.species->FinalizeMatterClassification();
  }
  const auto* photons_slot = find("Photons");
  const auto* baryons_slot = find("Baryons");
  if (!photons_slot) {
    throw std::logic_error("SpeciesCollection::freeze: Photons species missing");
  }
  if (!baryons_slot) {
    throw std::logic_error("SpeciesCollection::freeze: Baryons species missing");
  }
  photons_         = photons_slot->get();
  baryons_         = baryons_slot->get();
  has_ncdm_        = std::ranges::any_of(species_, &BaseSpecies::HasNcdm);
  has_warm_matter_ = std::ranges::any_of(species_, &BaseSpecies::HasWarmMatter);
  frozen_          = true;
  photons_index_   = index_of("Photons");
  baryons_index_   = index_of("Baryons");
}

bool SpeciesCollection::contains(const std::string& key) const {
  return find(key) != nullptr;
}

const std::unique_ptr<BaseSpecies>* SpeciesCollection::find(const std::string& key) const {
  const auto it = std::ranges::find(species_, key, &Entry::key);
  return it == species_.end() ? nullptr : &it->species;
}

const std::unique_ptr<BaseSpecies>& SpeciesCollection::at(const std::string& key) const {
  if (const auto* p = find(key)) {
    return *p;
  }
  throw std::out_of_range("SpeciesCollection::at: no species with key '" + key + "'");
}
