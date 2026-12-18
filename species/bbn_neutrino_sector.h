#pragma once

/** @file bbn_neutrino_sector.h The three Standard-Model neutrinos of the density-matrix stage,
 *  in the background and the perturbations.
 *
 *  Design: docs/superpowers/specs/2026-12-18-bbn-neutrinos-to-background-design.md
 *
 *  With 'bbn_neutrinos = density_matrix' the neutrino density matrices are solved once, here,
 *  and the three mass eigenstates take their spectra from the end of that solve: one
 *  BbnNeutrinoEigenstate (an ncdm species) per massive eigenstate, and one BbnNeutrinoMassless
 *  holding the massless ones together. Their distributions are not inputs, since the solve
 *  sets them; their masses follow from their sum and the ordering ('bbn_neutrino_mass_sum',
 *  'bbn_neutrino_ordering') with the splittings the solve uses. Every other species, N_ur and
 *  ncdm included, sits beside them as usual, except radiation after a reheating (below).
 *
 *  WHY ORDINARY SPECIES AND NOT A COMPOSITE. A CompositeSpecies is a sector whose members couple
 *  other than through gravity, and the modules find massless and ncdm species at the top level
 *  (the perturbations' massless approximations, initial neutrino fraction and tensor sources;
 *  the background's ncdm list). After the stage the eigenstates only free-stream, so they are
 *  sectors of their own; what binds them is that one factory makes them all from one solve,
 *  which they share.
 *
 *  WHY THE MASS EIGENSTATES. Once the collisions and the matter potentials are gone, the vacuum
 *  Hamiltonian is diagonal in the mass basis, so each eigenstate's spectrum is a constant of
 *  the free streaming; oscillations only turn the off-diagonal entries. Stopping the stage at
 *  m_e/T = 25-30 instead of 45-55 moves them by 1.4e-7 at T_RH = 3 MeV [M].
 *  'bbn_neutrino_eigenstates = averaged' gives each eigenstate the mean of the three, for
 *  comparison with treatments that assume flavour equilibrium.
 *
 *  OTHER SPECIES' RADIATION joins the stage's expansion rate in the standard history: the
 *  factory runs after every species with a closed-form density and before those that need the
 *  full one (the ultra-light axion, NEDE), and adds BackgroundDensityOverH0Sq of each species
 *  built before it, except the photons (the stage's own) and matter (the network adds the
 *  baryons). After a reheating it is refused (beyond N_eff 1e-3, the BBN check's threshold):
 *  the scalar heats the photons and not the other radiation, so how much of it there was during
 *  the reheating depends on where it comes from, which its amount today does not say. A model
 *  that says it (radiation from the scalar's decay, or there before it) is for when one is
 *  needed. */

#include <array>
#include <memory>
#include <string_view>
#include <vector>

#include "../species/ncdm_species.h"
#include "../species/species_build_context.h"
#include "../species/ultra_relativistic.h"
#include "bbn_density_matrix.h"

class SpeciesCollection;

/** What the sector's species share. */
struct BbnNeutrinoSectorData {
  std::shared_ptr<const NeutrinoMatricesResult> stage;
  std::array<double, 3> masses{};  /**< eV, of the mass eigenstates 1, 2, 3 */
  double mass_sum           = 0.0; /**< eV */
  NeutrinoOrdering ordering = NeutrinoOrdering::normal;
  bool averaged             = false; /**< each eigenstate takes the mean spectrum */
  double reheating_mev      = 0.0;   /**< T_RH, 0 for none */
  /** N_eff of the other species' radiation the stage included, at its end: R / (7/8 (4/11)^4/3). */
  double other_radiation_neff = 0.0;

  /** Eigenstate i's spectrum f(y) at the stage's nodes, as the background takes it. */
  std::vector<double> Spectrum(int i) const;
  /** Eigenstate i's N_eff, as the background takes it. */
  double Neff(int i) const;
  /** The three neutrinos' N_eff. */
  double NeffTotal() const;
};

/** A massive mass eigenstate: an ncdm species whose distribution is the stage's.
 *
 *  Its temperature and degeneracy are those of instant freeze-out, T_ncdm = (4/11)^{1/3} and
 *  deg_ncdm = 1, and the stage's spectrum is their Fermi-Dirac times a ratio: with
 *  T = (4/11)^{1/3} z_end in the stage's y (q = p / T_ncdm is y / T, with p today =
 *  y T_cmb / z_end), f0(q) = 2 r(q T) / ((2 pi)^3 (e^q + 1)) (CLASS's normalisation: neutrinos
 *  and antineutrinos), r = f (e^{y/T} + 1), splined as ln r in y between the stage's nodes and
 *  held at its end values outside them. T_ncdm and deg_ncdm only scale the variable and the
 *  prefactor of CLASS's integrals, so the distribution does not depend on them; they place the
 *  quadrature's nodes. A two-moment fit of A / (e^{y/T} + 1) placed them no better (spec,
 *  2026-12-18-bbn-neutrinos-to-background-design.md), so the plain values are used. */
class BbnNeutrinoEigenstate : public NCDMSpecies {
 public:
  BbnNeutrinoEigenstate(FileContent* pfc,
                        int eigenstate,
                        const NcdmSettings& settings,
                        const background* pba,
                        std::shared_ptr<const BbnNeutrinoSectorData> sector);

  double EvaluatePsdAnalytic(double q) const override;

  const BbnNeutrinoSectorData& sector() const {
    return *sector_;
  }
  int eigenstate() const {
    return eigenstate_;
  }

 private:
  std::shared_ptr<const BbnNeutrinoSectorData> sector_;
  int eigenstate_     = 0;
  double temperature_ = 1.0; /**< T = (4/11)^{1/3} z_end, in the stage's y */
  std::vector<double> y_, log_ratio_, log_ratio_dd_;
  bool ready_ = false;
};

/** The massless mass eigenstates, together: a massless species with their summed density. */
class BbnNeutrinoMassless : public UltraRelativisticSpecies {
 public:
  BbnNeutrinoMassless(const background& pba,
                      double omega0,
                      std::shared_ptr<const BbnNeutrinoSectorData> sector);
  const BbnNeutrinoSectorData& sector() const {
    return *sector_;
  }

 private:
  std::shared_ptr<const BbnNeutrinoSectorData> sector_;
};

namespace BbnNeutrinoSector {
inline constexpr std::string_view kTypeName = "bbn_neutrinos";
/** Builds the sector when 'bbn_neutrinos = density_matrix', and nothing otherwise. */
std::vector<Named> CreateAll(const SpeciesBuildContext& ctx);
/** The sector's shared data, found among the species by name; null without the sector. */
const BbnNeutrinoSectorData* Find(const SpeciesCollection& species);
/** The three neutrinos' N_eff as the background has them while they are relativistic: each
 *  massive eigenstate through its own quadrature (NeffContribution at z = 0, which sets the
 *  mass to zero, as the background module asks it), the massless ones as the stage gives
 *  them. */
double BackgroundNeff(const SpeciesCollection& species);
}  // namespace BbnNeutrinoSector
