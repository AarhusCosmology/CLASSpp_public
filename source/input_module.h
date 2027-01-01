/** @file input_module.h Input parsing and cosmological-species construction. */

#ifndef __INPUT__
#define __INPUT__

#include <memory>
#include <string>
#include <vector>

#include "../species/base_species.h"
#include "../species/species_build_context.h"
#include "../species/species_collection.h"
#include "background.h"
#include "common.h"
#include "distortions.h"
#include "lensing.h"
#include "nonlinear.h"
#include "output.h"
#include "parser.h"
#include "perturbations.h"
#include "primordial.h"
#include "spectra.h"
#include "thermodynamics.h"
#include "transfer.h"

class Cosmology;

/** InputModule::DoShooting's answer. `converged` is the Cosmology the solver's last residual
 *  evaluation built, when that evaluation was at exactly the resolved unknowns: it is then the
 *  production cosmology, modules included. Otherwise `input` is a freshly built module. */
struct ShootingResult {
  InputModulePtr input;
  std::shared_ptr<Cosmology> converged;
};

class InputModule {
 public:
  InputModule(FileContent& fc);
  static void file_content_from_arguments(int argc, char** argv, FileContent& fc);

  /** Throw (severe) if the input holds parameters that nothing read: a misspelt name, or
   *  a parameter of a feature the input switches off. `allow_unread_parameters = yes`
   *  turns the error off; `write warnings = yes` then lists them. Cosmology(FileContent&)
   *  calls it once, on the caller's input. Not per InputModule: shooting and pk_eq build
   *  theirs from copies, which legitimately leave keys of the original unread. */
  static void RejectUnreadParameters(FileContent& fc);

  /** Resolve any per-species / theta_s shooting targets by root-finding. No targets (or
   *  already inside a shooting context) → returns the input unchanged. Called lazily by
   *  Cosmology::GetInputModule. */
  static ShootingResult DoShooting(const InputModulePtr& input_module);

  FileContent& file_content_;
  precision precision_;
  background background_;
  thermo thermodynamics_;
  perturbs perturbations_;
  transfers transfers_;
  primordial primordial_;
  spectra spectra_;
  nonlinear nonlinear_;
  lensing lensing_;
  distortions distortions_;
  output output_;
  /** All cosmological species, constructed at end of InputModule ctor. */
  SpeciesCollection all_species_;
  /** Pre-resolved Omega budget for coupled species (CDM, IDM_DR/IDR,
   *  IDM_DRMD/IDR_DRMD, DCDM_DR). Populated by ReadCoupledCluster during
   *  ReadContext and passed to ConstructSpecies via SpeciesBuildContext. */
  SpeciesOmegaBudget omega_budget_;
  /** Raw intermediates from phase-i parsing that coupled factories need for
   *  physics construction. Populated by ReadCoupledCluster alongside
   *  omega_budget_ and threaded through SpeciesBuildContext. */
  CoupledClusterInputs coupled_inputs_;
  /** How DoShooting resolved this module: the residual evaluations it took, and whether the
   *  last one (built from exactly the resolved unknowns) was kept as the production build.
   *  0 / false when there was nothing to shoot. */
  int shooting_evaluations_ = 0;
  bool shooting_build_kept_ = false;

 private:
  // Hook-based shooting (used by DoShooting). theta_s is identified by
  // target_name == "100*theta_s" / unknown_param == "h"; all targets are scalar.
  struct ShootingWorkspace {
    explicit ShootingWorkspace(FileContent& fc_ref) : fc(fc_ref) {}
    FileContent& fc;
    std::vector<ShootingTarget> targets;  // theta_s first (if present), then species in lex order
    // Parallel to targets: the all_species_ key owning each target ("" for the module-level
    // theta_s). Lets ShootingResidual route each slot to its species' ComputeShootingResidual
    // with the authoritative target (so the species never re-derives it from the file content).
    std::vector<std::string> target_species_keys;
    // Parallel to targets: each unknown is solved for in units of its seed's magnitude, so one
    // tol_shooting_deltax is relative for every target.
    std::vector<double> unknown_scale;
    // The most recent successful evaluation: the only one a solver can return without
    // evaluating again. Its unknowns are the exact strings written into the file content.
    std::shared_ptr<Cosmology> last;
    InputModule* last_input = nullptr;
    std::vector<std::string> last_unknowns;
    int evaluations = 0;
  };
  static void ShootingResidual(const double* x, int x_size, double* output, ShootingWorkspace* w);

  NcdmSettings MakeNcdmSettings() const;
  /** What the species factories and shooting guesses read of this module. It points to
   *  ncdm_settings and to the module, which must outlive it. */
  SpeciesBuildContext MakeSpeciesBuildContext(const NcdmSettings& ncdm_settings) const;
  void ConstructSpecies();

  /** Parse the coupled-species cluster (CDM, IDM_DR/IDR, IDM_DRMD/IDR_DRMD,
   *  DCDM_DR) into omega_budget_ and coupled_inputs_. Resolves f_idm_dr/f_idm_drmd
   *  CDM subtractions, IDR derivation from T_idr*Omega0_g, and the synchronous-gauge
   *  CDM minimum. Species-specific physics params (T_idr, l_max_idr, f_idm_drmd,
   *  delta_Neff_drmd, z_stop, G_over_aH_drmd, Gamma_dcdm, Omega_ini_dcdm) are
   *  owned by their species and parsed in each species' CreateAll; this
   *  function also stores them in coupled_inputs_ so factories need not re-parse.
   *  Called from ReadContext. */
  void ReadCoupledCluster();

  void ReadContext();           // phase i: inputs needed to build species
  void ReadVaryingConstants();  // part of phase i: m_e moves the neutrinos' N_eff
  /** m_e over its laboratory value through the BBN window (bbn_T9_initial to
   *  bbn_T9_final), which also holds the neutrino decoupling. A transition inside
   *  the window is refused: m_e would not be constant through it. */
  double ElectronMassDuringBbn() const;
  void ReadDerived();                // phase iii: everything else + species-dependent reads
  void ReadSpectrometer();           // part of phase iii: the channels of the distortions
  void SelectPerturbationEvolver();  // phase iv: opt into the explicit evolver
  void WriteParameterFiles();        // read/unread parameter dump (runs after ReadDerived)
  void input_read_precisions();
};

#endif
