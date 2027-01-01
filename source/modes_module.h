#ifndef MODES_MODULE_H
#define MODES_MODULE_H

#include <vector>

#include "base_module.h"

/** The modes, the initial conditions and the wavenumbers of a run. */
struct ModeGrid {
  /** @name - indices running on modes (scalar, vector, tensor) */
  //@{
  int index_md_scalars_ = -1; /**< index value for scalars */
  int index_md_tensors_ = -1; /**< index value for tensors */
  int index_md_vectors_ = -1; /**< index value for vectors */
  int md_size_          = 0;  /**< number of modes included in computation */
  //@}

  /** @name - indices running on initial conditions (for scalars: ad, cdi, nid, niv; for tensors: only one) */
  //@{
  int index_ic_ad_    = -1; /**< index value for adiabatic */
  int index_ic_cdi_   = -1; /**< index value for CDM isocurvature */
  int index_ic_bi_    = -1; /**< index value for baryon isocurvature */
  int index_ic_nid_   = -1; /**< index value for neutrino density isocurvature */
  int index_ic_niv_   = -1; /**< index value for neutrino velocity isocurvature */
  int index_ic_ten_   = -1; /**< index value for unique possibility for tensors */
  int index_ic_iso_v_ = -1; /**< vectors: neutrino-photon velocity isocurvature (2410.03612 3.1) */
  int index_ic_oct_v_ = -1; /**< vectors: neutrino octupole (2410.03612 3.2) */
  std::vector<int>
      ic_size_; /**< for a given mode, ic_size[index_md] = number of initial conditions included in computation */
  //@}

  /** @name - list of k values for each mode */
  //@{
  std::vector<int> k_size_cmb_;        /**< k_size_cmb[index_md] number of k values used
                        for CMB calculations, requiring a fine
                        sampling in k-space */
  std::vector<int> k_size_cl_;         /**< k_size_cl[index_md] number of k values used
                       for non-CMB \f$ C_l \f$ calculations, requiring a coarse
                       sampling in k-space. */
  std::vector<int> k_size_;            /**< k_size[index_md] = total number of k
                       values, including those needed for P(k) but not
                       for \f$ C_l \f$'s */
  std::vector<std::vector<double>> k_; /**< k[index_md][index_k] = list of values */
  double k_min_ = 0.0;                 /**< minimum value (over all modes) */
  double k_max_ = 0.0;                 /**< maximum value (over all modes) */
  std::vector<int>
      index_k_output_values_; /**< List of indices corresponding to k-values close to k_output_values for each mode.
                                     index_k_output_values[index_md*k_output_values_num+ik]*/
  //@}
};

/** Chooses the ModeGrid. It needs the background and the thermodynamics but no perturbation, so
 *  the primordial spectra, and what depends on them, can be computed before the perturbations:
 *  docs/superpowers/specs/2027-01-01-distortion-anisotropies-design.md */
class ModesModule : public BaseModule, public ModeGrid {
 public:
  ModesModule(InputModulePtr input_module,
              BackgroundModulePtr background_module,
              ThermodynamicsModulePtr thermodynamics_module);

 private:
  void DefineIndices();
  void ListWavenumbers();

  BackgroundModulePtr background_module_;
  ThermodynamicsModulePtr thermodynamics_module_;
};

#endif
