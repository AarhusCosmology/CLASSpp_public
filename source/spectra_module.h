#ifndef SPECTRA_MODULE_H
#define SPECTRA_MODULE_H

#include <map>
#include <string>
#include <vector>

#include "acoustic_spline.h"
#include "base_module.h"
#include "input_module.h"

class SpectraModule : public BaseModule {
 public:
  SpectraModule(InputModulePtr input_module,
                PerturbationsModulePtr perturbations_module,
                PrimordialModulePtr primordial_module_,
                NonlinearModulePtr nonlinear_module,
                TransferModulePtr transfer_module);
  ~SpectraModule();
  /** The C_l of all types at one l. */
  struct ClAtL {
    std::vector<double> total;                /**< [index_ct], summed over the modes */
    std::vector<std::vector<double>> by_mode; /**< [index_md][index_ct] */
    std::vector<std::vector<double>>
        by_ic; /**< [index_md][index_ic1_ic2 * ct_size_ + index_ct], by pair of initial conditions */
  };
  void spectra_cl_at_l(double l, ClAtL& cl) const;
  std::map<std::string, int> cl_output_index_map() const;
  /** Names of the types with number counts or galaxy lensing in bins, in the order of index_ct:
      they follow the CMB types. */
  std::vector<std::string> binned_cl_names() const;
  /** The C_l to lmax by type, summed over modes, or of one mode (index_md >= 0) alone. */
  std::map<std::string, std::vector<double>> cl_output(int lmax, int index_md = -1) const;

  /** @name - information on number of modes and pairs of initial conditions */

  //@{
  int md_size_ = 0; /**< number of modes (scalar, tensor, ...) included in computation */
  std::vector<int>
      ic_size_; /**< for a given mode, ic_size[index_md] = number of initial conditions included in computation */
  std::vector<int>
      ic_ic_size_; /**< for a given mode, ic_ic_size[index_md] = number of pairs of (index_ic1, index_ic2) with index_ic2 >= index_ic1; this number is just N(N+1)/2  where N = ic_size[index_md] */
  std::vector<std::vector<bool>>
      is_non_zero_; /**< for a given mode, is_non_zero[index_md][index_ic1_ic2] is set to true if the pair of initial conditions (index_ic1, index_ic2) are statistically correlated, or to false if they are uncorrelated */
  //@}

  /** @name - information on number of type of C_l's (TT, TE...) */

  //@{

  bool has_tt_ = false; /**< do we want \f$ C_l^{TT}\f$? (T = temperature) */
  bool has_ee_ = false; /**< do we want \f$ C_l^{EE}\f$? (E = E-polarization) */
  bool has_te_ = false; /**< do we want \f$ C_l^{TE}\f$? */
  bool has_bb_ = false; /**< do we want \f$ C_l^{BB}\f$? (B = B-polarization) */
  bool has_pp_ = false; /**< do we want \f$ C_l^{\phi\phi}\f$? (CMB lensing potential) */
  bool has_sd_ = false; /**< do we want the C_l of the spectral distortions? */
  bool has_tp_ = false; /**< do we want \f$ C_l^{T\phi}\f$? */
  bool has_ep_ = false; /**< do we want \f$ C_l^{E\phi}\f$? */
  bool has_dd_ = false; /**< do we want \f$ C_l^{dd}\f$? (d = density) */
  bool has_pd_ = false; /**< do we want \f$ C_l^{\phi d}\f$? */
  bool has_ll_ = false; /**< do we want \f$ C_l^{ll}\f$? (l = galaxy lensing potential) */
  bool has_dl_ = false; /**< do we want \f$ C_l^{dl}\f$? */

  int index_ct_tt_ = -1; /**< index for type \f$ C_l^{TT} \f$*/
  int index_ct_ee_ = -1; /**< index for type \f$ C_l^{EE} \f$*/
  int index_ct_te_ = -1; /**< index for type \f$ C_l^{TE} \f$*/
  int index_ct_bb_ = -1; /**< index for type \f$ C_l^{BB} \f$*/
  int index_ct_pp_ = -1; /**< index for type \f$ C_l^{\phi\phi} \f$*/
  int index_ct_tp_ = -1; /**< index for type \f$ C_l^{T\phi} \f$*/
  int index_ct_ep_ = -1; /**< index for type \f$ C_l^{E\phi} \f$*/
  /** @name - anisotropies of the spectral distortions (sd_anisotropies): mu and y with the
   *  temperature, the polarization and each other */
  //@{
  int index_ct_tmu_  = -1;
  int index_ct_ty_   = -1;
  int index_ct_emu_  = -1;
  int index_ct_ey_   = -1;
  int index_ct_mumu_ = -1;
  int index_ct_muy_  = -1;
  int index_ct_yy_   = -1;
  //@}
  int index_ct_dd_ =
      -1; /**< first index for type \f$ C_l^{dd} \f$((d_size*d_size-(d_size-non_diag)*(d_size-non_diag-1)/2) values) */
  int index_ct_pd_ = -1; /**< first index for type \f$ C_l^{pd} \f$(d_size values) */
  int index_ct_ll_ =
      -1; /**< first index for type \f$ C_l^{ll} \f$((d_size*d_size-(d_size-non_diag)*(d_size-non_diag-1)/2) values) */
  int index_ct_dl_ = -1; /**< first index for type \f$ C_l^{dl} \f$(d_size values) */

  int ct_size_ = 0; /**< number of \f$ C_l \f$ types requested */
  int d_size_  = 0; /**< number of bins for which density Cl's are computed */
  //@}

  int l_size_max_ = 0;                     /**< greatest of all l_size[index_md] */
  std::vector<double> l_;                  /**< list of multipole values l[index_l] */
  std::vector<std::vector<int>> l_max_ct_; /**< last multipole (given as an input) at which
                         we want to output \f$ C_l\f$'s for a given mode and type;
                         l[index_md][l_size[index_md]-1] can be larger
                         than l_max[index_md], in order to ensure a
                         better interpolation with no boundary effects */
  std::vector<int> l_max_;                 /**< last multipole (given as an input) at which
                     we want to output \f$ C_l\f$'s for a given mode (maximized over types);
                     l[index_md][l_size[index_md]-1] can be larger
                     than l_max[index_md], in order to ensure a
                     better interpolation with no boundary effects */
  int l_max_tot_ = 0;                      /**< last multipole (given as an input) at which
                    we want to output \f$ C_l\f$'s (maximized over modes and types);
                    l[index_md][l_size[index_md]-1] can be larger
                    than l_max[index_md], in order to ensure a
                    better interpolation with no boundary effects */

  /** 2 theta_s, the frequency of the acoustic peaks in l: what AcousticSpline interpolates
      the CMB spectra with (also used by the lensing module) */
  double acoustic_omega_ = 0.;

 private:
  /** Overwrite the columns of a row that the cubic spline interpolated at l with their
      AcousticSpline values, where they have one (acoustic_). */
  void spectra_acoustic_at_l(int index_md, double l, double* row) const;
  void spectra_init();
  void spectra_indices();
  void spectra_cls();
  void spectra_compute_cl(int index_md,
                          int index_ic1,
                          int index_ic2,
                          int index_l,
                          const std::vector<double>& primordial_pk_cached,
                          const std::vector<double>& integration_weights,
                          const std::vector<double>& limber_integration_weights);

  PerturbationsModulePtr perturbations_module_;
  PrimordialModulePtr primordial_module_;
  NonlinearModulePtr nonlinear_module_;
  TransferModulePtr transfer_module_;

  /** @name - table of pre-computed C_l values, and related quantities */

  //@{

  std::vector<int>
      l_size_; /**< number of multipole values for each requested mode, l_size[index_md] */

  std::vector<std::vector<double>>
      cl_; /**< table of anisotropy spectra for each mode, multipole, pair of initial conditions and types, cl[index_md][(index_l * psp->ic_ic_size[index_md] + index_ic1_ic2) * psp->ct_size + index_ct] */
  std::vector<std::vector<double>>
      ddcl_; /**< second derivatives of previous table with respect to l, in view of spline interpolation */
  /** for each mode, the columns (index_ic1_ic2 * ct_size_ + index_ct) interpolated by an
      AcousticSpline instead of the cubic spline, with their splines (include/acoustic_spline.h) */
  std::vector<std::vector<std::pair<int, AcousticSpline>>> acoustic_;

  //@}
};

#endif  //SPECTRA_MODULE_H
