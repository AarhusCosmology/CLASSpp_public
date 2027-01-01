#ifndef OUTPUT_MODULE_H
#define OUTPUT_MODULE_H

#include <string>

#include "base_module.h"
#include "input_module.h"

class OutputModule : public BaseModule {
 public:
  OutputModule(InputModulePtr input_module,
               BackgroundModulePtr background_module,
               ThermodynamicsModulePtr thermodynamics_module,
               PerturbationsModulePtr perturbations_module,
               PrimordialModulePtr primordial_module,
               NonlinearModulePtr nonlinear_module,
               SpectraModulePtr spectra_module,
               LensingModulePtr lensing_module,
               DistortionsModulePtr distortions_module);

 private:
  /** A pair of initial conditions in the output files: "ad" or "ad_cdi" in the file name,
   *  "adiabatic (AD)" or "cross ADxCDI" in the header. */
  struct IcPairName {
    std::string suffix;
    std::string title;
  };
  IcPairName ic_pair_name(int index_md, int index_ic1, int index_ic2) const;
  /** "scalar", "vector" or "tensor"; its first letter names the mode in the file names. */
  std::string mode_name(int index_md) const;

  void output_init();
  void output_cl();
  void output_pk(enum pk_outputs pk_output);
  void output_tk();
  /** The vector-mode transfer functions (output 'wTk'): tk_v.dat, or tk_v_<ic>.dat. */
  void output_vector_tk();
  void output_background();
  void output_thermodynamics();
  void output_bbn();
  void output_bbn_neutrinos();
  void output_perturbations();
  void output_primordial();
  /** The spectral distortion and the heating history behind it: sd.dat, sd_heating.dat. */
  void output_distortions();
  /** A table as the .dat files have it: '#', the numbered column titles, then one line per
   *  row. */
  static void output_print_table(FILE* out, const OutputTable& table);
  /** The notes of a table, as comment lines. */
  static void output_notes(FILE* out, const OutputTable& table);
  /** The comment lines with the range and number of wavenumbers of a mode. */
  void output_k_range(FILE* out, int index_md) const;
  /** Opens the file <root><name> for writing. */
  FILE* open_file(const std::string& name) const;
  /** "z<i>_" in the file names when there are several output redshifts, "" when there is one. */
  std::string redshift_prefix(int index_z) const;
  FILE* output_open_cl_file(const std::string& name, const std::string& first_line, int lmax) const;
  void output_one_line_of_cl(FILE* clfile, double l, const double* cl) const;
  FILE* output_open_pk_file(const std::string& name, const std::string& first_line, double z) const;

  BackgroundModulePtr background_module_;
  ThermodynamicsModulePtr thermodynamics_module_;
  PerturbationsModulePtr perturbations_module_;
  PrimordialModulePtr primordial_module_;
  NonlinearModulePtr nonlinear_module_;
  SpectraModulePtr spectra_module_;
  LensingModulePtr lensing_module_;
  DistortionsModulePtr distortions_module_;
};

#endif  //OUTPUT_MODULE_H
