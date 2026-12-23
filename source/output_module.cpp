/** @file output_module.cpp
 * Writes the requested CLASS results after the required modules have been
 * constructed.
 */

#include "output_module.h"

#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

#include "background_module.h"
#include "lensing_module.h"
#include "nonlinear_module.h"
#include "perturbations_module.h"
#include "primordial_module.h"
#include "species/dncdm_dr_species.h"
#include "species/idm_dr_idr_species.h"
#include "species/ncdm_base_species.h"
#include "spectra_module.h"
#include "thermodynamics_module.h"

OutputModule::OutputModule(InputModulePtr input_module,
                           BackgroundModulePtr background_module,
                           ThermodynamicsModulePtr thermodynamics_module,
                           PerturbationsModulePtr perturbations_module,
                           PrimordialModulePtr primordial_module,
                           NonlinearModulePtr nonlinear_module,
                           SpectraModulePtr spectra_module,
                           LensingModulePtr lensing_module)
    : BaseModule(std::move(input_module)), background_module_(std::move(background_module)),
      thermodynamics_module_(std::move(thermodynamics_module)),
      perturbations_module_(std::move(perturbations_module)),
      primordial_module_(std::move(primordial_module)),
      nonlinear_module_(std::move(nonlinear_module)), spectra_module_(std::move(spectra_module)),
      lensing_module_(std::move(lensing_module)) {
  output_init();
}

/**
 * This routine writes the output in files.
 *
 *
 */

void OutputModule::output_init() {
  /** Summary: */

  /** - check that we really want to output at least one file */

  if ((!ppt->has_cls) && (!ppt->has_pk_matter) && (!ppt->has_density_transfers) &&
      (!ppt->has_velocity_transfers) && (!ppt->has_vector_velocity_transfers) &&
      (!pop->write_background) && (!pop->write_thermodynamics) && (!pop->write_bbn) &&
      (!pop->write_bbn_neutrinos) && (!pop->write_perturbations) && (!pop->write_primordial)) {
    if (pop->output_verbose > 0) {
      printf("No output files requested. Output module skipped.\n");
    }
    return;
  }
  if (pop->output_verbose > 0) {
    printf("Writing output files in %s... \n", pop->root.c_str());
  }

  /** - deal with all anisotropy power spectra \f$ C_l\f$'s */

  if (ppt->has_cls) {
    output_cl();
  }

  /** - deal with all Fourier matter power spectra P(k)'s */

  if (ppt->has_pk_matter) {
    output_pk(pk_linear);

    if (pnl->method != nl_none) {
      output_pk(pk_nonlinear);
    }
  }

  /** - deal with density and matter power spectra */

  if ((ppt->has_density_transfers) || (ppt->has_velocity_transfers)) {
    output_tk();
  }

  if (ppt->has_vector_velocity_transfers) {
    output_vector_tk();
  }

  /** - deal with background quantities */

  if (pop->write_background) {
    output_background();
  }

  /** - deal with thermodynamics quantities */

  if (pop->write_thermodynamics) {
    output_thermodynamics();
  }

  /** - deal with the history of the solved BBN network */

  if (pop->write_bbn) {
    output_bbn();
  }
  if (pop->write_bbn_neutrinos) {
    output_bbn_neutrinos();
  }

  /** - deal with perturbation quantities */

  if (pop->write_perturbations) {
    output_perturbations();
  }

  /** - deal with primordial spectra */

  if (pop->write_primordial) {
    output_primordial();
  }
}

std::string OutputModule::mode_name(int index_md) const {
  if (_scalarsEXT_) {
    return "scalar";
  }
  return _vectorsEXT_ ? "vector" : "tensor";
}

OutputModule::IcPairName OutputModule::ic_pair_name(int index_md,
                                                    int index_ic1,
                                                    int index_ic2) const {
  struct IcName {
    int index_ic; /* -1 if the run does not have it */
    std::string suffix;
    std::string acronym;
    std::string title;
  };
  const PerturbationsModule& ppert = *perturbations_module_;
  std::vector<IcName> names;
  if (_scalarsEXT_) {
    names = {{ppert.index_ic_ad_, "ad", "AD", "adiabatic"},
             {ppert.index_ic_bi_, "bi", "BI", "baryon isocurvature"},
             {ppert.index_ic_cdi_, "cdi", "CDI", "CDM isocurvature"},
             {ppert.index_ic_nid_, "nid", "NID", "neutrino density isocurvature"},
             {ppert.index_ic_niv_, "niv", "NIV", "neutrino velocity isocurvature"}};
  }
  else if (_vectorsEXT_) {
    names = {{ppert.index_ic_iso_v_, "iso", "ISO", "isocurvature"},
             {ppert.index_ic_oct_v_, "oct", "OCT", "octupole"}};
  }

  const IcName* ic1 = nullptr;
  const IcName* ic2 = nullptr;
  for (const IcName& name : names) {
    if (name.index_ic == index_ic1) {
      ic1 = &name;
    }
    if (name.index_ic == index_ic2) {
      ic2 = &name;
    }
  }
  class_test((ic1 == nullptr) || (ic2 == nullptr),
             "the initial conditions %d and %d of the %s modes have no name",
             index_ic1,
             index_ic2,
             mode_name(index_md).c_str());

  if (ic1 == ic2) {
    return {ic1->suffix, ic1->title + " (" + ic1->acronym + ")"};
  }
  return {ic1->suffix + "_" + ic2->suffix, "cross " + ic1->acronym + "x" + ic2->acronym};
}

/**
 * This routines writes the output in files for anisotropy power spectra \f$ C_l\f$'s.
 *
 */

void OutputModule::output_cl() {
  /** Summary: */

  /** - define local variables */

  /** - first, allocate all arrays of files */

  std::vector<std::vector<FILE*>> out_md_ic(spectra_module_->md_size_);

  std::vector<FILE*> out_md(spectra_module_->md_size_, nullptr);

  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    out_md_ic[index_md].resize(spectra_module_->ic_ic_size_[index_md], nullptr);
  }

  /** - second, open only the relevant files, and write a heading in each of them */

  std::string file_name;
  file_name = pop->root + "cl.dat";

  FILE* out;
  output_open_cl_file(&out, file_name, "total [l(l+1)/2pi] C_l's", spectra_module_->l_max_tot_);

  FILE* out_lensed = nullptr;
  if (ple->has_lensed_cls) {
    file_name = pop->root + "cl_lensed.dat";

    output_open_cl_file(&out_lensed,
                        file_name,
                        "total lensed [l(l+1)/2pi] C_l's",
                        lensing_module_->l_lensed_max_);
  }

  std::string first_line;

  if (perturbations_module_->md_size_ > 1) {
    for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
      const std::string mode = mode_name(index_md);
      file_name              = pop->root + "cl" + mode[0] + ".dat";
      first_line             = "[l(l+1)/2pi] C_l's for " + mode + " mode";

      output_open_cl_file(&(out_md[index_md]),
                          file_name,
                          first_line.c_str(),
                          spectra_module_->l_max_[index_md]);
    }
  }

  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    if (perturbations_module_->ic_size_[index_md] > 1) {
      for (int index_ic1 = 0; index_ic1 < perturbations_module_->ic_size_[index_md]; index_ic1++) {
        for (int index_ic2 = index_ic1; index_ic2 < perturbations_module_->ic_size_[index_md];
             index_ic2++) {
          const std::string mode = mode_name(index_md);
          const IcPairName pair  = ic_pair_name(index_md, index_ic1, index_ic2);
          file_name              = pop->root + "cl" + mode[0] + "_" + pair.suffix + ".dat";
          first_line             = "[l(l+1)/2pi] C_l's for " + mode + " " + pair.title + " mode";

          int index_ic1_ic2 =
              index_symmetric_matrix(index_ic1, index_ic2, spectra_module_->ic_size_[index_md]);

          if (spectra_module_->is_non_zero_[index_md][index_ic1_ic2]) {
            output_open_cl_file(&(out_md_ic[index_md][index_ic1_ic2]),
                                file_name,
                                first_line.c_str(),
                                spectra_module_->l_max_[index_md]);
          }
        }
      }
    }
  }

  /** - third, perform loop over l. For each multipole, get all \f$ C_l\f$'s
      by calling spectra_cl_at_l() and distribute the results to
      relevant files */

  SpectraModule::ClAtL cl;
  std::vector<double> cl_lensed(spectra_module_->ct_size_);
  for (int l = 2; l <= spectra_module_->l_max_tot_; l++) {
    spectra_module_->spectra_cl_at_l(l, cl);

    output_one_line_of_cl(out, l, cl.total.data(), spectra_module_->ct_size_);

    if ((ple->has_lensed_cls) && (l <= lensing_module_->l_lensed_max_)) {
      lensing_module_->lensing_cl_at_l(l, cl_lensed.data());

      output_one_line_of_cl(out_lensed, l, cl_lensed.data(), spectra_module_->ct_size_);
    }

    if (perturbations_module_->md_size_ > 1) {
      for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
        if (l <= spectra_module_->l_max_[index_md]) {
          output_one_line_of_cl(out_md[index_md],
                                l,
                                cl.by_mode[index_md].data(),
                                spectra_module_->ct_size_);
        }
      }
    }

    for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
      if ((perturbations_module_->ic_size_[index_md] > 1) &&
          (l <= spectra_module_->l_max_[index_md])) {
        for (int index_ic1_ic2 = 0; index_ic1_ic2 < spectra_module_->ic_ic_size_[index_md];
             index_ic1_ic2++) {
          if (spectra_module_->is_non_zero_[index_md][index_ic1_ic2]) {
            output_one_line_of_cl(out_md_ic[index_md][index_ic1_ic2],
                                  l,
                                  &(cl.by_ic[index_md][index_ic1_ic2 * spectra_module_->ct_size_]),
                                  spectra_module_->ct_size_);
          }
        }
      }
    }
  }

  /** - finally, close files */

  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    if (perturbations_module_->ic_size_[index_md] > 1) {
      for (int index_ic1_ic2 = 0; index_ic1_ic2 < spectra_module_->ic_ic_size_[index_md];
           index_ic1_ic2++) {
        if (spectra_module_->is_non_zero_[index_md][index_ic1_ic2]) {
          fclose(out_md_ic[index_md][index_ic1_ic2]);
        }
      }
    }
  }
  if (perturbations_module_->md_size_ > 1) {
    for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
      fclose(out_md[index_md]);
    }
  }
  fclose(out);
  if (ple->has_lensed_cls && out_lensed != nullptr) {
    fclose(out_lensed);
  }
}

/**
 * This routines writes the output in files for Fourier matter power spectra P(k)'s
 * (linear or non-linear)
 *
 * @param pk_output Input: pk_linear or pk_nonlinear
 */

void OutputModule::output_pk(enum pk_outputs pk_output) {
  /** Summary: */

  /** - define local variables */

  std::string file_name;
  bool do_ic = false;

  /** - preliminary: check whether we need to output the decomposition into contributions from each initial condition */

  if ((pk_output == pk_linear) && (nonlinear_module_->ic_size_ > 1)) {
    do_ic = true;
  }

  /** - allocate arrays to store the P(k) */

  std::vector<double> ln_pk(nonlinear_module_->k_size_);

  std::vector<double> ln_pk_ic;
  std::vector<FILE*> out_pk_ic;

  if (do_ic) {
    ln_pk_ic.resize(nonlinear_module_->k_size_ * nonlinear_module_->ic_ic_size_);

    /** - allocate pointer to output files */

    out_pk_ic.resize(nonlinear_module_->ic_ic_size_, nullptr);
  }

  /** - loop over pk type (_cb, _m) */

  for (int index_pk = 0; index_pk < nonlinear_module_->pk_size_; index_pk++) {
    std::string type_suffix;
    if ((nonlinear_module_->has_pk_m_) && (index_pk == nonlinear_module_->index_pk_m_)) {
      if (pk_output == pk_linear) {
        type_suffix = "pk";
      }
      else {
        type_suffix = "pk_nl";
      }
    }
    if ((nonlinear_module_->has_pk_cb_) && (index_pk == nonlinear_module_->index_pk_cb_)) {
      if (pk_output == pk_linear) {
        type_suffix = "pk_cb";
      }
      else {
        type_suffix = "pk_cb_nl";
      }
    }

    /** - loop over z */

    for (int index_z = 0; index_z < pop->z_pk_num; index_z++) {
      /** - first, check that requested redshift z_pk is consistent */

      class_test((pop->z_pk[index_z] > ppt->z_max_pk),
                 "P(k,z) computed up to z=%f but requested at z=%f. Must increase z_max_pk in "
                 "precision file.",
                 ppt->z_max_pk,
                 pop->z_pk[index_z]);

      std::string redshift_suffix;
      if (pop->z_pk_num != 1) {
        redshift_suffix = "z" + std::to_string(index_z + 1) + "_";
      }

      /** - second, open only the relevant files and write a header in each of them */

      file_name = pop->root + redshift_suffix + type_suffix + ".dat";

      FILE* out_pk;
      output_open_pk_file(&out_pk, file_name, "", pop->z_pk[index_z]);

      if (do_ic) {
        std::string first_line;
        for (int index_ic1 = 0; index_ic1 < nonlinear_module_->ic_size_; index_ic1++) {
          for (int index_ic2 = index_ic1; index_ic2 < nonlinear_module_->ic_size_; index_ic2++) {
            const IcPairName pair =
                ic_pair_name(perturbations_module_->index_md_scalars_, index_ic1, index_ic2);
            file_name  = pop->root + redshift_suffix + type_suffix + "_" + pair.suffix + ".dat";
            first_line = "for " + pair.title + " mode ";

            int index_ic1_ic2 =
                index_symmetric_matrix(index_ic1, index_ic2, nonlinear_module_->ic_size_);

            if (nonlinear_module_->is_non_zero_[index_ic1_ic2]) {
              output_open_pk_file(&(out_pk_ic[index_ic1_ic2]),
                                  file_name,
                                  first_line.c_str(),
                                  pop->z_pk[index_z]);
            }
          }
        }
      }

      /** - third, compute P(k) for each k */

      nonlinear_module_->nonlinear_pk_at_z(logarithmic,
                                           pk_output,
                                           pop->z_pk[index_z],
                                           index_pk,
                                           ln_pk.data(),
                                           ln_pk_ic.data());

      /** - fourth, write in files */

      for (int index_k = 0; index_k < nonlinear_module_->k_size_; index_k++) {
        output_one_line_of_pk(out_pk,
                              exp(nonlinear_module_->ln_k_[index_k]) / pba->h,
                              exp(ln_pk[index_k]) * pow(pba->h, 3));

        if (do_ic) {
          for (int index_ic1_ic2 = 0; index_ic1_ic2 < nonlinear_module_->ic_ic_size_;
               index_ic1_ic2++) {
            if (nonlinear_module_->is_non_zero_[index_ic1_ic2]) {
              output_one_line_of_pk(out_pk_ic[index_ic1_ic2],
                                    exp(nonlinear_module_->ln_k_[index_k]) / pba->h,
                                    exp(ln_pk_ic[index_k * nonlinear_module_->ic_ic_size_ +
                                                 index_ic1_ic2]) *
                                        pow(pba->h, 3));
            }
          }
        }
      } /* end loop over k */

      /** - fifth, close files */

      fclose(out_pk);

      if (do_ic) {
        for (int index_ic1_ic2 = 0; index_ic1_ic2 < nonlinear_module_->ic_ic_size_;
             index_ic1_ic2++) {
          if (nonlinear_module_->is_non_zero_[index_ic1_ic2]) {
            fclose(out_pk_ic[index_ic1_ic2]);
          }
        }
      }

    } /* end loop over index_z */

  } /* end loop over index_pk */
}

/**
 * This routines writes the output in files for matter transfer functions \f$ T_i(k)\f$'s.
 *
 */

void OutputModule::output_tk() {
  /** Summary: */

  /** - define local variables */
  std::string first_line;
  std::string ic_suffix;

  int index_md = perturbations_module_->index_md_scalars_;

  if (pop->output_format == file_format::camb_format) {
    int n_ncdm_family = 0;
    for (const auto& [name, sp] : all_species_) {
      if (dynamic_cast<NCDMBaseSpecies*>(sp.get()) || dynamic_cast<DNCDM_DR_Species*>(sp.get())) {
        ++n_ncdm_family;
      }
    }
    class_test(n_ncdm_family > 1,
               "you wish to output the transfer functions in CMBFAST/CAMB format but you have more "
               "than one non-cold dark matter (ncdm) species. The two are not compatible (since "
               "CMBFAST/CAMB only have one ncdm species): switch to CLASS output format or keep "
               "only on ncdm species");

    class_test(ppt->has_velocity_transfers,
               "you wish to output the transfer functions in CMBFAST/CAMB format, but you "
               "requested velocity transfer functions. The two are not compatible (since "
               "CMBFAST/CAMB do not compute velocity transfer functions): switch to CLASS output "
               "format, or ask only for density transfer function");
  }

  for (int index_z = 0; index_z < pop->z_pk_num; index_z++) {
    double z = pop->z_pk[index_z];

    /** - first, check that requested redshift z_pk is consistent */

    class_test((pop->z_pk[index_z] > ppt->z_max_pk),
               "T_i(k,z) computed up to z=%f but requested at z=%f. Must increase z_max_pk in "
               "precision file.",
               ppt->z_max_pk,
               pop->z_pk[index_z]);

    std::string redshift_suffix;
    if (pop->z_pk_num != 1) {
      redshift_suffix = "z" + std::to_string(index_z + 1) + "_";
    }

    /** - second, open only the relevant files, and write a heading in each of them */

    const std::vector<OutputTable> tables =
        perturbations_module_->GetTransferTables(pop->output_format, pop->z_pk[index_z]);

    for (int index_ic = 0; index_ic < perturbations_module_->ic_size_[index_md]; index_ic++) {
      perturbations_module_->perturb_output_firstline_and_ic_suffix(index_ic,
                                                                    first_line,
                                                                    ic_suffix);

      std::string file_name;
      if ((ppt->has_ad) && (perturbations_module_->ic_size_[index_md] == 1)) {
        file_name = pop->root + redshift_suffix + "tk.dat";
      }
      else {
        file_name = pop->root + redshift_suffix + "tk_" + ic_suffix + ".dat";
      }

      FILE* tkfile;
      class_open(tkfile, file_name.c_str(), "w");

      if (pop->write_header) {
        if (pop->output_format == file_format::class_format) {
          fprintf(tkfile,
                  "# Transfer functions T_i(k) %sat redshift z=%g\n",
                  first_line.c_str(),
                  z);
          fprintf(tkfile,
                  "# for k=%g to %g h/Mpc,\n",
                  perturbations_module_->k_[index_md][0] / pba->h,
                  perturbations_module_
                          ->k_[index_md][perturbations_module_->k_size_[index_md] - 1] /
                      pba->h);
          fprintf(tkfile,
                  "# number of wavenumbers equal to %d\n",
                  perturbations_module_->k_size_[index_md]);
          if (ppt->has_density_transfers) {
            fprintf(tkfile,
                    "# d_i   stands for (delta rho_i/rho_i)(k,z) with above normalization \n");
            fprintf(tkfile,
                    "# d_tot stands for (delta rho_tot/rho_tot)(k,z) with rho_Lambda NOT included "
                    "in rho_tot\n");
            fprintf(tkfile,
                    "# (note that this differs from the transfer function output from "
                    "CAMB/CMBFAST, which gives the same\n");
            fprintf(tkfile,
                    "#  quantities divided by -k^2 with k in Mpc^-1; use format=camb to match "
                    "CAMB)\n");
          }
          if (ppt->has_velocity_transfers) {
            fprintf(tkfile, "# t_i   stands for theta_i(k,z) with above normalization \n");
            fprintf(tkfile,
                    "# t_tot stands for (sum_i [rho_i+p_i] theta_i)/(sum_i [rho_i+p_i]))(k,z)\n");
          }
          fprintf(tkfile, "#\n");
        }
        else if (pop->output_format == file_format::camb_format) {
          fprintf(tkfile,
                  "# Rescaled matter transfer functions [-T_i(k)/k^2] %sat redshift z=%g\n",
                  first_line.c_str(),
                  z);
          fprintf(tkfile,
                  "# for k=%g to %g h/Mpc,\n",
                  perturbations_module_->k_[index_md][0] / pba->h,
                  perturbations_module_
                          ->k_[index_md][perturbations_module_->k_size_[index_md] - 1] /
                      pba->h);
          fprintf(tkfile,
                  "# number of wavenumbers equal to %d\n",
                  perturbations_module_->k_size_[index_md]);
          fprintf(tkfile,
                  "# T_i   stands for (delta rho_i/rho_i)(k,z) with above normalization \n");
          fprintf(tkfile,
                  "# The rescaling factor [-1/k^2] with k in 1/Mpc is here to match the "
                  "CMBFAST/CAMB output convention\n");
          fprintf(tkfile, "#\n");
          fprintf(tkfile, "#");
          fprintf(tkfile, "\n");
        }
      }

      output_print_table(tkfile, tables[index_ic]);

      /** - free memory and close files */
      fclose(tkfile);
    }
  }
}

void OutputModule::output_vector_tk() {
  const int index_md = perturbations_module_->index_md_vectors_;
  const int ic_size  = perturbations_module_->ic_size_[index_md];

  for (int index_z = 0; index_z < pop->z_pk_num; index_z++) {
    const double z = pop->z_pk[index_z];
    class_test(z > ppt->z_max_pk,
               "T_i(k,z) computed up to z=%f but requested at z=%f. Must increase z_max_pk in "
               "precision file.",
               ppt->z_max_pk,
               z);
    const std::string redshift_suffix = (pop->z_pk_num != 1)
                                            ? "z" + std::to_string(index_z + 1) + "_"
                                            : "";

    const std::vector<OutputTable> tables = perturbations_module_->GetVectorTransferTables(z);

    for (int index_ic = 0; index_ic < ic_size; index_ic++) {
      std::string first_line;
      std::string ic_suffix;
      perturbations_module_->perturb_output_firstline_and_ic_suffix(index_ic,
                                                                    first_line,
                                                                    ic_suffix,
                                                                    index_md);
      const std::string file_name = pop->root + redshift_suffix +
                                    ((ic_size == 1) ? "tk_v.dat" : "tk_v_" + ic_suffix + ".dat");
      FILE* tkfile;
      class_open(tkfile, file_name.c_str(), "w");
      if (pop->write_header) {
        fprintf(tkfile,
                "# Transfer functions T_i(k) %sat redshift z=%g for vector modes\n",
                first_line.c_str(),
                z);
        fprintf(tkfile,
                "# for k=%g to %g h/Mpc,\n",
                perturbations_module_->k_[index_md][0] / pba->h,
                perturbations_module_->k_[index_md][perturbations_module_->k_size_[index_md] - 1] /
                    pba->h);
        fprintf(tkfile,
                "# number of wavenumbers equal to %d\n",
                perturbations_module_->k_size_[index_md]);
        fprintf(tkfile,
                "# t_i stands for v^(1)_i(k,z), in the frame of the gauge, and is dimensionless\n");
        fprintf(tkfile, "#\n");
      }
      output_print_table(tkfile, tables[index_ic]);
      fclose(tkfile);
    }
  }
}

void OutputModule::output_background() {
  std::string file_name;
  const OutputTable table = background_module_->GetOutputTable();

  file_name = pop->root + "background.dat";
  FILE* backfile;
  class_open(backfile, file_name.c_str(), "w");

  if (pop->write_header) {
    fprintf(backfile, "# Table of selected background quantities\n");
    fprintf(backfile,
            "# All densities are multiplied by (8piG/3) (below, shortcut notation (.) for this "
            "factor) \n");
    fprintf(backfile, "# Densities are in units [Mpc^-2] while all distances are in [Mpc]. \n");
    // The species' own notes on their columns (the scalar field's units of phi and V).
    for (const auto& note : table.notes()) {
      std::istringstream lines(note);
      std::string line;
      while (std::getline(lines, line)) {
        fprintf(backfile, "# %s\n", line.c_str());
      }
    }
  }

  output_print_table(backfile, table);

  fclose(backfile);
}

void OutputModule::output_thermodynamics() {
  std::string file_name;
  const OutputTable table = thermodynamics_module_->GetOutputTable();

  file_name = pop->root + "thermodynamics.dat";
  FILE* thermofile;
  class_open(thermofile, file_name.c_str(), "w");

  if (pop->write_header) {
    fprintf(thermofile, "# Table of selected thermodynamics quantities\n");
    fprintf(thermofile, "# The following notation is used in column titles:\n");
    fprintf(thermofile, "#         x_e = electron ionization fraction\n");
    fprintf(thermofile, "#      -kappa = optical depth\n");
    fprintf(thermofile,
            "#      kappa' = Thomson scattering rate, prime denotes conformal time derivatives\n");
    fprintf(thermofile, "#           g = kappa' e^-kappa = visibility function \n");
    fprintf(thermofile, "#          Tb = baryon temperature \n");
    fprintf(thermofile, "#         w_b = baryon equation of state parameter \n");
    fprintf(thermofile, "#       c_b^2 = baryon sound speed squared \n");
    fprintf(thermofile, "#       tau_d = baryon drag optical depth \n");
    if (pth->compute_damping_scale) {
      fprintf(thermofile, "#         r_d = approximate comoving value of photon damping scale \n");
    }
    if (all_species_.contains("IDM_DR_IDR") &&
        static_cast<IDM_DR_IDR_Species&>(*all_species_.at("IDM_DR_IDR")).has_idm_dr()) {
      fprintf(thermofile,
              "#  dmu_idm_dr = scattering rate of idr with idm_dr (i.e. idr opacity to idm_dr "
              "scattering) (units 1/Mpc)\n");
      fprintf(thermofile, "# ddmu_idm_dr = derivative of this rate\n");
      fprintf(thermofile,
              "#  tau_idm_dr = optical depth of idm_dr (due to interactions with idr) \n");
      fprintf(thermofile, "#     tau_idr = optical depth of idr (due to self-interactions) \n");
      fprintf(thermofile, "#    g_idm_dr = visibility function of idm_idr \n");
      fprintf(thermofile, "#  c_idm_dr^2 = interacting dark matter squared sound speed \n");
      fprintf(thermofile, "#    T_idm_dr = temperature of DM interacting with DR \n");
      fprintf(thermofile, "#     dmu_idr = idr self-interaction rate \n");
    }
  }

  output_print_table(thermofile, table);

  fclose(thermofile);
}

void OutputModule::output_bbn() {
  const OutputTable table     = thermodynamics_module_->GetBbnOutputTable();
  const std::string file_name = pop->root + "bbn.dat";
  FILE* bbnfile;
  class_open(bbnfile, file_name.c_str(), "w");

  if (pop->write_header) {
    fprintf(bbnfile, "# History of the solved BBN network ('YHe = network')\n");
    for (const auto& note : table.notes()) {
      std::istringstream lines(note);
      std::string line;
      while (std::getline(lines, line)) {
        fprintf(bbnfile, "# %s\n", line.c_str());
      }
    }
  }

  output_print_table(bbnfile, table);

  fclose(bbnfile);
}

void OutputModule::output_bbn_neutrinos() {
  const std::pair<OutputTable, const char*> tables[] =
      {{thermodynamics_module_->GetBbnNeutrinosOutputTable(), "bbn_neutrinos.dat"},
       {thermodynamics_module_->GetBbnNeutrinoSpectraOutputTable(), "bbn_neutrino_spectra.dat"}};
  for (const auto& [table, name] : tables) {
    const std::string file_name = pop->root + name;
    FILE* file;
    class_open(file, file_name.c_str(), "w");
    if (pop->write_header) {
      for (const auto& note : table.notes()) {
        fprintf(file, "# %s\n", note.c_str());
      }
    }
    output_print_table(file, table);
    fclose(file);
  }
}

void OutputModule::output_perturbations() {
  for (const auto& [requested, index_md] :
       {std::pair{ppt->has_scalars, perturbations_module_->index_md_scalars_},
        std::pair{ppt->has_vectors, perturbations_module_->index_md_vectors_},
        std::pair{ppt->has_tensors, perturbations_module_->index_md_tensors_}}) {
    if (!requested) {
      continue;
    }
    const std::string mode                = mode_name(index_md);
    const std::vector<OutputTable> tables = perturbations_module_->GetPerturbationTables(index_md);

    for (int index_ikout = 0; index_ikout < ppt->k_output_values_num; index_ikout++) {
      const int index_k =
          perturbations_module_
              ->index_k_output_values_[index_md * ppt->k_output_values_num + index_ikout];
      const std::string file_name = pop->root + "perturbations_k" + std::to_string(index_ikout) +
                                    "_" + mode[0] + ".dat";
      FILE* out;
      class_open(out, file_name.c_str(), "w");
      fprintf(out,
              "#%s perturbations for mode k = %.*e Mpc^(-1)\n",
              mode.c_str(),
              _OUTPUTPRECISION_,
              perturbations_module_->k_[index_md][index_k]);
      output_print_table(out, tables[index_ikout]);
      fclose(out);
    }
  }
}

void OutputModule::output_primordial() {
  std::string file_name;

  file_name = pop->root + "primordial_Pk.dat";

  const OutputTable table = primordial_module_->GetOutputTable();

  FILE* out;
  class_open(out, file_name.c_str(), "w");
  if (pop->write_header) {
    fprintf(out, "# Dimensionless primordial spectrum, equal to [k^3/2pi^2] P(k) \n");
  }

  output_print_table(out, table);

  fclose(out);
}

void OutputModule::output_print_table(FILE* out, const OutputTable& table) {
  int colnum = 1;
  fprintf(out, "#");
  for (const std::string& name : table.names()) {
    class_fprintf_columntitle(out, name.c_str(), true, colnum);
  }
  fprintf(out, "\n");
  std::vector<OutputColumn> columns;
  for (size_t index = 0; index < table.names().size(); ++index) {
    columns.push_back(table.column(index));
  }
  for (size_t row = 0; row < table.rows(); ++row) {
    fprintf(out, " ");
    for (const OutputColumn& column : columns) {
      class_fprintf_double(out, column[row], true);
    }
    fprintf(out, "\n");
  }
}

/**
 * This routine opens one file where some \f$ C_l\f$'s will be written, and writes
 * a heading with some general information concerning its content.
 *
 * @param clfile     Output: returned pointer to file pointer
 * @param filename   Input: name of the file
 * @param first_line Input: text describing the content (mode, initial condition..)
 * @param lmax       Input: last multipole in the file (the first one is assumed to be 2)
 */

void OutputModule::output_open_cl_file(FILE** clfile,
                                       const std::string& filename,
                                       const char* first_line,
                                       int lmax) {
  /** Summary */

  int colnum = 1;

  class_open(*clfile, filename.c_str(), "w");

  if (pop->write_header) {
    /** - First we deal with the entries that are dependent of format type */

    if (pop->output_format == file_format::class_format) {
      fprintf(*clfile, "# dimensionless %s\n", first_line);
    }
    if (pop->output_format == file_format::camb_format) {
      fprintf(*clfile, "# %s (units: [microK]^2)\n", first_line);
    }

    fprintf(*clfile, "# for l=2 to %d, i.e. number of multipoles equal to %d\n", lmax, lmax - 1);
    fprintf(*clfile, "#\n");

    if (pop->output_format == file_format::class_format) {
      fprintf(*clfile,
              "# -> if you prefer output in CAMB/HealPix/LensPix units/order, set 'format' to "
              "'camb' in input file\n");
    }

    fprintf(*clfile,
            "# -> if you don't want to see such a header, set 'headers' to 'no' in input file\n");

    if (spectra_module_->has_pp_) {
      if (pop->output_format == file_format::class_format) {
        fprintf(*clfile,
                "# -> for CMB lensing (phi), these are C_l^phi-phi for the lensing potential.\n");
      }
      if (pop->output_format == file_format::camb_format) {
        fprintf(*clfile, "# -> for CMB lensing (d), these are C_l^dd for the deflection field.\n");
      }
    }

    if (spectra_module_->has_ll_) {
      fprintf(*clfile,
              "# -> for galaxy lensing (lens[i]), these are C_l^phi-phi for the lensing "
              "potential.\n");
    }

    if (spectra_module_->has_pp_ || spectra_module_->has_ll_) {
      fprintf(*clfile, "#    Remember the conversion factors:\n");
      fprintf(*clfile, "#    C_l^dd (deflection) = l(l+1) C_l^phi-phi\n");
      fprintf(*clfile, "#    C_l^gg (shear/convergence) = 1/4 (l(l+1))^2 C_l^phi-phi\n");
    }

    fprintf(*clfile, "#\n");

    fprintf(*clfile, "# 1:l ");
    if (pop->output_format == file_format::class_format) {
      class_fprintf_columntitle(*clfile, "TT", spectra_module_->has_tt_, colnum);
      class_fprintf_columntitle(*clfile, "EE", spectra_module_->has_ee_, colnum);
      class_fprintf_columntitle(*clfile, "TE", spectra_module_->has_te_, colnum);
      class_fprintf_columntitle(*clfile, "BB", spectra_module_->has_bb_, colnum);
      class_fprintf_columntitle(*clfile, "phiphi", spectra_module_->has_pp_, colnum);
      class_fprintf_columntitle(*clfile, "TPhi", spectra_module_->has_tp_, colnum);
      class_fprintf_columntitle(*clfile, "Ephi", spectra_module_->has_ep_, colnum);
    }
    else if (pop->output_format == file_format::camb_format) {
      class_fprintf_columntitle(*clfile, "TT", spectra_module_->has_tt_, colnum);
      class_fprintf_columntitle(*clfile, "EE", spectra_module_->has_ee_, colnum);
      class_fprintf_columntitle(*clfile, "BB", spectra_module_->has_bb_, colnum);
      class_fprintf_columntitle(*clfile, "TE", spectra_module_->has_te_, colnum);
      class_fprintf_columntitle(*clfile, "dd", spectra_module_->has_pp_, colnum);
      class_fprintf_columntitle(*clfile, "dT", spectra_module_->has_tp_, colnum);
      class_fprintf_columntitle(*clfile, "dE", spectra_module_->has_ep_, colnum);
    }

    /** - Next deal with entries that are independent of format type */

    for (const std::string& name : spectra_module_->binned_cl_names()) {
      class_fprintf_columntitle(*clfile, name.c_str(), true, colnum);
    }
    fprintf(*clfile, "\n");
  }
}

/**
 * This routine write one line with l and all \f$ C_l\f$'s for all types (TT, TE...)
 *
 * @param clfile  Input: file pointer
 * @param l       Input: multipole
 * @param cl      Input: \f$ C_l\f$'s for all types
 * @param ct_size Input: number of types
 */

void OutputModule::output_one_line_of_cl(FILE* clfile,
                                         double l,
                                         const double* cl, /* array with argument cl[index_ct] */
                                         int ct_size) {
  int index_ct;
  int index_ct_rest;
  double factor;

  factor = l * (l + 1) / 2. / _PI_;

  fprintf(clfile, " ");

  fprintf(clfile, "%4d ", static_cast<int>(l));

  if (pop->output_format == file_format::class_format) {
    for (index_ct = 0; index_ct < ct_size; index_ct++) {
      class_fprintf_double(clfile, factor * cl[index_ct], true);
    }
    fprintf(clfile, "\n");
  }

  if (pop->output_format == file_format::camb_format) {
    class_fprintf_double(clfile,
                         factor * pow(pba->T_cmb * 1.e6, 2) * cl[spectra_module_->index_ct_tt_],
                         spectra_module_->has_tt_);
    class_fprintf_double(clfile,
                         factor * pow(pba->T_cmb * 1.e6, 2) * cl[spectra_module_->index_ct_ee_],
                         spectra_module_->has_ee_);
    class_fprintf_double(clfile,
                         factor * pow(pba->T_cmb * 1.e6, 2) * cl[spectra_module_->index_ct_bb_],
                         spectra_module_->has_bb_);
    class_fprintf_double(clfile,
                         factor * pow(pba->T_cmb * 1.e6, 2) * cl[spectra_module_->index_ct_te_],
                         spectra_module_->has_te_);
    class_fprintf_double(clfile,
                         l * (l + 1) * factor * cl[spectra_module_->index_ct_pp_],
                         spectra_module_->has_pp_);
    class_fprintf_double(clfile,
                         sqrt(l * (l + 1)) * factor * pba->T_cmb * 1.e6 *
                             cl[spectra_module_->index_ct_tp_],
                         spectra_module_->has_tp_);
    class_fprintf_double(clfile,
                         sqrt(l * (l + 1)) * factor * pba->T_cmb * 1.e6 *
                             cl[spectra_module_->index_ct_ep_],
                         spectra_module_->has_ep_);
    index_ct_rest = 0;
    if (spectra_module_->has_tt_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_ee_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_bb_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_te_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_pp_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_tp_) {
      index_ct_rest++;
    }
    if (spectra_module_->has_ep_) {
      index_ct_rest++;
    }
    /* Now print the remaining (if any) entries:*/
    for (index_ct = index_ct_rest; index_ct < ct_size; index_ct++) {
      class_fprintf_double(clfile, factor * cl[index_ct], true);
    }

    fprintf(clfile, "\n");
  }
}

/**
 * This routine opens one file where some P(k)'s will be written, and writes
 * a heading with some general information concerning its content.
 *
 * @param pkfile     Output: returned pointer to file pointer
 * @param filename   Input: name of the file
 * @param first_line Input: text describing the content (initial conditions, ...)
 * @param z          Input: redshift of the output
 */

void OutputModule::output_open_pk_file(FILE** pkfile,
                                       const std::string& filename,
                                       const char* first_line,
                                       double z) {
  int colnum = 1;
  class_open(*pkfile, filename.c_str(), "w");

  if (pop->write_header) {
    fprintf(*pkfile, "# Matter power spectrum P(k) %sat redshift z=%g\n", first_line, z);
    fprintf(*pkfile,
            "# for k=%g to %g h/Mpc,\n",
            exp(nonlinear_module_->ln_k_[0]) / pba->h,
            exp(nonlinear_module_->ln_k_[nonlinear_module_->k_size_ - 1]) / pba->h);
    fprintf(*pkfile, "# number of wavenumbers equal to %d\n", nonlinear_module_->k_size_);

    fprintf(*pkfile, "#");
    class_fprintf_columntitle(*pkfile, "k (h/Mpc)", true, colnum);
    class_fprintf_columntitle(*pkfile, "P (Mpc/h)^3", true, colnum);

    fprintf(*pkfile, "\n");
  }
}

/**
 * This routine writes one line with k and P(k)
 *
 * @param pkfile  Input: file pointer
 * @param one_k   Input: wavenumber
 * @param one_pk  Input: matter power spectrum
 */

void OutputModule::output_one_line_of_pk(FILE* pkfile, double one_k, double one_pk) {
  fprintf(pkfile, " ");
  class_fprintf_double(pkfile, one_k, true);
  class_fprintf_double(pkfile, one_pk, true);
  fprintf(pkfile, "\n");
}
