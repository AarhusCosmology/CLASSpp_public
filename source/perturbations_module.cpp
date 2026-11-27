/** @file perturbations_module.cpp
 * Evolves cosmological perturbations and constructs the source functions used
 * by later modules during the lifetime of a PerturbationsModule instance.
 */

#include "perturbations_module.h"

#include <algorithm>
#include <cassert>
#include <iterator>
#include <optional>

#include "../species/baryons.h"
#include "../species/cdm.h"
#include "../species/dcdm.h"
#include "../species/dcdm_dr_species.h"
#include "../species/dncdm_dr_species.h"
#include "../species/dncdm_species.h"
#include "../species/fluid.h"
#include "../species/idm_dr_idr_species.h"
#include "../species/modified_gravity.h"
#include "../species/ncdm_species.h"
#include "../species/photons.h"
#include "../species/photons_optimal.h"
#include "../species/ppf_fluid.h"
#include "../species/scalar_field.h"
#include "../species/ultra_relativistic.h"
#include "asymptotic_extrapolation.h"
#include "background_module.h"
#include "bisection.h"
#include "evolver_erk.h"
#include "thermodynamics_module.h"
#include "thread_pool.h"

PerturbationsModule::PerturbationsModule(InputModulePtr input_module,
                                         BackgroundModulePtr background_module,
                                         ThermodynamicsModulePtr thermodynamics_module)
    : BaseModule(std::move(input_module)), background_module_(std::move(background_module)),
      thermodynamics_module_(std::move(thermodynamics_module)) {
  /* Wire ThermodynamicsModule and perturbs on all species (defaults are no-ops) */
  for (const auto& [name, sp] : all_species_) {
    sp->SetThermodynamicsModule(thermodynamics_module_.get());
    sp->SetPerturbs(ppt);
  }
  ResolveSpecies();
  perturb_init();
}

void PerturbationsModule::ResolveSpecies() {
  if (const auto* p = all_species_.find("IDM_DR_IDR")) {
    resolved_.idm_dr_idr       = static_cast<const IDM_DR_IDR_Species*>(p->get());
    resolved_.idm_dr_idr_index = all_species_.index_of("IDM_DR_IDR");
    resolved_.idr_nature       = resolved_.idm_dr_idr->idr().idr_nature();
  }

  /* Every massless species built on UltraRelativisticSpecies follows the module's ur
     approximations (ufa, rsa, the tensor hierarchy); their flags do not depend on
     which one it is. */
  for (const auto& [name, sp] : all_species_) {
    if (dynamic_cast<const UltraRelativisticSpecies*>(sp.get())) {
      resolved_.ur.push_back(sp.get());
    }
  }
  if (const auto* p = all_species_.find("Lambda")) {
    resolved_.lambda = p->get();
  }

  resolved_.cdm_index = all_species_.index_of("CDM");

  resolved_.photons = static_cast<const PhotonsSpecies*>(&all_species_.photons());

  if (const auto* p = all_species_.find("Fluid")) {
    if (auto* f = dynamic_cast<PpfFluid*>(p->get())) {
      resolved_.ppf_fluid = f;
    }
  }

  /* A species that modifies gravity replaces GR's scalar Einstein equations in
     perturb_einstein. PPF closes those equations too, relative to GR. */
  resolved_.gravity = FindModifiedGravity(all_species_);
  class_test_severe(resolved_.gravity && resolved_.ppf_fluid,
                    "the PPF dark-energy fluid assumes General Relativity; it cannot be "
                    "combined with a species that modifies gravity (set use_ppf = no)");
}

PerturbationsModule::~PerturbationsModule() = default;

/**
 * Source function \f$ S^{X} (k, \tau) \f$ at a given conformal time tau.
 *
 * Evaluate source functions at given conformal time tau by reading
 * the pre-computed table and interpolating.
 *
 * @param index_md   Input: index of requested mode
 * @param index_ic   Input: index of requested initial condition
 * @param index_tp   Input: index of requested source function type
 * @param tau        Input: any value of conformal time
 * @param psource    Output: vector (already allocated) of source function as a function of k
 * @return the error status
 */

void PerturbationsModule::perturb_sources_at_tau(
    int index_md, int index_ic, int index_tp, double tau, double* psource) const {
  /** Summary: */

  /** - define local variables */

  int last_index;
  double logtau;

  logtau = log(tau);

  /** - interpolate in pre-computed table contained in ppt */

  /** - linear interpolation at early times (z>z_max_pk), available,
        but actually never used by default version of CLASS */

  if ((logtau < ln_tau_[0]) || (ln_tau_size_ <= 1)) {
    array_interpolate_two_bis(tau_sampling_.data(),
                              1,
                              0,

                              sources_[index_md][index_ic * tp_size_[index_md] + index_tp].data(),
                              k_size_[index_md],
                              tau_size_,
                              tau,
                              psource,
                              k_size_[index_md]);
  }

  /** - more accurate spline interpolation at late times (z<z_max_pk),
        used in the calculation of output quantitites like transfer
        functions T(k,z) or power spectra P(k,z) */

  else {
    array_interpolate_spline(ln_tau_.data(),
                             ln_tau_size_,
                             late_sources_[index_md][index_ic * tp_size_[index_md] + index_tp],

                             ddlate_sources_[index_md][index_ic * tp_size_[index_md] + index_tp]
                                 .data(),
                             k_size_[index_md],
                             logtau,
                             &last_index,
                             psource,
                             k_size_[index_md]);
  }
}

/**
 * The source functions \f$ S^{X} (k, \tau) \f$ of the scalar mode at the conformal time tau
 * of redshift z, for every k, initial condition and type: tkfull[(index_k * ic_size +
 * index_ic) * tp_size + index_tp]. At z = 0 the stored table is read directly; at z > 0 it
 * is interpolated in the late-time sampling.
 *
 * @param z Input: redshift
 */

std::vector<double> PerturbationsModule::perturb_transfers_at_z(double z, int index_md) const {
  std::vector<double> tkfull;
  std::vector<double> pvecsources;

  double tau;

  if (k_size_[index_md] * ic_size_[index_md] * tp_size_[index_md] > 0) {
    tkfull.resize(k_size_[index_md] * ic_size_[index_md] * tp_size_[index_md]);
  }

  /* if z_pk = 0, no interpolation needed */

  if (z == 0.) {
    for (int index_k = 0; index_k < k_size_[index_md]; index_k++) {
      for (int index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
        for (int index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
          tkfull[(index_k * ic_size_[index_md] + index_ic) * tp_size_[index_md] + index_tp] =
              sources_[index_md][index_ic * tp_size_[index_md] + index_tp]
                      [(tau_size_ - 1) * k_size_[index_md] + index_k];
        }
      }
    }
  }

  /* if 0 <= z_pk <= z_max_pk, interpolation needed, */
  else {
    /* ln_tau_ is filled only when there is a late-time sampling to interpolate in. */
    class_test_severe(ln_tau_size_ <= 1,
                      "there is no late-time sampling to interpolate in at z=%g: the sources were "
                      "stored at z=0 only. Pass either a list of redshifts in 'z_pk' or one "
                      "non-zero value in 'z_max_pk'.",
                      z);

    /* check the time corresponding to the highest redshift requested in output plus one */
    background_module_->background_tau_of_z(z, &tau);

    class_test(log(tau) < ln_tau_[0],
               "Asking sources at a z bigger than z_max_pk, something probably went wrong\n");

    pvecsources.resize(k_size_[index_md]);

    /* perturb_sources_at_tau interpolates the source for every k in one call,
       so it belongs outside the k loop. With it inside, the routine did
       k_size*tp_size*ic_size full-array interpolations and discarded all but one
       value from each -- a factor of k_size (~600) of pure waste. Same
       interpolant read at the same points, so the output is unchanged. */
    for (int index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
      for (int index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
        perturb_sources_at_tau(index_md, index_ic, index_tp, tau, pvecsources.data());

        for (int index_k = 0; index_k < k_size_[index_md]; index_k++) {
          tkfull[(index_k * ic_size_[index_md] + index_ic) * tp_size_[index_md] + index_tp] =
              pvecsources[index_k];
        }
      }
    }
  }

  return tkfull;
}

/**
 * Same as perturb_transfers_at_z, but at a node of the late-time (ln_tau) sampling
 * rather than at an arbitrary redshift.
 *
 * Reading the stored table at a node is both exact and cheaper than
 * interpolating to the redshift that node corresponds to -- and it is the only
 * way to get the topmost node at all, since converting it to z and back lands
 * marginally outside the tabulation range and trips the guard there.
 *
 * @param index_tau Input: index in the late-time sampling, in [0, ln_tau_size_)
 */

std::vector<double> PerturbationsModule::perturb_transfers_at_index_tau(int index_tau,
                                                                        int index_md) const {
  std::vector<double> tkfull;

  /* late_sources_ is filled only when there is a late-time sampling to point
     into (perturb_indices_of_perturbs); with ln_tau_size_ == 1 its entries are
     still null, so the one-point case has to be refused rather than indexed.
     That case carries no node anyway: z=0 is reached through
     GetTransferTables(format, 0.), which reads sources_ directly. */
  class_test_severe(ln_tau_size_ <= 1,
                    "there is no late-time sampling to index: the sources were stored at z=0 "
                    "only. Pass either a list of redshifts in 'z_pk' or one non-zero value in "
                    "'z_max_pk', or ask for the transfer functions at z=0.");

  class_test_severe((index_tau < 0) || (index_tau >= ln_tau_size_),
                    "index_tau=%d is outside the late-time sampling [0,%d)",
                    index_tau,
                    ln_tau_size_);

  if (k_size_[index_md] * ic_size_[index_md] * tp_size_[index_md] > 0) {
    tkfull.resize(k_size_[index_md] * ic_size_[index_md] * tp_size_[index_md]);
  }

  for (int index_k = 0; index_k < k_size_[index_md]; index_k++) {
    for (int index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
      for (int index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
        tkfull[(index_k * ic_size_[index_md] + index_ic) * tp_size_[index_md] + index_tp] =
            late_sources_[index_md][index_ic * tp_size_[index_md] + index_tp]
                         [index_tau * k_size_[index_md] + index_k];
      }
    }
  }

  return tkfull;
}

/**
 * The 'mTk, vTk' tables: one per initial condition, one row per k, each column named where
 * its value is set. Shared by GetTransferTables and GetTransferTablesAtIndexTau, which
 * differ only in how they fill tkfull.
 *
 * @param output_format Input: output format (CLASS or CAMB)
 * @param tkfull        Input: T_i(k) for every k, initial condition and type
 */

std::vector<OutputTable> PerturbationsModule::TransferTables(file_format output_format,
                                                             const std::vector<double>& tkfull,
                                                             int index_md) const {
  std::vector<OutputTable> tables;
  tables.reserve(ic_size_[index_md]);

  for (int index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
    OutputTable& row = tables.emplace_back("transfer functions");
    row.ReserveRows(k_size_[index_md]);
    for (int index_k = 0; index_k < k_size_[index_md]; index_k++) {
      const double* tk = &(tkfull[(index_k * ic_size_[index_md] + index_ic) * tp_size_[index_md]]);
      const double k   = k_[index_md][index_k];

      row.Set("k (h/Mpc)", k / pba->h);

      if (_vectors_) {
        /* wTk: the metric perturbation and the velocities (vorticities), as class_public v3.4.0 */
        row.Set("V (metric)", tk[index_tp_V_]);
        row.Set("t_g", tk[index_tp_vector_theta_g_]);
        row.Set("t_b", tk[index_tp_vector_theta_b_]);
        if (index_tp_vector_theta_ur_ >= 0) {
          row.Set("t_ur", tk[index_tp_vector_theta_ur_]);
        }
      }
      else if (output_format == file_format::class_format) {
        if (ppt->has_density_transfers) {
          for (const auto& [name, sp] : all_species_) {
            sp->AddTransferOutput(row,
                                  tk,
                                  *this,
                                  output_format,
                                  BaseSpecies::TransferColumnSection::density);
          }
          /* d_m, the total *matter* contrast, is the one P(k) is built from, and is
             what turns a matter spectrum into a Weyl one. Written only when a
             request that defines it (mPk, non-linear corrections, number counts)
             set the source; same condition and same column position as
             class_public. */
          if (has_source_delta_m_) {
            row.Set("d_m", tk[index_tp_delta_m_]);
          }
          if (has_source_delta_tot_) {
            row.Set("d_tot", tk[index_tp_delta_tot_]);
          }
          if (has_source_phi_) {
            row.Set("phi", tk[index_tp_phi_]);
          }
          if (has_source_psi_) {
            row.Set("psi", tk[index_tp_psi_]);
          }
          if (has_source_phi_prime_) {
            row.Set("phi_prime", tk[index_tp_phi_prime_]);
          }
          if (has_source_h_) {
            row.Set("h", tk[index_tp_h_]);
          }
          if (has_source_h_prime_) {
            row.Set("h_prime", tk[index_tp_h_prime_]);
          }
          if (has_source_eta_) {
            row.Set("eta", tk[index_tp_eta_]);
          }
          if (has_source_eta_prime_) {
            row.Set("eta_prime", tk[index_tp_eta_prime_]);
          }
          if (has_source_H_T_Nb_prime_) {
            row.Set("H_T_Nb_prime", tk[index_tp_H_T_Nb_prime_]);
          }
          if (has_source_k2gamma_Nb_) {
            row.Set("k2gamma_Nb", tk[index_tp_k2gamma_Nb_]);
          }
        }
        if (ppt->has_velocity_transfers) {
          for (const auto& [name, sp] : all_species_) {
            sp->AddTransferOutput(row,
                                  tk,
                                  *this,
                                  output_format,
                                  BaseSpecies::TransferColumnSection::velocity);
          }
          if (has_source_theta_tot_) {
            row.Set("t_tot", tk[index_tp_theta_tot_]);
          }
        }
      }
      else if (output_format == file_format::camb_format) {
        /* rescale and reorder the matter transfer functions following the CMBFAST/CAMB convention */
        for (const auto& [name, sp] : all_species_) {
          sp->AddTransferOutput(row,
                                tk,
                                *this,
                                output_format,
                                BaseSpecies::TransferColumnSection::density);
        }
        row.Set("-T_tot/k2", has_source_delta_tot_ ? -tk[index_tp_delta_tot_] / (k * k) : 0.);
      }
      row.EndRow();
    }
  }
  return tables;
}

std::vector<OutputTable> PerturbationsModule::GetTransferTables(file_format output_format,
                                                                double z) const {
  return TransferTables(output_format,
                        perturb_transfers_at_z(z, index_md_scalars_),
                        index_md_scalars_);
}

std::vector<OutputTable> PerturbationsModule::GetTransferTablesAtIndexTau(file_format output_format,
                                                                          int index_tau) const {
  return TransferTables(output_format,
                        perturb_transfers_at_index_tau(index_tau, index_md_scalars_),
                        index_md_scalars_);
}

std::vector<OutputTable> PerturbationsModule::GetVectorTransferTables(double z) const {
  return TransferTables(file_format::class_format,
                        perturb_transfers_at_z(z, index_md_vectors_),
                        index_md_vectors_);
}

/**
 * Fill strings that will be used when writing the transfer functions
 * and the spectra in files (in the file names and in the comment at the beginning of each file).
 *
 * @param index_ic   Input: index of the initial condition
 * @param first_line Output: line of comment
 * @param ic_suffix  Output: suffix for the output file name
 * @return the error status
 *
 */

void PerturbationsModule::perturb_output_firstline_and_ic_suffix(int index_ic,
                                                                 std::string& first_line,
                                                                 std::string& ic_suffix,
                                                                 int index_md) const {
  first_line.clear();
  ic_suffix.clear();

  if (_vectors_) {
    if ((ppt->has_iso_v) && (index_ic == index_ic_iso_v_)) {
      ic_suffix  = "iso";
      first_line = "for the vector neutrino-photon isocurvature (ISO) mode (normalized to V=1) ";
    }
    if ((ppt->has_oct_v) && (index_ic == index_ic_oct_v_)) {
      ic_suffix  = "oct";
      first_line = "for the vector neutrino octupole (OCT) mode (normalized to V=1) ";
    }
    return;
  }

  if ((ppt->has_ad) && (index_ic == index_ic_ad_)) {
    ic_suffix  = "ad";
    first_line = "for adiabatic (AD) mode (normalized to initial curvature=1) ";
  }

  if ((ppt->has_bi) && (index_ic == index_ic_bi_)) {
    ic_suffix  = "bi";
    first_line = "for baryon isocurvature (BI) mode (normalized to initial entropy=1)";
  }

  if ((ppt->has_cdi) && (index_ic == index_ic_cdi_)) {
    ic_suffix  = "cdi";
    first_line = "for CDM isocurvature (CDI) mode (normalized to initial entropy=1)";
  }

  if ((ppt->has_nid) && (index_ic == index_ic_nid_)) {
    ic_suffix  = "nid";
    first_line = "for neutrino density isocurvature (NID) mode (normalized to initial entropy=1)";
  }

  if ((ppt->has_niv) && (index_ic == index_ic_niv_)) {
    ic_suffix  = "niv";
    first_line = "for neutrino velocity isocurvature (NIV) mode (normalized to initial entropy=1)";
  }
}

std::vector<OutputTable> PerturbationsModule::GetPerturbationTables(int index_md) const {
  class_test_severe(!ppt->has_perturbations,
                    "the perturbations at k_output_values are stored while the perturbations are "
                    "computed, and this run computes none. Add an output that needs them, such "
                    "as tCl or mPk.");
  // An absent mode has index -1, so the range is checked before the indices are compared.
  class_test_severe(index_md < 0 || index_md >= md_size_,
                    "index_md=%d is not a mode of this run",
                    index_md);
  const auto& per_ic = k_output_tables_[index_md];

  std::vector<OutputTable> tables;
  tables.reserve(ppt->k_output_values_num);
  for (int index_ikout = 0; index_ikout < ppt->k_output_values_num; index_ikout++) {
    OutputTable& table = tables.emplace_back(per_ic[0][index_ikout]);
    // The rows of the other initial conditions follow, as class_public writes them.
    for (size_t index_ic = 1; index_ic < per_ic.size(); index_ic++) {
      table.Append(per_ic[index_ic][index_ikout]);
    }
  }
  return tables;
}

std::vector<double> PerturbationsModule::GetScalarTransferK() const {
  class_test_severe(!ppt->has_density_transfers && !ppt->has_velocity_transfers,
                    "No transfer functions were computed. Add 'dTk' and/or 'vTk' to the list of "
                    "outputs.");
  class_test_severe(!ppt->has_scalars,
                    "get_transfer_and_k_and_z() returns the scalar transfer functions; add 's' "
                    "to 'modes'.");
  class_test_severe(ic_size_[index_md_scalars_] > 1,
                    "get_transfer_and_k_and_z() assumes adiabatic initial conditions: the grids it "
                    "returns have no axis to hold several of them.");
  return k_[index_md_scalars_];
}

std::vector<double> PerturbationsModule::GetLateTimeRedshifts() const {
  std::vector<double> z(ln_tau_size_);
  for (int index_tau = 0; index_tau < ln_tau_size_ - 1; index_tau++) {
    z[index_tau] = background_module_->GetZOfTau(exp(ln_tau_[index_tau]));
  }
  // The sampling ends today: say so exactly rather than to interpolation accuracy.
  if (ln_tau_size_ > 0) {
    z[ln_tau_size_ - 1] = 0.;
  }
  return z;
}

/**
 * Initialize the perturbs structure, and in particular the table of source functions.
 *
 * Main steps:
 *
 * - given the values of the flags describing which kind of
 *   perturbations should be considered (modes: scalar/vector/tensor,
 *   initial conditions, type of source functions needed...),
 *   initialize indices and wavenumber list
 *
 * - define the time sampling for the output source functions
 *
 * - for each mode (scalar/vector/tensor): initialize the indices of
 *   relevant perturbations, integrate the differential system,
 *   compute and store the source functions.
 *
 * @return the error status
 */

void PerturbationsModule::perturb_init() {
  /** Summary: */

  /** - define local variables */

  /* running index for modes */
  int index_md;
  /* running index for initial conditions */
  int index_ic;
  /* running index for wavenumbers */
  int index_k;
  /* running index for type of perturbation */
  int index_tp;
  /* background quantities */
  double w_fld_ini;
  double w_fld_0;
  double dw_over_da_fld;
  double integral_fld;

  /** - perform preliminary checks */

  if (!ppt->has_perturbations) {
    if (ppt->perturbations_verbose > 0) {
      printf("No sources requested. Perturbation module skipped.\n");
    }
    return;
  }
  if (ppt->perturbations_verbose > 0) {
    printf("Computing sources\n");
  }

  class_test((ppt->gauge == possible_gauges::synchronous) && (!all_species_.contains("CDM")) &&
                 (!all_species_.contains("CDM_SCF_Momentum")),
             "In the synchronous gauge, it is not self-consistent to assume no CDM: the later is "
             "used to define the initial timelike hypersurface. You can either add a negligible "
             "amount of CDM or switch to newtonian gauge");

  class_test((ppr->tight_coupling_approximation < static_cast<int>(tca_method::first_order_MB)) ||
                 (ppr->tight_coupling_approximation >
                  static_cast<int>(tca_method::compromise_CLASS)),
             "your tight_coupling_approximation is set to %d, out of range defined in "
             "perturbations.h",
             ppr->tight_coupling_approximation);

  class_test((ppr->radiation_streaming_approximation < static_cast<int>(rsa_method::rsa_null)) ||
                 (ppr->radiation_streaming_approximation > static_cast<int>(rsa_method::rsa_none)),
             "your radiation_streaming_approximation is set to %d, out of range defined in "
             "perturbations.h",
             ppr->radiation_streaming_approximation);

  if (all_species_.contains("IDM_DR_IDR")) {
    class_test((ppr->idr_streaming_approximation <
                static_cast<int>(rsa_idr_method::rsa_idr_none)) ||
                   (ppr->idr_streaming_approximation >
                    static_cast<int>(rsa_idr_method::rsa_idr_MD)),
               "your idr_radiation_streaming_approximation is set to %d, out of range defined in "
               "perturbations.h",
               ppr->idr_streaming_approximation);
  }

  if (!resolved_.ur.empty()) {
    class_test((ppr->ur_fluid_approximation < static_cast<int>(ufa_method::ufa_mb)) ||
                   (ppr->ur_fluid_approximation > static_cast<int>(ufa_method::ufa_none)),
               "your ur_fluid_approximation is set to %d, out of range defined in perturbations.h",
               ppr->ur_fluid_approximation);
  }

  if (all_species_.has_ncdm()) {
    class_test((ppr->ncdm_fluid_approximation < static_cast<int>(ncdmfa_method::ncdmfa_mb)) ||
                   (ppr->ncdm_fluid_approximation > static_cast<int>(ncdmfa_method::ncdmfa_none)),
               "your ncdm_fluid_approximation is set to %d, out of range defined in "
               "perturbations.h",
               ppr->ncdm_fluid_approximation);

    if (ppt->has_nc_density) {
      if (ppt->perturbations_verbose > 0) {
        fprintf(stdout,
                " -> [WARNING:] You request the number count Cl's in presence of non-cold dark "
                "matter.\n    Like in all previous CLASS and CLASSgal versions, this will be "
                "inferred from the total matter density,\n    but it could make much more sense "
                "physically to compute it from the CDM+baryon density only.\n    To get the latter "
                "behavior you would just need to change one line in transfer.c:\n    search there "
                "for a comment starting with 'use here delta_cb'\n");
      }
    }
  }

  if (all_species_.contains("Fluid")) {
    /* check values of w_fld at initial time and today */
    background_module_->background_w_fld(0., &w_fld_ini, &dw_over_da_fld, &integral_fld);
    background_module_->background_w_fld(1., &w_fld_0, &dw_over_da_fld, &integral_fld);

    class_test(w_fld_ini >= 0.,
               "The fluid is meant to be negligible at early time, and unimportant for defining "
               "the initial conditions of other species. You are using parameters for which this "
               "assumption may break down, since at early times you have w_fld(a--->0) = %e >= 0",
               w_fld_ini);

    if (!ppf_fluid()) {  // a non-PPF fluid is present (single-fluid: count && !ppf)
      class_test(static_cast<const FluidSpecies&>(*all_species_.at("Fluid")).ReachesPhantomDivide(),
                 "w crosses -1 between the infinite past and today, and this would lead to "
                 "divergent perturbation equations for the fluid perturbations. Try to switch to "
                 "PPF scheme: use_ppf = yes");

      /* the next check is meaningful at least for w(a) = w0 + wa*(1-a/a0); for general formulas and with use_ppf=no, you may prefer to comment it out... */
      class_test((w_fld_0 == -1.) && (dw_over_da_fld == 0.),
                 "Your choice of a fluid with (w0,wa)=(-1,0) is not valid due to instabilities in "
                 "the unphysical perturbations of such a fluid. Try instead with a plain "
                 "cosmological constant or with PPF scheme: use_ppf = yes");
    }
  }

  /* What a species' perturbations are not coded for, it says. */
  const bool isocurvature = ppt->has_cdi || ppt->has_bi || ppt->has_nid || ppt->has_niv;
  for (const auto& sp : all_species_) {
    class_test_severe((ppt->gauge == possible_gauges::newtonian) && !sp->SupportsNewtonianGauge(),
                      "%s is implemented in synchronous gauge only; use gauge = synchronous",
                      sp->name().c_str());
    class_test_severe(isocurvature && !sp->SupportsIsocurvatureInitialConditions(),
                      "only adiabatic initial conditions are coded in presence of %s",
                      sp->name().c_str());
  }

  bool has_dncdm_dr = false;
  /* An explicit l_max_dr_col must stay within both hierarchies of every decaying ncdm,
     whose l_max are per species since #137 (the default -1 follows them by itself). */
  for (const auto& sp : all_species_) {
    if (const auto* d = dynamic_cast<const DNCDM_DR_Species*>(sp.get())) {
      has_dncdm_dr = true;
      if (ppr->l_max_dr_col >= 0) {
        class_test(ppr->l_max_dr_col > d->dr().LMax(ppr),
                   "l_max_dr_col = %d exceeds the l_max = %d of the decay radiation of '%s' "
                   "(l_max_dr or %s.l_max_dr). Change your input accordingly.",
                   ppr->l_max_dr_col,
                   d->dr().LMax(ppr),
                   d->dncdm().name().c_str(),
                   d->dncdm().name().c_str());
        class_test(ppr->l_max_dr_col > d->dncdm().LMax(ppr),
                   "l_max_dr_col = %d exceeds the l_max = %d of '%s' (l_max_ncdm or %s.l_max). "
                   "Change your input accordingly.",
                   ppr->l_max_dr_col,
                   d->dncdm().LMax(ppr),
                   d->dncdm().name().c_str(),
                   d->dncdm().name().c_str());
      }
    }
  }

  if (ppt->has_vectors) {
    /* As for tensors: one module-owned hierarchy for ur, and ncdm in the massless approximation;
       with vector_method = exact each ncdm species evolves its own. Only these source V in
       vector modes (class_public's set). */
    evolve_vector_ur_   = false;
    evolve_vector_ncdm_ = false;
    switch (ppt->vector_method) {
      case vm_massless_approximation:
        evolve_vector_ur_ = !resolved_.ur.empty() || all_species_.has_ncdm();
        break;
      case vm_exact:
        evolve_vector_ur_ = !resolved_.ur.empty();
        if (all_species_.has_ncdm()) {
          class_test(has_dncdm_dr, "Cannot evolve vector modes with decaying NCDM species.");
          evolve_vector_ncdm_ = true;
        }
        break;
    }
  }

  if ((ppt->has_niv) && (ppt->perturbations_verbose > 0)) {
    printf(
        "Warning: the niv initial conditions in CLASS (and also in CAMB) should still be "
        "double-checked: if you want to do it and send feedback, you are welcome!\n");
  }

  if (ppt->has_tensors) {
    evolve_tensor_ur_   = false;
    evolve_tensor_ncdm_ = false;

    switch (ppt->tensor_method) {
      case tm_photons_only:
        break;

      case tm_massless_approximation:
        if (!resolved_.ur.empty() || all_species_.has_ncdm()) {
          evolve_tensor_ur_ = true;
        }
        break;

      case tm_exact:
        if (!resolved_.ur.empty()) {
          evolve_tensor_ur_ = true;
        }
        if (all_species_.has_ncdm()) {
          // The exact tensor-NCDM path only handles plain NCDMSpecies; the
          // decaying composite (DNCDM_DR_Species, a CompositeSpecies) would be
          // silently skipped by the tensor loops, so reject it up front.
          class_test(has_dncdm_dr, "Cannot evolve tensor modes with decaying NCDM species.");
          evolve_tensor_ncdm_ = true;
        }
        break;
    }
  }

  class_test((pba->h > _h_BIG_) || (pba->h < _h_SMALL_),
             "Your value of pba->h=%e is out of the bounds [%e , %e] and could cause a crash of "
             "the perturbation ODE integration. If you want to force this barrier, you may comment "
             "it out in perturbation.c",
             pba->h,
             _h_SMALL_,
             _h_BIG_);

  class_test((pba->Omega0_b * pba->h * pba->h < _omegab_SMALL_) ||
                 (pba->Omega0_b * pba->h * pba->h > _omegab_BIG_),
             "Your value of omega_b=%e is out of the bounds [%e , %e] and could cause a crash of "
             "the perturbation ODE integration. If you want to force this barrier, you may comment "
             "it out in perturbation.c",
             pba->Omega0_b * pba->h * pba->h,
             _omegab_SMALL_,
             _omegab_BIG_);

  /** - initialize all indices and lists in perturbs structure using perturb_indices_of_perturbs() */

  perturb_indices_of_perturbs();

  if (ppt->z_max_pk > thermodynamics_module_->z_rec_) {
    class_test(has_cmb_,
               "You requested a very high z_pk=%e, higher than z_rec=%e. This works very well when "
               "you don't ask for a calculation of the CMB source function(s). Remove any CMB from "
               "your output and try e.g. with 'output=mTk' or 'output=mTk,vTk'",
               ppt->z_max_pk,
               thermodynamics_module_->z_rec_);

    class_test(has_source_delta_m_,
               "You requested a very high z_pk=%e, higher than z_rec=%e. This works very well when "
               "you ask for transfer functions only, e.g. with 'output=mTk' or 'output=mTk,vTk'. "
               "But if you need the total matter (e.g. with 'mPk', 'dCl', etc.) there is an issue "
               "with the calculation of delta_m at very early times. By default, delta_m is a "
               "gauge-invariant variable (the density fluctuation in comoving gauge) and this "
               "quantity is hard to get accurately at very early times. The solution is to define "
               "delta_m as the density fluctuation in the current gauge, synchronous or newtonian. "
               "For the moment this must be done manually by commenting the line 'ppw->delta_m += "
               "3. "
               "*ppw->pvecback[background_module_->index_bg_a_]*ppw->pvecback[background_module_->"
               "index_bg_H_] * ppw->theta_m/k2;' in perturb_sources(). In the future there will be "
               "an option for doing it in an easier way.",
               ppt->z_max_pk,
               thermodynamics_module_->z_rec_);
  }

  /** - define the common time sampling for all sources using
      perturb_timesampling_for_sources() */

  perturb_timesampling_for_sources();

  /** - if we want to store perturbations for given k values, write titles and allocate storage */

  perturb_prepare_k_output();

  /** - create an array of workspaces in multi-thread case */

  /** - loop over modes (scalar, tensors, etc). For each mode: */
  Tools::TaskSystem task_system(pba->number_of_threads);
  std::vector<std::future<void>> future_output;

  for (index_md = 0; index_md < md_size_; index_md++) {
    if (ppt->perturbations_verbose > 1) {
      printf("Evolving mode %d/%d\n", index_md + 1, md_size_);
    }

    /** - --> (c) loop over initial conditions and wavenumbers; for each of them, evolve perturbations and compute source functions with perturb_solve() */

    for (index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
      if (ppt->perturbations_verbose > 1) {
        printf("Evolving ic %d/%d\n", index_ic + 1, ic_size_[index_md]);
        printf("evolving %d wavenumbers\n", k_size_[index_md]);
      }

      /* integrating backwards is slightly more optimal for parallel runs */
      for (index_k = k_size_[index_md] - 1; index_k >= 0; index_k--) {
        future_output.push_back(task_system.AsyncTask([this, index_md, index_ic, index_k]() {
          if (ppt->perturbations_verbose > 2) {
            printf("evolving mode k=%e /Mpc  (%d/%d)",
                   k_[index_md][index_k],
                   index_k + 1,
                   k_size_[index_md]);
            if (pba->sgnK != 0) {
              printf(" (for scalar modes, corresponds to nu=%e)",
                     sqrt(k_[index_md][index_k] * k_[index_md][index_k] + pba->K) /
                         sqrt(pba->sgnK * pba->K));
            }
            printf("\n");
          }
          struct perturb_workspace pw;
          perturb_workspace_init(index_md, &pw);
          perturb_solve(index_md, index_ic, index_k, &pw);
          return;
        }));

      } /* end of loop over wavenumbers */

    } /* end of loop over initial conditions */

  } /* end loop over modes */
  /** - spline the source array with respect to the time variable */

  for (std::future<void>& future : future_output) {
    future.get();
  }
  future_output.clear();

  if (ln_tau_size_ > 1) {
    for (index_md = 0; index_md < md_size_; index_md++) {
      for (index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
        for (index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
          future_output.push_back(task_system.AsyncTask([this, index_md, index_tp, index_ic]() {
            {
              array_spline_table_lines(ln_tau_.data(),
                                       ln_tau_size_,
                                       late_sources_[index_md]
                                                    [index_ic * tp_size_[index_md] + index_tp],
                                       k_size_[index_md],
                                       ddlate_sources_[index_md]
                                                      [index_ic * tp_size_[index_md] + index_tp]
                                                          .data(),
                                       _SPLINE_EST_DERIV_);
            }
            return;
          }));
        }

      } /* end of loop over initial condition */

    } /* end of loop over mode */

    for (std::future<void>& future : future_output) {
      future.get();
    }
  }
}

/**
 * Initialize all indices and allocate most arrays in perturbs structure.
 *
 * @return the error status
 */

void PerturbationsModule::perturb_indices_of_perturbs() {
  /** Summary: */

  /** - define local variables */

  int index_type;
  int index_md;
  int index_ic;
  int index_type_common;

  /** - count modes (scalar, vector, tensor) and assign corresponding indices */

  index_md = 0;
  class_define_index(index_md_scalars_, ppt->has_scalars, index_md, 1);
  class_define_index(index_md_vectors_, ppt->has_vectors, index_md, 1);
  class_define_index(index_md_tensors_, ppt->has_tensors, index_md, 1);
  md_size_ = index_md;

  class_test(index_md == 0, "you should have at least one out of {scalars, vectors, tensors} !!!");

  /** - allocate array of number of types for each mode, tp_size_[index_md] */

  tp_size_.resize(md_size_);

  /** - allocate array of number of initial conditions for each mode, ic_size_[index_md] */

  ic_size_.resize(md_size_);

  /** - allocate array of arrays of source functions for each mode, ppt->source[index_md] */

  sources_.resize(md_size_);
  late_sources_.resize(md_size_);
  ddlate_sources_.resize(md_size_);

  /** - initialization of all flags to false (will eventually be set to true later) */

  has_cmb_ = false;
  has_lss_ = false;

  has_source_t_            = false;
  has_source_p_            = false;
  has_source_delta_m_      = false;
  has_source_delta_cb_     = false;
  has_source_delta_tot_    = false;
  has_source_theta_m_      = false;
  has_source_theta_cb_     = false;
  has_source_theta_tot_    = false;
  has_source_phi_          = false;
  has_source_phi_prime_    = false;
  has_source_phi_plus_psi_ = false;
  has_source_psi_          = false;
  has_source_h_            = false;
  has_source_h_prime_      = false;
  has_source_eta_          = false;
  has_source_eta_prime_    = false;
  has_source_H_T_Nb_prime_ = false;
  has_source_k2gamma_Nb_   = false;

  /** - source flags and indices, for sources that all modes have in
      common (temperature, polarization, ...). For temperature, the
      term t2 is always non-zero, while other terms are non-zero only
      for scalars and vectors. For polarization, the term e is always
      non-zero, while the term b is only for vectors and tensors. */

  if (ppt->has_cl_cmb_temperature) {
    has_source_t_ = true;
    has_cmb_      = true;
  }

  if (ppt->has_cl_cmb_polarization) {
    has_source_p_ = true;
    has_cmb_      = true;
  }

  index_type = 0;
  class_define_index(index_tp_t2_, has_source_t_, index_type, 1);
  class_define_index(index_tp_p_, has_source_p_, index_type, 1);
  index_type_common = index_type;

  /* indices for perturbed recombination */

  class_define_index(index_tp_perturbed_recombination_delta_temp_,
                     ppt->has_perturbed_recombination,
                     index_type,
                     1);
  class_define_index(index_tp_perturbed_recombination_delta_chi_,
                     ppt->has_perturbed_recombination,
                     index_type,
                     1);

  /** - define k values with perturb_get_k_list() */

  perturb_get_k_list();

  /** - loop over modes. Initialize flags and indices which are specific to each mode. */

  for (index_md = 0; index_md < md_size_; index_md++) {
    /** - (a) scalars */

    if (_scalars_) {
      /** - --> source flags and indices, for sources that are specific to scalars */

      if ((ppt->has_cl_cmb_lensing_potential) || (ppt->has_cl_lensing_potential)) {
        has_lss_                 = true;
        has_source_phi_plus_psi_ = true;
      }

      if ((ppt->has_pk_matter) || (ppt->has_nl_corrections_based_on_delta_m)) {
        has_lss_            = true;
        has_source_delta_m_ = true;

        /* P_cb differs from P_m exactly when a warm-matter species is present
           (clusters in delta_m but not delta_cb): plain NCDM, but also warm
           composite children such as the dcdm_wdm daughter. */
        if (all_species_.has_warm_matter()) {
          has_source_delta_cb_ = true;
        }
      }

      if (ppt->has_density_transfers) {
        has_lss_              = true;
        has_source_delta_tot_ = true;
        // Thanks to the following lines, (phi,psi) are also stored as sources
        // (Obtained directly in newtonian gauge, infereed from (h,eta) in synchronous gauge).
        // If density transfer functions are requested in the (default) CLASS format,
        // (phi, psi) will be appended to the delta_i's in the final output.
        has_source_phi_ = true;
        has_source_psi_ = true;
      }

      if (ppt->has_velocity_transfers) {
        has_lss_              = true;
        has_source_theta_tot_ = true;
      }

      if (ppt->has_cl_number_count) {
        has_lss_ = true;
        if (ppt->has_nc_density) {
          has_source_delta_m_ = true;
        }
        if (ppt->has_nc_rsd) {
          has_source_theta_m_ = true;
          if (all_species_.has_warm_matter()) {
            /* we may not need theta_cb at all, rsd always defined for
               the total matter, but at least this is made
               available */
            has_source_theta_cb_ = true;
          }
        }

        if (ppt->has_nc_lens) {
          has_source_phi_plus_psi_ = true;
        }
        if (ppt->has_nc_gr) {
          has_source_phi_          = true;
          has_source_psi_          = true;
          has_source_phi_prime_    = true;
          has_source_phi_plus_psi_ = true;
        }
      }

      if (ppt->has_metricpotential_transfers) {
        if (ppt->gauge == possible_gauges::newtonian) {
          has_source_phi_       = true;
          has_source_psi_       = true;
          has_source_phi_prime_ = true;
        }
        if (ppt->gauge == possible_gauges::synchronous) {
          has_source_h_         = true;
          has_source_h_prime_   = true;
          has_source_eta_       = true;
          has_source_eta_prime_ = true;
        }
        has_source_H_T_Nb_prime_ = true;
        has_source_k2gamma_Nb_   = true;
      }

      if (ppt->has_Nbody_gauge_transfers) {
        if (ppt->gauge == possible_gauges::synchronous) {
          has_source_h_prime_   = true;
          has_source_eta_prime_ = true;
        }
        has_source_H_T_Nb_prime_ = true;
        /** gamma is not neccessary for converting output to Nbody gauge but is included anyway. */
        has_source_k2gamma_Nb_ = true;
      }

      /* Both routes above: the N-body-gauge sources take delta_rho_com from GR's Poisson
         equation and c_a^2 from p_tot', neither of which holds when gravity is modified. */
      class_test_severe(resolved_.gravity && has_source_H_T_Nb_prime_,
                        "N-body gauge sources (requested by 'Nbody gauge transfer functions' "
                        "or 'extra metric transfer functions') assume General Relativity; they "
                        "cannot be combined with a species that modifies gravity");

      index_type = index_type_common;
      class_define_index(index_tp_t0_, has_source_t_, index_type, 1);
      class_define_index(index_tp_t1_, has_source_t_, index_type, 1);
      class_define_index(index_tp_delta_m_, has_source_delta_m_, index_type, 1);
      class_define_index(index_tp_delta_cb_, has_source_delta_cb_, index_type, 1);
      class_define_index(index_tp_delta_tot_, has_source_delta_tot_, index_type, 1);
      class_define_index(index_tp_theta_m_, has_source_theta_m_, index_type, 1);
      class_define_index(index_tp_theta_cb_, has_source_theta_cb_, index_type, 1);
      class_define_index(index_tp_theta_tot_, has_source_theta_tot_, index_type, 1);
      // Per-species transfer sources register themselves here, between the
      // module-owned head (T/P, delta_m/cb/tot, theta_m/cb/tot) and the metric
      // tail. Replaces the old per-species index block + the SetSourceSlot
      // dynamic_cast loops (issue #309).
      const SourceRequestContext src_ctx{ppt->has_density_transfers,
                                         ppt->has_velocity_transfers,
                                         static_cast<int>(ppt->gauge)};
      // Record which species actually emit a transfer-source column: index_type
      // advances iff the species registered at least one. This flag (k-independent)
      // drives the per-pv source_species list and hence the per-sample FillSources
      // dispatch, so source-less species are never dispatched.
      species_emits_source_.assign(all_species_.size(), 0);
      {
        size_t isp = 0;
        for (const auto& sp : all_species_) {
          const int before = index_type;
          sp->RegisterTransferSourceIndices(index_type, src_ctx);
          species_emits_source_[isp] = (index_type > before) ? 1 : 0;
          ++isp;
        }
      }
      class_define_index(index_tp_phi_, has_source_phi_, index_type, 1);
      class_define_index(index_tp_phi_prime_, has_source_phi_prime_, index_type, 1);
      class_define_index(index_tp_phi_plus_psi_, has_source_phi_plus_psi_, index_type, 1);
      class_define_index(index_tp_psi_, has_source_psi_, index_type, 1);
      class_define_index(index_tp_h_, has_source_h_, index_type, 1);
      class_define_index(index_tp_h_prime_, has_source_h_prime_, index_type, 1);
      class_define_index(index_tp_eta_, has_source_eta_, index_type, 1);
      class_define_index(index_tp_eta_prime_, has_source_eta_prime_, index_type, 1);
      class_define_index(index_tp_H_T_Nb_prime_, has_source_H_T_Nb_prime_, index_type, 1);
      class_define_index(index_tp_k2gamma_Nb_, has_source_k2gamma_Nb_, index_type, 1);
      tp_size_[index_md] = index_type;

      class_test(index_type == 0,
                 "inconsistent input: you asked for scalars, so you should have at least one "
                 "non-zero scalar source type (temperature, polarization, lensing/gravitational "
                 "potential, ...). Please adjust your input.");

      /** - --> count scalar initial conditions (for scalars: ad, cdi, nid, niv; for tensors: only one) and assign corresponding indices */

      index_ic = 0;
      class_define_index(index_ic_ad_, ppt->has_ad, index_ic, 1);
      class_define_index(index_ic_bi_, ppt->has_bi, index_ic, 1);
      class_define_index(index_ic_cdi_, ppt->has_cdi, index_ic, 1);
      class_define_index(index_ic_nid_, ppt->has_nid, index_ic, 1);
      class_define_index(index_ic_niv_, ppt->has_niv, index_ic, 1);
      ic_size_[index_md] = index_ic;

      class_test(index_ic == 0,
                 "you should have at least one adiabatic or isocurvature initial condition...} "
                 "!!!");
    }

    /** - (b) vectors */

    if (_vectors_) {
      /** - --> source flags and indices, for sources that are specific to vectors */

      /* The j = 1 temperature term has its own index: the sources of each mode are numbered
         from index_type_common, so a shared index_tp_t1_ would hold whichever mode came last. */
      index_type = index_type_common;
      class_define_index(index_tp_vector_t1_, has_source_t_, index_type, 1);
      /* wTk: the velocities (vorticities) and V */
      class_define_index(index_tp_vector_theta_g_,
                         ppt->has_vector_velocity_transfers,
                         index_type,
                         1);
      class_define_index(index_tp_vector_theta_b_,
                         ppt->has_vector_velocity_transfers,
                         index_type,
                         1);
      class_define_index(index_tp_vector_theta_ur_,
                         ppt->has_vector_velocity_transfers && evolve_vector_ur_,
                         index_type,
                         1);
      class_define_index(index_tp_V_, ppt->has_vector_velocity_transfers, index_type, 1);
      tp_size_[index_md] = index_type;

      /** - --> initial conditions for vectors (2410.03612 section 3) */

      index_ic = 0;
      class_define_index(index_ic_iso_v_, ppt->has_iso_v, index_ic, 1);
      class_define_index(index_ic_oct_v_, ppt->has_oct_v, index_ic, 1);
      ic_size_[index_md] = index_ic;
    }

    /** - (c) tensors */
    if (_tensors_) {
      /** - --> source flags and indices, for sources that are specific to tensors */

      index_type = index_type_common;
      /* nothing specific, unlike for vectors and scalars! */
      tp_size_[index_md] = index_type;

      /*
        class_test(index_type == 0,
        "inconsistent input: you asked for tensors, so you should have at least one non-zero tensor source type (temperature or polarization). Please adjust your input.");
      */

      /** - --> only one initial condition for tensors*/

      index_ic = 0;
      class_define_index(index_ic_ten_, true, index_ic, 1);
      ic_size_[index_md] = index_ic;
    }

    /** - (d) for each mode, allocate array of arrays of source functions for each initial conditions and wavenumber, (ppt->source[index_md])[index_ic][index_type] */

    sources_[index_md].resize(ic_size_[index_md] * tp_size_[index_md]);
    late_sources_[index_md].resize(ic_size_[index_md] * tp_size_[index_md]);
    ddlate_sources_[index_md].resize(ic_size_[index_md] * tp_size_[index_md]);
  }
}

/**
 * Define time sampling for source functions.
 *
 * For each type, compute the list of values of tau at which sources
 * will be sampled.  Knowing the number of tau values, allocate all
 * arrays of source functions.
 *
 * @return the error status
 */

void PerturbationsModule::perturb_timesampling_for_sources() {
  /** Summary: */

  class_test((ppr->perturbations_sampling_boost_above_age_fraction < 0.) ||
                 (ppr->perturbations_sampling_boost_above_age_fraction > 1.),
             "The precision parameter perturbations_sampling_boost_above_age_fraction should be "
             "between 0 and 1, not %e",
             ppr->perturbations_sampling_boost_above_age_fraction);

  double timescale_source;
  double a_prime_over_a;

  /** - allocate background/thermodynamics vectors */

  std::vector<double> pvecback(background_module_->bg_size_normal_);  // species slots too
  std::vector<double> pvecthermo(thermodynamics_module_->th_size_);

  /** - build the list of sampling points, appending each value to tau_sampling_ */

  /** - (a) if CMB requested, first sampling point = when the universe
      stops being opaque; otherwise, start sampling gravitational
      potential at recombination [however, if perturbed recombination
      is requested, we also need to start the system before
      recombination. Otherwise, the initial conditions for gas
      temperature and ionization fraction perturbations (delta_T = 1/3
      delta_b, delta_x_e) are not valid]. */

  int first_index_back;
  int first_index_thermo;
  double tau_ini;

  if ((has_cmb_) || (ppt->has_perturbed_recombination)) {
    /* using bisection, search time tau such that the ratio of thermo
       to Hubble time scales tau_c/tau_h=aH/kappa' is equal to
       start_sources_at_tau_c_over_tau_h */

    double tau_lower = thermodynamics_module_->tau_ini_;

    background_module_->background_at_tau(tau_lower,
                                          pba->short_info,
                                          pba->inter_normal,
                                          &first_index_back,
                                          pvecback.data());

    thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                    1., /* redshift z=1/a-1 */
                                                thermodynamics_module_->inter_normal_,
                                                &first_index_thermo,
                                                pvecback.data(),
                                                pvecthermo.data());

    class_test(pvecback[background_module_->index_bg_a_] *
                       pvecback[background_module_->index_bg_H_] /
                       pvecthermo[thermodynamics_module_->index_th_dkappa_] >
                   ppr->start_sources_at_tau_c_over_tau_h,
               "your choice of initial time for computing sources is inappropriate: it corresponds "
               "to an earlier time than the one at which the integration of thermodynamical "
               "variables started (tau=%g). You should increase either "
               "'start_sources_at_tau_c_over_tau_h' or 'recfast_z_initial'\n",
               tau_lower);

    double tau_upper = thermodynamics_module_->tau_rec_;

    background_module_->background_at_tau(tau_upper,
                                          pba->short_info,
                                          pba->inter_normal,
                                          &first_index_back,
                                          pvecback.data());

    thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                    1., /* redshift z=1/a-1 */
                                                thermodynamics_module_->inter_normal_,
                                                &first_index_thermo,
                                                pvecback.data(),
                                                pvecthermo.data());

    class_test(pvecback[background_module_->index_bg_a_] *
                       pvecback[background_module_->index_bg_H_] /
                       pvecthermo[thermodynamics_module_->index_th_dkappa_] <
                   ppr->start_sources_at_tau_c_over_tau_h,
               "your choice of initial time for computing sources is inappropriate: it corresponds "
               "to a time after recombination. You should decrease "
               "'start_sources_at_tau_c_over_tau_h'\n");

    tau_ini = bisect_value(tau_lower, tau_upper, ppr->tol_tau_approx, [&](double tau_mid) {
      background_module_->background_at_tau(tau_mid,
                                            pba->short_info,
                                            pba->inter_normal,
                                            &first_index_back,
                                            pvecback.data());

      thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                      1., /* redshift z=1/a-1 */
                                                  thermodynamics_module_->inter_normal_,
                                                  &first_index_thermo,
                                                  pvecback.data(),
                                                  pvecthermo.data());

      return pvecback[background_module_->index_bg_a_] * pvecback[background_module_->index_bg_H_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] >
             ppr->start_sources_at_tau_c_over_tau_h;
    });
  }
  else {
    /* check the time corresponding to the highest redshift requested in output plus one */
    background_module_->background_tau_of_z(ppt->z_max_pk + 1, &tau_ini);

    /* the CMB lensing potential should be known for tau >= tau_rec. Take a small margin
       below tau_rec for safe interpolation: tau_ini = (1-epsilon) tau_rec, with epsilon = 10
       times machine precision (class_public #267) */
    if (ppt->has_cl_cmb_lensing_potential) {
      tau_ini = std::min(tau_ini,
                         (1. - 10. * ppr->smallest_allowed_variation) *
                             thermodynamics_module_->tau_rec_);
    }

    /* set values of first_index_back/thermo */
    background_module_->background_at_tau(tau_ini,
                                          pba->short_info,
                                          pba->inter_normal,
                                          &first_index_back,
                                          pvecback.data());

    thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                    1., /* redshift z=1/a-1 */
                                                thermodynamics_module_->inter_normal_,
                                                &first_index_thermo,
                                                pvecback.data(),
                                                pvecthermo.data());
  }

  /** - (b) next sampling point = previous + ppr->perturb_sampling_stepsize * timescale_source, where:
      - --> if CMB requested:
      timescale_source1 = \f$ |g/\dot{g}| = |\dot{\kappa}-\ddot{\kappa}/\dot{\kappa}|^{-1} \f$;
      timescale_source2 = \f$ |2\ddot{a}/a-(\dot{a}/a)^2|^{-1/2} \f$ (to sample correctly the late ISW effect; and
      timescale_source=1/(1/timescale_source1+1/timescale_source2); repeat till today.
      - --> if CMB not requested:
      timescale_source = 1/aH; repeat till today.
  */

  int last_index_back   = first_index_back;
  int last_index_thermo = first_index_thermo;
  double tau            = tau_ini;

  tau_sampling_.clear();
  tau_sampling_.push_back(tau_ini);

  while (tau < background_module_->conformal_age_) {
    background_module_->background_at_tau(tau,
                                          pba->normal_info,
                                          pba->inter_closeby,
                                          &last_index_back,
                                          pvecback.data());

    thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                    1., /* redshift z=1/a-1 */
                                                thermodynamics_module_->inter_closeby_,
                                                &last_index_thermo,
                                                pvecback.data(),
                                                pvecthermo.data());

    if (has_cmb_) {
      /* variation rate of thermodynamics variables */
      double rate_thermo = pvecthermo[thermodynamics_module_->index_th_rate_];

      /* variation rate of metric due to late ISW effect (important at late times) */
      a_prime_over_a             = pvecback[background_module_->index_bg_H_] *
                                   pvecback[background_module_->index_bg_a_];
      double a_primeprime_over_a = pvecback[background_module_->index_bg_H_prime_] *
                                       pvecback[background_module_->index_bg_a_] +
                                   2. * a_prime_over_a * a_prime_over_a;
      double rate_isw_squared    = fabs(2. * a_primeprime_over_a - a_prime_over_a * a_prime_over_a);

      /* compute rate */
      timescale_source = sqrt(rate_thermo * rate_thermo + rate_isw_squared);
    }
    else {
      /* variation rate given by Hubble time */
      a_prime_over_a = pvecback[background_module_->index_bg_H_] *
                       pvecback[background_module_->index_bg_a_];

      timescale_source = a_prime_over_a;
    }

    /* a species whose contribution to the sources varies faster (an oscillating field) */
    double rate_species = 0.;
    for (const auto& [name, sp] : all_species_) {
      rate_species = std::max(rate_species, sp->SourceSamplingRate(pvecback.data()));
    }
    timescale_source = sqrt(timescale_source * timescale_source + rate_species * rate_species);

    /* check it is non-zero */
    class_test(timescale_source == 0., "null evolution rate, integration is diverging");

    /* compute inverse rate */
    timescale_source = 1. / timescale_source;

    if (tau >
        background_module_->conformal_age_ * ppr->perturbations_sampling_boost_above_age_fraction) {
      timescale_source /= 2.;
    }

    class_test(fabs(ppr->perturb_sampling_stepsize * timescale_source / tau) <
                   ppr->smallest_allowed_variation,
               "integration step =%e < machine precision : leads either to numerical error or "
               "infinite loop",
               ppr->perturb_sampling_stepsize * timescale_source);

    tau = tau + ppr->perturb_sampling_stepsize * timescale_source;
    tau_sampling_.push_back(tau);
  }

  /** - last sampling point = exactly today */
  tau_sampling_.back() = background_module_->conformal_age_;

  /** - --> infer total number of time steps, tau_size_ */
  tau_size_ = static_cast<int>(tau_sampling_.size());

  /** - check the maximum redshift z_max_pk at which the Fourier
      transfer functions \f$ T_i(k,z)\f$ should be computable by
      interpolation. If it is equal to zero, only \f$ T_i(k,z=0)\f$
      needs to be computed. If it is higher, we will store a table of
      log(tau) in the relevant time range, generously encompassing the
      range 0<z<z_max_pk, and used for the intepolation of sources */

  /* if z_max_pk<0, return error */
  class_test(ppt->z_max_pk < 0, "asked for negative redshift z=%e", ppt->z_max_pk);

  /* if z_max_pk=0, there is just one value to store */
  if (ppt->z_max_pk == 0.) {
    ln_tau_size_ = 1;
  }

  /* if z_max_pk>0, store several values (with a comfortable margin above z_max_pk) in view of interpolation */
  else {
    /* find the first relevant value of tau (last value in the table tau_sampling before tau(z_max)) and infer the number of values of tau at which P(k) must be stored */

    double tau_lower;
    background_module_->background_tau_of_z(ppt->z_max_pk, &tau_lower);

    int index_tau = 0;
    class_test((tau_lower <= tau_sampling_[index_tau]),
               "you asked for zmax=%e, i.e. taumin=%e, smaller than or equal to the first possible "
               "value =%e; it should be strictly bigger for a successfull interpolation",
               ppt->z_max_pk,
               tau_lower,
               tau_sampling_[0]);

    while (tau_sampling_[index_tau] < tau_lower) {
      index_tau++;
    }
    index_tau--;
    class_test(index_tau < 0,
               "by construction, this should never happen, a bug must have been introduced "
               "somewhere");

    /* whenever possible, take a few more values in to avoid boundary effects in the interpolation */
    if (index_tau > 0) {
      index_tau--;
    }
    if (index_tau > 0) {
      index_tau--;
    }
    if (index_tau > 0) {
      index_tau--;
    }
    if (index_tau > 0) {
      index_tau--;
    }
    ln_tau_size_ = tau_size_ - index_tau;

    /* allocate and fill array of log(tau) */
    ln_tau_.resize(ln_tau_size_);

    for (index_tau = 0; index_tau < ln_tau_size_; index_tau++) {
      ln_tau_[index_tau] = log(tau_sampling_[index_tau - ln_tau_size_ + tau_size_]);
    }
  }

  /** - loop over modes, initial conditions and types. For each of
      them, allocate array of source functions. */

  for (int index_md = 0; index_md < md_size_; index_md++) {
    for (int index_ic = 0; index_ic < ic_size_[index_md]; index_ic++) {
      for (int index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
        sources_[index_md][index_ic * tp_size_[index_md] + index_tp].resize(k_size_[index_md] *
                                                                            tau_size_);

        if (ln_tau_size_ > 1) {
          /* late_sources is just a pointer to the end of sources (starting from the relevant time index) */
          late_sources_[index_md][index_ic * tp_size_[index_md] + index_tp] =
              sources_[index_md][index_ic * tp_size_[index_md] + index_tp].data() +
              (tau_size_ - ln_tau_size_) * k_size_[index_md];

          ddlate_sources_[index_md][index_ic * tp_size_[index_md] + index_tp].resize(
              k_size_[index_md] * ln_tau_size_);
        }
      }
    }
  }
}

/**
 * Define the number of comoving wavenumbers using the information
 * passed in the precision structure.
 *
 * @return the error status
 */

void PerturbationsModule::perturb_get_k_list() {
  int index_mode;
  double k;
  double k_min = 0.;
  double k_rec;
  double step;
  double tau1;
  std::vector<double> k_max_cmb;
  std::vector<double> k_max_cl;
  double k_max = 0.;
  double scale2;

  auto append_linear_k_values = [&](int index_md, double k_rec, double k_max_cmb) {
    while (k < k_max_cmb) {
      /* the linear step is not constant, it has a step-like shape,
         centered around the characteristic scale set by the sound
         horizon at recombination (associated to the comoving wavenumber
         k_rec) */

      step = (ppr->k_step_super + 0.5 * (tanh((k - k_rec) / k_rec / ppr->k_step_transition) + 1.) *
                                      (ppr->k_step_sub - ppr->k_step_super)) *
             k_rec;

      /* there is one other thing to take into account in the step
         size. There are two other characteristic scales that matter for
         the sampling: the Hubble scale today, k0=a0H0, and eventually
         curvature scale sqrt(|K|). We define "scale2" as the sum of the
         squared Hubble radius and squared curvature radius. We need to
         increase the sampling for k<sqrt(scale2), in order to get the
         first mutipoles accurate enough. The formula below reduces it
         gradually in the k-->0 limit, by up to a factor 10. The actual
         stepsize is still fixed by k_step_super, this is just a
         reduction factor. */

      scale2 = pow(pba->H0, 2) + fabs(pba->K);

      step *= (k * k / scale2 + 1.) / (k * k / scale2 + 1. / ppr->k_step_super_reduction);

      class_test(step / k < ppr->smallest_allowed_variation,
                 "k step =%e < machine precision : leads either to numerical error or infinite "
                 "loop",
                 step * k_rec);

      k += step;

      class_test(k <= k_[index_md].back(),
                 "consecutive values of k should differ and should be in growing order");

      k_[index_md].push_back(k);
    }
  };

  /** Summary: */

  class_test(ppr->k_step_transition == 0., "stop to avoid division by zero");

  class_test(thermodynamics_module_->rs_rec_ == 0., "stop to avoid division by zero");

  /** - allocate arrays related to k list for each mode */

  k_size_cmb_.resize(md_size_);
  k_size_cl_.resize(md_size_);
  k_size_.resize(md_size_);
  k_.resize(md_size_);

  k_max_cmb.assign(md_size_, 0.0);
  k_max_cl.assign(md_size_, 0.0);

  /** - scalar modes */

  if (ppt->has_scalars) {
    /* first value */
    if (pba->sgnK == 0) {
      /* K<0 (flat)  : start close to zero */
      k_min = ppr->k_min_tau0 / background_module_->conformal_age_;
    }
    else if (pba->sgnK == -1) {
      /* K<0 (open)  : start close to sqrt(-K)
         (in transfer modules, for scalars, this will correspond to q close to zero;
         for vectors and tensors, this value is even smaller than the minimum necessary value) */
      k_min = sqrt(-pba->K + pow(ppr->k_min_tau0 / background_module_->conformal_age_ /
                                     thermodynamics_module_->angular_rescaling_,
                                 2));
    }
    else if (pba->sgnK == 1) {
      /* K>0 (closed): start from q=sqrt(k2+(1+m)K) equal to 3sqrt(K), i.e. k=sqrt((8-m)K) */
      k_min = sqrt((8. - 1.e-4) * pba->K);
    }

    /** - --> find k_max (as well as k_max_cmb[index_md_scalars_], k_max_cl[index_md_scalars_]) */

    k_rec = 2. * _PI_ /
            thermodynamics_module_
                ->rs_rec_; /* comoving scale corresponding to sound horizon at recombination */

    k_max_cmb[index_md_scalars_] = k_min;
    k_max_cl[index_md_scalars_]  = k_min;
    k_max                        = k_min;

    if (ppt->has_cls) {
      /* find k_max_cmb[index_md_scalars_] : */

      /* choose a k_max_cmb[index_md_scalars_] corresponding to a wavelength on the last
         scattering surface seen today under an angle smaller than
         pi/lmax: this is equivalent to
         k_max_cl[index_md_scalars_]*[comvoving.ang.diameter.distance] > l_max */

      /* k_max follows the multipoles asked for, not the lensing margin above them: those only
         reach the lensed C_l's through the lensing convolution, and resolving them in k cost 7% of
         a lensed run at l_max_scalars = 3000 for no change in the C_l's. Below l_max ~ 3000 the
         transfer functions still carry power above k tau_0 = 1.8 l_max, so k_max tau_0 is at least
         l_max + k_max_tau0_above_l_max. (docs/superpowers/specs/2026-10-27-cmb-k-range-design.md) */
      const double l_max_asked     = ppt->l_scalar_max - ppt->l_scalar_max_lensing_margin;
      k_max_cmb[index_md_scalars_] = std::max(ppr->k_max_tau0_over_l_max * l_max_asked,
                                              l_max_asked + ppr->k_max_tau0_above_l_max) /
                                     background_module_->conformal_age_ /
                                     thermodynamics_module_->angular_rescaling_;
      k_max_cl[index_md_scalars_]  = k_max_cmb[index_md_scalars_];
      k_max                        = k_max_cmb[index_md_scalars_];

      /* find k_max_cl[index_md_scalars_] : */

      /* if we need density/lensing Cl's, we must impose a stronger condition,
         such that the minimum wavelength on the shell corresponding
         to the center of smallest redshift bin is seen under an
         angle smaller than pi/lmax. So we must multiply our previous
         k_max_cl[index_md_scalars_] by the ratio tau0/(tau0-tau[center of smallest
         redshift bin]). Note that we could do the same with the
         lensing potential if we needed a very precise C_l^phi-phi at
         large l. We don't do it by default, because the lensed ClT,
         ClE would be marginally affected. */

      if ((ppt->has_cl_number_count) || (ppt->has_cl_lensing_potential)) {
        background_module_->background_tau_of_z(ppt->selection_mean[0], &tau1);

        k_max_cl[index_md_scalars_] = std::max(
            k_max_cl[index_md_scalars_],
            ppr->k_max_tau0_over_l_max * ppt->l_lss_max /
                (background_module_->conformal_age_ -
                 tau1));  // to be very accurate we should use angular diameter distance to given redshift instead of comoving radius: would implement corrections depending on curvature
        k_max = k_max_cl[index_md_scalars_];
      }
    }

    /* find k_max: */

    if ((ppt->has_pk_matter) || (ppt->has_density_transfers) || (ppt->has_velocity_transfers) ||
        (ppt->has_nl_corrections_based_on_delta_m)) {
      k_max = std::max(k_max, ppt->k_max_for_pk);
    }

    /*
     * The normal transfer grid remains capped by k_max_cl. Only the overall
     * perturbation source grid is extended for the separate full-Limber
     * integral.
     */
    if (ppt->has_cl_cmb_lensing_potential && ppt->want_lcmb_full_limber) {
      k_max = std::max(k_max, ppr->k_max_limber_over_l_max_scalars * ppt->l_scalar_max);
    }

    /* Halofit and HMcode integrate the linear P(k) continued past the last mode up to
       k_max_extrapolated (AsymptoticExtrapolation), which has the high-k form of cold matter.
       The free-streaming cutoff of a warm species breaks that form from about its free-streaming
       wavenumber k_fs (FreeStreamingWavenumbers) to 10 k_fs: there, at the default 2/Mpc, P_NL
       at z = 3 is 5e-2 off for 1 keV thermal warm dark matter as a quarter of the dark matter,
       and C_L^phiphi 4e-2, against modes solved to 70/Mpc. So when that range reaches the
       fitted modes (above k_max / kFitRange) and the cutoff starts before k_max_extrapolated / 2,
       the modes are solved up to k_max_extrapolated instead: exact, at 2.5 times the cost of
       such a run. Thermal warm dark matter of 0.1 to 7 keV (k_fs = 0.17 to 27/Mpc) is solved;
       at 10 keV (41/Mpc) the continuation is already within 4e-4, at 15 keV within 1e-4, and
       neutrinos (k_fs < 0.005/Mpc for masses up to 3 eV) are never concerned. The linear lensing
       source needs none of this: continued from 1.5/Mpc it is within 2e-4 for all of these
       (docs/superpowers/specs/2026-10-22-nonlinear-followups-design.md). */
    if (ppt->has_nl_corrections_based_on_delta_m && (ppr->k_max_extrapolated > k_max)) {
      constexpr double kCutoffEnd = 10.; /* the cutoff ends at kCutoffEnd k_fs */
      for (const auto& sp : all_species_) {
        for (const double k_fs : sp->FreeStreamingWavenumbers()) {
          if ((kCutoffEnd * k_fs > k_max / AsymptoticExtrapolation::kFitRange) &&
              (k_fs < ppr->k_max_extrapolated / 2.) && (k_max < ppr->k_max_extrapolated)) {
            k_max = ppr->k_max_extrapolated;
            if (ppt->perturbations_verbose > 0) {
              printf(
                  " -> the free-streaming cutoff of '%s' (k_fs = %g 1/Mpc) is where the linear "
                  "P(k) of the non-linear method would be continued: modes solved up to "
                  "k_max_extrapolated = %g 1/Mpc\n",
                  sp->name().c_str(),
                  k_fs,
                  k_max);
            }
          }
        }
      }
    }

    /** - --> test that result for k_min, k_max make sense */

    class_test(k_min < 0., "buggy definition of k_min");

    class_test(k_max < 0., "buggy definition of k_max");

    class_test(k_max < k_min, "buggy definition of k_min and/or k_max");

    /* if K>0, the transfer function will be calculated for discrete
       integer values of nu=3,4,5,... where nu=sqrt(k2+(1+m)K) and
       m=0,1,2 for scalars/vectors/tensors. However we are free to
       define in the perturbation module some arbitrary values of k:
       later on, the transfer module will interpolate at values of k
       corresponding exactly to integer values of nu. Hence, apart
       from the value of k_min and the step size in the vicinity of
       k_min, we define exactly the same sampling in the three cases
       K=0, K<0, K>0 */

    /* the following is a boost on k_per_decade_for_pk for the interacting idm-idr cases (relevant for large k and a_idm_dr) */
    const double idmdr_nindex = all_species_.contains("IDM_DR_IDR")
                                    ? static_cast<const IDM_DR_IDR_Species&>(
                                          *all_species_.at("IDM_DR_IDR"))
                                          .idm_dr()
                                          .nindex_idm_dr()
                                    : 0.;
    k_[index_md_scalars_].clear();

    /* first value */

    k = k_min;
    k_[index_md_scalars_].push_back(k);

    /* values until k_max_cmb[index_md_scalars_] */

    append_linear_k_values(index_md_scalars_, k_rec, k_max_cmb[index_md_scalars_]);

    k_size_cmb_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());

    /* values until k_max_cl[index_md_scalars_] */

    while (k < k_max_cl[index_md_scalars_]) {
      k *= pow(10.,
               1. / (ppr->k_per_decade_for_pk +
                     (ppr->k_per_decade_for_bao - ppr->k_per_decade_for_pk) *
                         (1. - tanh(pow((log(k) - log(ppr->k_bao_center * k_rec)) /
                                            log(ppr->k_bao_width),
                                        4)))));

      k_[index_md_scalars_].push_back(k);
    }

    k_size_cl_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());

    /* values until k_max */

    while (k < k_max) {
      if ((all_species_.contains("IDM_DR_IDR")) && (idmdr_nindex >= 2)) {
        k *= pow(10.,
                 1. / (ppr->k_per_decade_for_pk * ppr->idmdr_boost_k_per_decade_for_pk *
                           idmdr_nindex +
                       (ppr->k_per_decade_for_bao - ppr->k_per_decade_for_pk *
                                                        ppr->idmdr_boost_k_per_decade_for_pk *
                                                        idmdr_nindex) *
                           (1. - tanh(pow((log(k) - log(ppr->k_bao_center * k_rec)) /
                                              log(ppr->k_bao_width),
                                          4)))));
      }
      else {
        k *= pow(10.,
                 1. / (ppr->k_per_decade_for_pk +
                       (ppr->k_per_decade_for_bao - ppr->k_per_decade_for_pk) *
                           (1. - tanh(pow((log(k) - log(ppr->k_bao_center * k_rec)) /
                                              log(ppr->k_bao_width),
                                          4)))));
      }

      k_[index_md_scalars_].push_back(k);
    }

    k_size_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());
  }

  /** - vector modes */

  if (ppt->has_vectors) {
    /* first value */
    if (pba->sgnK == 0) {
      /* K<0 (flat)  : start close to zero */
      k_min = ppr->k_min_tau0 / background_module_->conformal_age_;
    }
    else if (pba->sgnK == -1) {
      /* K<0 (open)  : start close to sqrt(-K)
         (in transfer modules, for scalars, this will correspond to q close to zero;
         for vectors and tensors, this value is even smaller than the minimum necessary value) */
      k_min = sqrt(-pba->K + pow(ppr->k_min_tau0 / background_module_->conformal_age_ /
                                     thermodynamics_module_->angular_rescaling_,
                                 2));
    }
    else if (pba->sgnK == 1) {
      /* K>0 (closed): start from q=sqrt(k2+(1+m)K) equal to 3sqrt(K), i.e. k=sqrt((8-m)K) */
      k_min = sqrt((7. - 1.e-4) * pba->K);
    }

    /** - --> find k_max (as well as k_max_cmb[index_md_vectors_], k_max_cl[index_md_vectors_]) */

    k_rec = 2. * _PI_ /
            thermodynamics_module_
                ->rs_rec_; /* comoving scale corresponding to sound horizon at recombination */

    k_max_cmb[index_md_vectors_] = k_min;
    k_max_cl[index_md_vectors_]  = k_min;
    k_max                        = k_min;

    if (ppt->has_cls) {
      /* find k_max_cmb: */

      /* choose a k_max_cmb corresponding to a wavelength on the last
         scattering surface seen today under an angle smaller than
         pi/lmax: this is equivalent to
         k_max_cl*[comvoving.ang.diameter.distance] > l_max */

      /* as for the scalars, at least l_max + a margin: the Bessel tail above l carries power
         (docs/superpowers/specs/2026-11-27-tensor-vector-k-range-design.md) */
      k_max_cmb[index_md_vectors_] =
          std::max(ppr->k_max_tau0_over_l_max * ppt->l_vector_max,
                   ppt->l_vector_max + ppr->k_max_tau0_above_l_max_vectors) /
          background_module_->conformal_age_ / thermodynamics_module_->angular_rescaling_;
      k_max_cl[index_md_vectors_] = k_max_cmb[index_md_vectors_];
      k_max                       = k_max_cmb[index_md_vectors_];
    }

    /** - --> test that result for k_min, k_max make sense */

    class_test(k_min < 0., "buggy definition of k_min");

    class_test(k_max < 0., "buggy definition of k_max");

    class_test(k_max < k_min, "buggy definition of k_min and/or k_max");

    /* if K>0, the transfer function will be calculated for discrete
       integer values of nu=3,4,5,... where nu=sqrt(k2+(1+m)K) and
       m=0,1,2 for scalars/vectors/tensors. However we are free to
       define in the perturbation module some arbitrary values of k:
       later on, the transfer module will interpolate at values of k
       corresponding exactly to integer values of nu. Hence, apart
       from the value of k_min and the step size in the vicinity of
       k_min, we define exactly the same sampling in the three cases
       K=0, K<0, K>0 */

    k_[index_md_vectors_].clear();

    /* first value */

    k = k_min;
    k_[index_md_vectors_].push_back(k);

    /* values until k_max_cmb[index_md_vectors_] */

    append_linear_k_values(index_md_vectors_, k_rec, k_max_cmb[index_md_vectors_]);

    k_size_cmb_[index_md_vectors_] = static_cast<int>(k_[index_md_vectors_].size());
    k_size_cl_[index_md_vectors_]  = static_cast<int>(k_[index_md_vectors_].size());
    k_size_[index_md_vectors_]     = static_cast<int>(k_[index_md_vectors_].size());
  }

  /** - tensor modes */

  if (ppt->has_tensors) {
    /* first value */
    if (pba->sgnK == 0) {
      /* K<0 (flat)  : start close to zero */
      k_min = ppr->k_min_tau0 / background_module_->conformal_age_;
    }
    else if (pba->sgnK == -1) {
      /* K<0 (open)  : start close to sqrt(-K)
         (in transfer modules, for scalars, this will correspond to q close to zero;
         for vectors and tensors, this value is even smaller than the minimum necessary value) */
      k_min = sqrt(-pba->K + pow(ppr->k_min_tau0 / background_module_->conformal_age_ /
                                     thermodynamics_module_->angular_rescaling_,
                                 2));
    }
    else if (pba->sgnK == 1) {
      /* K>0 (closed): start from q=sqrt(k2+(1+m)K) equal to 3sqrt(K), i.e. k=sqrt((8-m)K) */
      k_min = sqrt((6. - 1.e-4) * pba->K);
    }

    /** - --> find k_max (as well as k_max_cmb[index_md_tensors_], k_max_cl[index_md_tensors_]) */

    k_rec = 2. * _PI_ /
            thermodynamics_module_
                ->rs_rec_; /* comoving scale corresponding to sound horizon at recombination */

    k_max_cmb[index_md_tensors_] = k_min;
    k_max_cl[index_md_tensors_]  = k_min;
    k_max                        = k_min;

    if (ppt->has_cls) {
      /* find k_max_cmb[index_md_tensors_]: */

      /* choose a k_max_cmb[index_md_tensors_] corresponding to a wavelength on the last
         scattering surface seen today under an angle smaller than
         pi/lmax: this is equivalent to
         k_max_cl[index_md_tensors_]*[comvoving.ang.diameter.distance] > l_max */

      /* as for the scalars, at least l_max + a margin: the gravitational-wave source is not
         damped, so the Bessel tail above l carries power up to the cut of the B transfer
         function (docs/superpowers/specs/2026-11-27-tensor-vector-k-range-design.md) */
      k_max_cmb[index_md_tensors_] =
          std::max(ppr->k_max_tau0_over_l_max * ppt->l_tensor_max,
                   ppt->l_tensor_max + ppr->k_max_tau0_above_l_max_tensors) /
          background_module_->conformal_age_ / thermodynamics_module_->angular_rescaling_;
      k_max_cl[index_md_tensors_] = k_max_cmb[index_md_tensors_];
      k_max                       = k_max_cmb[index_md_tensors_];
    }

    /** - --> test that result for k_min, k_max make sense */

    class_test(k_min < 0., "buggy definition of k_min");

    class_test(k_max < 0., "buggy definition of k_max");

    class_test(k_max < k_min, "buggy definition of k_min and/or k_max");

    /* if K>0, the transfer function will be calculated for discrete
       integer values of nu=3,4,5,... where nu=sqrt(k2+(1+m)K) and
       m=0,1,2 for scalars/vectors/tensors. However we are free to
       define in the perturbation module some arbitrary values of k:
       later on, the transfer module will interpolate at values of k
       corresponding exactly to integer values of nu. Hence, apart
       from the value of k_min and the step size in the vicinity of
       k_min, we define exactly the same sampling in the three cases
       K=0, K<0, K>0 */

    k_[index_md_tensors_].clear();

    /* first value */

    k = k_min;
    k_[index_md_tensors_].push_back(k);

    /* values until k_max_cmb[index_md_tensors_] */

    append_linear_k_values(index_md_tensors_, k_rec, k_max_cmb[index_md_tensors_]);

    k_size_cmb_[index_md_tensors_] = static_cast<int>(k_[index_md_tensors_].size());
    k_size_cl_[index_md_tensors_]  = static_cast<int>(k_[index_md_tensors_].size());
    k_size_[index_md_tensors_]     = static_cast<int>(k_[index_md_tensors_].size());
  }

  /** - If user asked for k_output_values, add those to all k lists: */
  if (ppt->k_output_values_num > 0) {
    /* Allocate storage */
    index_k_output_values_.resize(md_size_ * ppt->k_output_values_num);

    /** - --> Insert k_output_values into each sorted k list and remember their indices. */
    for (index_mode = 0; index_mode < md_size_; index_mode++) {
      int index_k = 0;
      for (int index_k_output = 0; index_k_output < ppt->k_output_values_num; index_k_output++) {
        const double k_output = ppt->k_output_values[index_k_output];
        while (index_k < static_cast<int>(k_[index_mode].size()) &&
               k_[index_mode][index_k] <= k_output) {
          index_k++;
        }
        k_[index_mode].insert(k_[index_mode].begin() + index_k, k_output);
        index_k_output_values_[index_mode * ppt->k_output_values_num + index_k_output] = index_k;
        index_k++;
      }
      k_size_[index_mode] = static_cast<int>(k_[index_mode].size());

      const auto cl_end =
          std::upper_bound(k_[index_mode].begin(), k_[index_mode].end(), k_max_cl[index_mode]);
      k_size_cl_[index_mode] =
          std::min(static_cast<int>(std::distance(k_[index_mode].begin(), cl_end)) + 1,
                   k_size_[index_mode]);

      const auto cmb_end =
          std::upper_bound(k_[index_mode].begin(), k_[index_mode].end(), k_max_cmb[index_mode]);
      k_size_cmb_[index_mode] =
          std::min(static_cast<int>(std::distance(k_[index_mode].begin(), cmb_end)) + 1,
                   k_size_[index_mode]);

      /** - --> The two MIN statements are here because in a normal run, the cl and cmb
          arrays contain a single k value larger than their respective k_max.
          We are mimicking this behavior. */
    }
  }

  /* For testing, can be useful to print the k list in a file:

     FILE * out=fopen("output/k","w");

     for (index_k=0; index_k < k_size_[0]; index_k++) {

     fprintf(out,"%e\n", k_[0][index_k], pba->K);

     }
     fclose(out);
  */

  /** - finally, find the global k_min and k_max for the ensemble of all modes 9scalars, vectors, tensors) */

  k_min_ = _HUGE_;
  k_max_ = 0.;
  if (ppt->has_scalars) {
    k_min_ =
        std::min(k_min_,
                 k_[index_md_scalars_][0]); /* first value, inferred from perturbations structure */
    k_max_ =
        std::max(k_max_,
                 k_[index_md_scalars_][k_size_[index_md_scalars_] -
                                       1]); /* last value, inferred from perturbations structure */
  }
  if (ppt->has_vectors) {
    k_min_ =
        std::min(k_min_,
                 k_[index_md_vectors_][0]); /* first value, inferred from perturbations structure */
    k_max_ =
        std::max(k_max_,
                 k_[index_md_vectors_][k_size_[index_md_vectors_] -
                                       1]); /* last value, inferred from perturbations structure */
  }
  if (ppt->has_tensors) {
    k_min_ =
        std::min(k_min_,
                 k_[index_md_tensors_][0]); /* first value, inferred from perturbations structure */
    k_max_ =
        std::max(k_max_,
                 k_[index_md_tensors_][k_size_[index_md_tensors_] -
                                       1]); /* last value, inferred from perturbations structure */
  }

  /* RAII: k_max_cmb and k_max_cl cleaned up automatically */
}

/**
 * Initialize a perturb_workspace structure. All fields are allocated
 * here, with the exception of the perturb_vector '-->pv' field, which
 * is allocated separately in perturb_vector_init. We allocate one
 * such perturb_workspace structure per thread and per mode
 * (scalar/../tensor). Then, for each thread, all initial conditions
 * and wavenumbers will use the same workspace.
 *
 * @param index_md Input: index of mode under consideration (scalar/.../tensor)
 * @param ppw        Input/Output: pointer to perturb_workspace structure which fields are allocated or filled here
 * @return the error status
 */

void PerturbationsModule::perturb_workspace_init(int index_md, perturb_workspace* ppw) {
  /** Summary: */

  /** - define local variables */

  int index_mt = 0;
  int index_ap;
  int l;

  /** - per-species per-k working memory. This workspace is a stack local of the
      per-k task, so one allocation here is one private copy per k-mode for the
      whole integration — which is what lets a species keep hot-path scratch
      without being a data race. Parallel to all_species_, like the layouts. */
  ppw->species_scratch.clear();
  ppw->species_scratch.reserve(all_species_.size());
  for (const auto& entry : all_species_) {
    ppw->species_scratch.push_back(entry->CreatePerturbScratch());
  }

  /** - Compute maximum l_max for any multipole.
      Ask the species, do not name them. The previous version tested species KEYS
      ("UR", "IDM_DR_IDR", "DCDM_DR") and so missed the DarkRadiationSpecies
      daughter inside a DNCDM composite, which is keyed by its instance name --
      s_l came out 18 entries long (indices 0..17) while that daughter's ladder
      reads s_l[l+1] for l < l_max_dr, i.e. up to s_l[l_max_dr] (#421). The first
      out-of-bounds read is therefore s_l[18], which is what ASan reports as
      "0 bytes after" the region. MaxMultipole() is answered by each species and
      forwarded by composites, so a new species cannot reintroduce the bug by
      being named something this function has never heard of. */
  ppw->max_l_max = 0;
  for (const auto& species : all_species_) {
    ppw->max_l_max = std::max(ppw->max_l_max,
                              species->MaxMultipole(ppr,
                                                    _tensors_   ? PerturbMode::tensor
                                                    : _vectors_ ? PerturbMode::vector
                                                                : PerturbMode::scalar));
  }
  if (_vectors_ && evolve_vector_ur_) {
    /* the vector relativistic-neutrino hierarchy, owned by pv like the tensor one below */
    ppw->max_l_max = std::max(ppw->max_l_max, ppr->l_max_ur_vec + 1);
  }
  if (_tensors_) {
    /* The tensor relativistic-neutrino hierarchy is owned by pv rather than by a
       species, and always runs to l_max_ur -- including when it is fed by
       massless-approximated ncdm instead of by a UR species (see the
       tensor_ur_layout setup, which sets l_max = ppr->l_max_ur unconditionally).
       Sizing s_l from the species present alone therefore left it l_max_ncdm + 1
       entries long whenever N_ur = 0 with a massive neutrino, while the
       hierarchy indexed it to l_max_ur. */
    if (evolve_tensor_ur_) {
      ppw->max_l_max = std::max(ppw->max_l_max, ppr->l_max_ur);
    }
  }

  /** - Allocate \f$ s_l\f$[ ] array for freestreaming of multipoles (see arXiv:1305.3261) and initialize
      to 1.0, which is the K=0 value. */
  ppw->s_l.resize(ppw->max_l_max + 1);
  for (l = 0; l <= ppw->max_l_max; l++) {
    ppw->s_l[l] = 1.0;
  }

  /** - define indices of metric perturbations obeying constraint
      equations (this can be done once and for all, because the
      vector of metric perturbations is the same whatever the
      approximation scheme, unlike the vector of quantities to
      be integrated, which is allocated separately in
      perturb_vector_init) */

  if (_scalars_) {
    /* newtonian gauge */

    if (ppt->gauge == possible_gauges::newtonian) {
      class_define_index(ppw->index_mt_psi, true, index_mt, 1);       /* psi */
      class_define_index(ppw->index_mt_phi_prime, true, index_mt, 1); /* phi' */
    }

    /* synchronous gauge (note that eta is counted in the vector of
       quantities to be integrated, while here we only consider
       quantities obeying to constraint equations) */

    if (ppt->gauge == possible_gauges::synchronous) {
      class_define_index(ppw->index_mt_h_prime, true, index_mt, 1);       /* h' */
      class_define_index(ppw->index_mt_h_prime_prime, true, index_mt, 1); /* h'' */
      class_define_index(ppw->index_mt_eta_prime, true, index_mt, 1);     /* eta' */
      class_define_index(ppw->index_mt_alpha,
                         true,
                         index_mt,
                         1); /* alpha = (h' + 6 tau') / (2 k**2) */
      class_define_index(ppw->index_mt_alpha_prime, true, index_mt, 1); /* alpha' */
    }
  }

  if (_vectors_) {
    /* V' in both gauges (V is the metric perturbation of both, see index_pt_V) */
    class_define_index(ppw->index_mt_V_prime, true, index_mt, 1);
  }

  if (_tensors_) {
    class_define_index(ppw->index_mt_gw_prime_prime, true, index_mt, 1);
  }

  ppw->mt_size = index_mt;

  /** - allocate some workspace in which we will store temporarily the
      values of background, thermodynamics, metric and source
      quantities at a given time */

  ppw->pvecback.resize(background_module_->bg_size_normal_);
  ppw->pvecthermo.resize(thermodynamics_module_->th_size_);
  ppw->pvecmetric.resize(ppw->mt_size);

  /** - count number of approximations, initialize their indices, and allocate their flags */
  index_ap = 0;

  class_define_index(ppw->index_ap_tca, true, index_ap, 1);
  class_define_index(ppw->index_ap_rsa, true, index_ap, 1);

  if (_scalars_) {
    class_define_index(ppw->index_ap_ufa, !resolved_.ur.empty(), index_ap, 1);
    class_define_index(ppw->index_ap_ncdmfa, all_species_.has_ncdm(), index_ap, 1);
    class_define_index(ppw->index_ap_tca_idm_dr, all_species_.contains("IDM_DR_IDR"), index_ap, 1);
    class_define_index(ppw->index_ap_rsa_idr, all_species_.contains("IDM_DR_IDR"), index_ap, 1);

    /* Approximations owned by species, after the module's own. */
    ppw->species_approx_index.assign(all_species_.size(), -1);
    for (size_t i = 0; i < all_species_.size(); ++i) {
      if (const int count = all_species_[i]->ApproximationCount(); count > 0) {
        ppw->species_approx_index[i]  = index_ap;
        index_ap                     += count;
      }
    }
  }

  ppw->ap_size = index_ap;

  if (ppw->ap_size > 0) {
    ppw->approx.resize(ppw->ap_size);
  }

  /** - For definiteness, initialize approximation flags to arbitrary
      values (correct values are overwritten in
      pertub_find_approximation_switches) */

  if (_scalars_) {
    ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_on);
    ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_off);

    if (all_species_.contains("IDM_DR_IDR")) {
      ppw->approx[ppw->index_ap_rsa_idr] = static_cast<int>(rsa_idr_off);
    }
    if (all_species_.contains("IDM_DR_IDR")) {
      ppw->approx[ppw->index_ap_tca_idm_dr] = static_cast<int>(tca_idm_dr_on);
    }
    if (!resolved_.ur.empty()) {
      ppw->approx[ppw->index_ap_ufa] = static_cast<int>(ufa_off);
    }
    if (all_species_.has_ncdm()) {
      ppw->approx[ppw->index_ap_ncdmfa] = static_cast<int>(ncdmfa_off);
    }
  }

  if (_tensors_) {
    ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_on);
    ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_off);
  }

  /** - allocate fields where some of the perturbations are stored */
}

/**
 * Free the perturb_workspace structure. The perturb_vector '-->pv'
 * field owns its memory via std::unique_ptr and is released
 * automatically when the workspace is destroyed.
 *
 * @param index_md Input: index of mode under consideration (scalar/.../tensor)
 * @param ppw        Input: pointer to perturb_workspace structure to be freed
 * @return the error status
 */

/**
 * Solve the perturbation evolution for a given mode, initial
 * condition and wavenumber, and compute the corresponding source
 * functions.
 *
 * For a given mode, initial condition and wavenumber, this function
 * finds the time ranges over which the perturbations can be described
 * within a given approximation. For each such range, it initializes
 * (or redistributes) perturbations using perturb_vector_init(), and
 * integrates over time. Whenever a "source sampling time" is passed,
 * the source terms are computed and stored in the source table using
 * perturb_sources().
 *
 * @param index_md Input: index of mode under consideration (scalar/.../tensor)
 * @param index_ic   Input: index of initial condition under consideration (ad, iso...)
 * @param index_k    Input: index of wavenumber
 * @param ppw        Input: pointer to perturb_workspace structure containing index values and workspaces
 * @return the error status
 */

void PerturbationsModule::perturb_solve(int index_md,
                                        int index_ic,
                                        int index_k,
                                        perturb_workspace* ppw) {
  /** Summary: */

  /** - define local variables */

  /* contains all fixed parameters, indices and workspaces used by the perturb_derivs function */
  perturb_parameters_and_workspace ppaw(this);

  /* conformal time */
  double tau;
  double tau_lower;
  double tau_upper;
  double tau_mid;

  /* multipole */
  int l;

  /* index running over time */
  int index_tau;

  /* number of values in the tau_sampling array that should be considered for a given mode */
  int tau_actual_size;

  /* running index over types (temperature, etc) */
  int index_tp;

  /* Fourier mode */
  double k;

  /* number of time intervals where the approximation scheme is uniform */
  int interval_number;

  /* index running over such time intervals */
  int index_interval;

  /* number of time intervals where each particular approximation is uniform */
  std::vector<int> interval_number_of;

  /* edge of intervals where approximation scheme is uniform: tau_ini, tau_switch_1, ..., tau_end */
  std::vector<double> interval_limit;

  /* array of approximation scheme within each interval: interval_approx[index_interval][index_ap] */
  std::vector<std::vector<int>> interval_approx;

  /* index running over approximations */
  int index_ap;

  /* approximation scheme within previous interval: previous_approx[index_ap] */
  int* previous_approx;

  bool is_early_enough;

  /* Related to the perturbation output */
  bool print_variables_for_k = false;
  int index_ikout;

  /** - initialize indices relevant for back/thermo tables search */
  ppw->last_index_back   = 0;
  ppw->last_index_thermo = 0;
  ppw->inter_mode        = pba->inter_normal;

  /** - get wavenumber value */
  k = k_[index_md][index_k];

  class_test(k == 0., "stop to avoid division by zero");

  /** - If non-zero curvature, update array of free-streaming coefficients ppw->s_l */
  if (pba->sgnK != 0) {
    for (l = 0; l <= ppw->max_l_max; l++) {
      ppw->s_l[l] = sqrt(std::max(1.0 - pba->K * (l * l - 1.0) / k / k, 0.));
    }
  }

  /** - maximum value of tau for which sources are calculated for this wavenumber */

  /* by default, today */
  tau_actual_size = tau_size_;

  /** - using bisection, compute minimum value of tau for which this
      wavenumber is integrated */

  /* will be at least the first time in the background table */
  tau_lower = background_module_->tau_table_[0];

  background_module_->background_at_tau(tau_lower,
                                        pba->normal_info,
                                        pba->inter_normal,
                                        &(ppw->last_index_back),
                                        ppw->pvecback.data());

  thermodynamics_module_->thermodynamics_at_z(1. / ppw->pvecback[background_module_->index_bg_a_] -
                                                  1.,
                                              thermodynamics_module_->inter_normal_,
                                              &(ppw->last_index_thermo),
                                              ppw->pvecback.data(),
                                              ppw->pvecthermo.data());

  /* check that this initial time is indeed OK given imposed
     conditions on kappa' and on k/aH */

  class_test(ppw->pvecback[background_module_->index_bg_a_] *
                     ppw->pvecback[background_module_->index_bg_H_] /
                     ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] >
                 ppr->start_small_k_at_tau_c_over_tau_h,
             "your choice of initial time for integrating wavenumbers is inappropriate: it "
             "corresponds to a time before that at which the background has been integrated. You "
             "should increase 'start_small_k_at_tau_c_over_tau_h' up to at least %g, or decrease "
             "'a_ini_over_a_today_default'\n",
             ppw->pvecback[background_module_->index_bg_a_] *
                 ppw->pvecback[background_module_->index_bg_H_] /
                 ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_]);

  class_test(k / ppw->pvecback[background_module_->index_bg_a_] /
                     ppw->pvecback[background_module_->index_bg_H_] >
                 ppr->start_large_k_at_tau_h_over_tau_k,
             "your choice of initial time for integrating wavenumbers is inappropriate: it "
             "corresponds to a time before that at which the background has been integrated. You "
             "should increase 'start_large_k_at_tau_h_over_tau_k' up to at least %g, or decrease "
             "'a_ini_over_a_today_default'\n",
             k_[index_md][k_size_[index_md] - 1] / ppw->pvecback[background_module_->index_bg_a_] /
                 ppw->pvecback[background_module_->index_bg_H_]);

  if (all_species_.has_ncdm()) {
    for (const auto& sp : all_species_) {
      const double deviation = sp->DeviationFromRadiation(ppw->pvecback.data());
      class_test(deviation > ppr->tol_ncdm_initial_w,
                 "your choice of initial time for integrating wavenumbers is inappropriate: it "
                 "corresponds to a time at which the species '%s' is not ultra-relativistic "
                 "anymore, with |w - 1/3| = %g",
                 sp->name().c_str(),
                 deviation);
    }
  }

  /* and for the non-adiabatic modes and the vector modes, on om*tau (see the bisection below): otherwise
     every midpoint would fail and the bisection would return a start that violates the condition */
  const bool start_on_omega_tau = (_scalars_ && !(ppt->has_ad && index_ic == index_ic_ad_)) ||
                                  _vectors_;
  const double start_omega_tau  = _vectors_ ? ppr->start_vectors_at_omega_tau
                                            : ppr->start_isocurvature_at_omega_tau;
  if (start_on_omega_tau) {
    const EarlyDensities early = early_densities(ppw->pvecback.data());
    const double om_tau_lower  = ppw->pvecback[background_module_->index_bg_a_] * early.rho_m /
                                 sqrt(early.rho_r) * tau_lower;
    class_test(om_tau_lower > start_omega_tau,
               "your choice of initial time for integrating wavenumbers is inappropriate: it "
               "corresponds to a time before that at which the background has been integrated. You "
               "should increase '%s' up to at least %g, or decrease 'a_ini_over_a_today_default'\n",
               _vectors_ ? "start_vectors_at_omega_tau" : "start_isocurvature_at_omega_tau",
               om_tau_lower);
  }

  /* is at most the time at which sources must be sampled */
  tau_upper = tau_sampling_[0];

  /* start bisection */
  /* bisection kept inline: stops on the relative (tau_upper - tau_lower)/tau_lower, and ppw->last_index_back/thermo + pvecback from the final iteration are read afterward */
  tau_mid = 0.5 * (tau_lower + tau_upper);

  while ((tau_upper - tau_lower) / tau_lower > ppr->tol_tau_approx) {
    is_early_enough = true;

    background_module_->background_at_tau(tau_mid,
                                          pba->normal_info,
                                          pba->inter_normal,
                                          &(ppw->last_index_back),
                                          ppw->pvecback.data());

    /* if there are non-cold relics, check that they are relativistic enough */
    if (all_species_.has_ncdm()) {
      for (const auto& sp : all_species_) {
        if (!(sp->DeviationFromRadiation(ppw->pvecback.data()) <= ppr->tol_ncdm_initial_w)) {
          is_early_enough = false;
        }
      }
    }

    /* also check that the two conditions on (aH/kappa') and (aH/k) are fulfilled */
    if (is_early_enough) {
      thermodynamics_module_
          ->thermodynamics_at_z(1. / ppw->pvecback[background_module_->index_bg_a_] -
                                    1., /* redshift z=1/a-1 */
                                thermodynamics_module_->inter_normal_,
                                &(ppw->last_index_thermo),
                                ppw->pvecback.data(),
                                ppw->pvecthermo.data());

      if ((ppw->pvecback[background_module_->index_bg_a_] *
               ppw->pvecback[background_module_->index_bg_H_] /
               ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] >
           ppr->start_small_k_at_tau_c_over_tau_h) ||
          (k / ppw->pvecback[background_module_->index_bg_a_] /
               ppw->pvecback[background_module_->index_bg_H_] >
           ppr->start_large_k_at_tau_h_over_tau_k)) {
        is_early_enough = false;
      }

      /* The non-adiabatic initial conditions are series in om*tau (Bucher, Moodley & Turok 1999),
         om = a rho_m / sqrt(rho_r) (see perturb_initial_conditions), in which om*tau is the leading
         order of the mode and not, as in the adiabatic mode, a correction suppressed by (k tau)^2. The
         two conditions above start small k at om*tau ~ 1 (0.65 for start_small_k_at_tau_c_over_tau_h =
         0.0015, 1.5 for 0.006), where the series is wrong at the percent level, so these modes also
         need om*tau < start_isocurvature_at_omega_tau. */
      /* The vector modes too: V starts as V_0 (1 - c_H tau), c_H of the order of om (eq. 3.9 of
         2410.03612), with corrections of order (om tau)^2 that the initial conditions drop. */
      if (is_early_enough && start_on_omega_tau) {
        const EarlyDensities early = early_densities(ppw->pvecback.data());
        const double om            = ppw->pvecback[background_module_->index_bg_a_] * early.rho_m /
                                     sqrt(early.rho_r);
        if (om * tau_mid > start_omega_tau) {
          is_early_enough = false;
        }
      }
    }

    if (is_early_enough) {
      tau_lower = tau_mid;
    }
    else {
      tau_upper = tau_mid;
    }

    tau_mid = 0.5 * (tau_lower + tau_upper);
  }

  tau = tau_mid;

  /** - find the number of intervals over which approximation scheme is constant */

  interval_number_of.resize(ppw->ap_size);

  ppw->inter_mode = pba->inter_normal;

  perturb_find_approximation_number(index_md,
                                    k,
                                    ppw,
                                    tau,
                                    tau_sampling_[tau_actual_size - 1],
                                    &interval_number,
                                    interval_number_of.data());

  interval_limit.resize(interval_number + 1);

  interval_approx.resize(interval_number);
  for (index_interval = 0; index_interval < interval_number; index_interval++) {
    interval_approx[index_interval].resize(ppw->ap_size);
  }

  {
    std::vector<int*> interval_approx_ptrs(interval_number);
    for (int ii = 0; ii < interval_number; ii++) {
      interval_approx_ptrs[ii] = interval_approx[ii].data();
    }
    perturb_find_approximation_switches(index_md,
                                        k,
                                        ppw,
                                        tau,
                                        tau_sampling_[tau_actual_size - 1],
                                        ppr->tol_tau_approx,
                                        interval_number,
                                        interval_number_of.data(),
                                        interval_limit.data(),
                                        interval_approx_ptrs.data());
  }

  /** - fill the structure containing all fixed parameters, indices
      and workspaces needed by perturb_derivs */

  ppaw.index_md               = index_md;
  ppaw.index_ic               = index_ic;
  ppaw.index_k                = index_k;
  ppaw.k                      = k;
  ppaw.ppw                    = ppw;
  ppaw.ppw->inter_mode        = pba->inter_closeby;
  ppaw.ppw->last_index_back   = 0;
  ppaw.ppw->last_index_thermo = 0;

  /** - the evolver callbacks: each carries this module and ppaw */

  auto derivs = [this, &ppaw](double x, double* y, double* dy) { perturb_derivs(x, y, dy, &ppaw); };
  auto sources = [this, &ppaw](double x, double* y, double* dy, int index_x) {
    perturb_sources(x, y, dy, index_x, &ppaw);
  };
  auto print_variables = [this, &ppaw](double x, double* y, double* dy) {
    perturb_print_variables(x, y, dy, &ppaw);
  };
  auto derivs_diagonal = [this, &ppaw](double x, double* y, double* diag) {
    perturb_derivs_diagonal(x, y, diag, &ppaw);
  };
  const EvolverDiagonal diagonal = derivs_diagonal;

  /** - check whether we need to print perturbations to a file for this wavenumber */

  ppw->index_ikout = -1;
  for (index_ikout = 0; index_ikout < ppt->k_output_values_num; index_ikout++) {
    if (index_k_output_values_[index_md * ppt->k_output_values_num + index_ikout] == index_k) {
      ppw->index_ikout      = index_ikout;
      print_variables_for_k = true;
    }
  }

  /** - loop over intervals over which approximation scheme is uniform. For each interval: */

  for (index_interval = 0; index_interval < interval_number; index_interval++) {
    /** - --> (a) fix the approximation scheme */

    for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
      ppw->approx[index_ap] = interval_approx[index_interval][index_ap];
    }

    /** - --> (b) get the previous approximation scheme. If the current
        interval starts from the initial time tau_ini, the previous
        approximation is set to be a nullptr pointer, so that the
        function perturb_vector_init() knows that perturbations must
        be initialized */

    if (index_interval == 0) {
      previous_approx = nullptr;
    }
    else {
      previous_approx = interval_approx[index_interval - 1].data();
    }

    /** - --> (c) define the vector of perturbations to be integrated
        over. If the current interval starts from the initial time
        tau_ini, fill the vector with initial conditions for each
        mode. If it starts from an approximation switching point,
        redistribute correctly the perturbations from the previous to
        the new vector of perturbations. */

    perturb_vector_init(index_md,
                        index_ic,
                        k,
                        interval_limit[index_interval],
                        ppw,
                        previous_approx);

    /** - --> (d) integrate the perturbations over the current interval. */

    /* Built per call rather than once outside the thread fan-out: the options are
       a local, so there is no shared mutable controller state to establish in the
       right order any more. Only what the chosen evolver honours is set. */
    EvolverOptions options;
    options.rtol = ppr->tol_perturb_integration;
    /* Newtonian gauge cancels delta against 3aH theta/k^2 to the comoving density, (k/aH)^2
       smaller on super-horizon scales: tighten the tolerance by (k/k_ref)^2 there (#497). */
    const double k_ref_newtonian = ppr->tol_perturb_newtonian_k_over_a0H0 * pba->H0;
    if (ppt->gauge == possible_gauges::newtonian && k < k_ref_newtonian) {
      options.rtol = std::max(options.rtol * (k / k_ref_newtonian) * (k / k_ref_newtonian),
                              std::min(options.rtol, 1e-10));
    }
    options.x_sampling      = tau_sampling_.data();
    options.x_sampling_size = tau_actual_size;
    options.used_in_output  = ppw->pv->used_in_sources.data();
    options.output          = sources;
    if (print_variables_for_k) {
      options.print_variables = print_variables;
    }

    const Evolver generic_evolver =
        SelectEvolver(ppr->evolver_perturbations, options, ppr->erk_controller_config(), &diagonal);

    /* Counters are per call and unsynchronised, so collecting them is free; the
       histograms cost a log10 per step, are collected only on request, and only
       the explicit pairs report them (setting an option an evolver does not
       honour is an error). */
    EvolverStats call_stats;
    ErkHistograms call_histograms;
    options.stats = &call_stats;
    if (ppr->evolver_histograms && (ppr->evolver_perturbations == evolver_type::rkdp45 ||
                                    ppr->evolver_perturbations == evolver_type::tsit5)) {
      options.histograms = &call_histograms;
    }

    generic_evolver(derivs,
                    interval_limit[index_interval],
                    interval_limit[index_interval + 1],
                    ppw->pv->y.data(),
                    ppw->pv->pt_size,
                    options);

    /* One lock per interval rather than an atomic per step. */
    {
      std::scoped_lock guard(evolver_stats_mutex_);
      evolver_stats_.Add(call_stats);
      if (options.histograms != nullptr) {
        erk_histograms_.Add(call_histograms);
      }
    }
  }

  /** - complete the N-body-gauge gamma source. The stored k2gamma_Nb still
      lacks the -H_T_Nb'' term (the conformal-time derivative of H_T_Nb'),
      which cannot be formed analytically in the RHS because it needs the
      total shear derivative. Compute it here, output-only, as the analytic
      derivative of a cubic spline through the H_T_Nb'(tau) time series for
      this k over the integrated region [0, tau_actual_size), and subtract it
      from the partial k2gamma_Nb. */
  if (has_source_k2gamma_Nb_ && index_md == index_md_scalars_ && tau_actual_size >= 2) {
    const int n      = tau_actual_size;
    const int stride = k_size_[index_md];
    const double* HTp =
        sources_[index_md][index_ic * tp_size_[index_md] + index_tp_H_T_Nb_prime_].data();
    double* k2g = sources_[index_md][index_ic * tp_size_[index_md] + index_tp_k2gamma_Nb_].data();

    /* scratch table with columns (y=0, ddy=1, dy=2) */
    std::vector<double> work(static_cast<size_t>(n) * 3);
    for (int i = 0; i < n; i++) {
      work[i * 3 + 0] = HTp[i * stride + index_k];
    }

    array_spline_table_line_to_line(tau_sampling_.data(),
                                    n,
                                    work.data(),
                                    3,
                                    0,
                                    1,
                                    _SPLINE_EST_DERIV_);
    array_derive_spline_table_line_to_line(tau_sampling_.data(), n, work.data(), 3, 0, 1, 2);

    for (int i = 0; i < n; i++) {
      k2g[i * stride + index_k] -= work[i * 3 + 2]; /* subtract H_T_Nb'' */
    }
  }

  /** - if perturbations were printed in a file, close the file */

  //if (print_variables_for_k)
  //  fclose(ppw->perturb_output_file);

  /** - fill the source terms array with zeros for all times between
      the last integrated time tau_max and tau_today. */

  for (index_tau = tau_actual_size; index_tau < tau_size_; index_tau++) {
    for (index_tp = 0; index_tp < tp_size_[index_md]; index_tp++) {
      sources_[index_md][index_ic * tp_size_[index_md] + index_tp]
              [index_tau * k_size_[index_md] + index_k] = 0.;
    }
  }

  /** - free quantities allocated at the beginning of the routine */

  ppw->pv.reset();

  /* RAII: interval_approx, interval_limit cleaned up automatically */
}

/**
 * Fill array of strings with the name of the 'k_output_values'
 * functions (transfer functions as a function of time, for fixed
 * values of k).
 *
 * @return the error status
 */

void PerturbationsModule::perturb_prepare_k_output() {
  /* One table per mode, initial condition and k_output_values: the tasks of perturb_init
     integrate every initial condition of a wavenumber at once, so each needs its own. The
     rows name their columns as perturb_print_variables fills them; a repeated name fails
     there, in the first row. */
  k_output_tables_.assign(md_size_, {});
  for (int index_md = 0; index_md < md_size_; index_md++) {
    const char* what = (index_md == index_md_tensors_)   ? "tensor k_output_values"
                       : (index_md == index_md_vectors_) ? "vector k_output_values"
                                                         : "scalar k_output_values";
    k_output_tables_[index_md].assign(ic_size_[index_md],
                                      std::vector<OutputTable>(ppt->k_output_values_num,
                                                               OutputTable(what)));
  }
}

/**
 * For a given mode and wavenumber, find the number of intervals of
 * time between tau_ini and tau_end such that the approximation
 * scheme (and the number of perturbation equations) is uniform.
 *
 * @param index_md           Input: index of mode under consideration (scalar/.../tensor)
 * @param k                  Input: index of wavenumber
 * @param ppw                Input: pointer to perturb_workspace structure containing index values and workspaces
 * @param tau_ini            Input: initial time of the perturbation integration
 * @param tau_end            Input: final time of the perturbation integration
 * @param interval_number    Output: total number of intervals
 * @param interval_number_of Output: number of intervals with respect to each particular approximation
 * @return the error status
 */

void PerturbationsModule::perturb_find_approximation_number(
    int index_md,
    double k,
    perturb_workspace* ppw,
    double tau_ini,
    double tau_end,
    int* interval_number,
    int* interval_number_of /* interval_number_of[index_ap] (already allocated) */
) {
  /** Summary: */
  /* index running over approximations */
  int index_ap;

  /* value of a given approximation at tau_ini and tau_end */
  int flag_ini;
  int flag_end;

  /** - fix default number of intervals to one (if no approximation switch) */

  *interval_number = 1;

  /** - loop over each approximation and add the number of approximation switching times */

  for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
    perturb_approximations(index_md, k, tau_ini, ppw);

    flag_ini = ppw->approx[index_ap];

    perturb_approximations(index_md, k, tau_end, ppw);

    flag_end = ppw->approx[index_ap];

    class_test(flag_end < flag_ini,
               "For each approximation scheme, the declaration of approximation labels in the "
               "enumeration must follow chronological order, e.g: enum approx_flags {flag1, flag2, "
               "flag3} with flag1 being the initial one and flag3 the final one");

    *interval_number += flag_end - flag_ini;

    interval_number_of[index_ap] = flag_end - flag_ini + 1;
  }
}

/**
 * For a given mode and wavenumber, find the values of time at which
 * the approximation changes.
 *
 * @param index_md           Input: index of mode under consideration (scalar/.../tensor)
 * @param k                  Input: index of wavenumber
 * @param ppw                Input: pointer to perturb_workspace structure containing index values and workspaces
 * @param tau_ini            Input: initial time of the perturbation integration
 * @param tau_end            Input: final time of the perturbation integration
 * @param precision          Input: tolerance on output values
 * @param interval_number    Input: total number of intervals
 * @param interval_number_of Input: number of intervals with respect to each particular approximation
 * @param interval_limit     Output: value of time at the boundary of the intervals: tau_ini, tau_switch1, ..., tau_end
 * @param interval_approx    Output: value of approximations in each interval
 * @return the error status
 */

void PerturbationsModule::perturb_find_approximation_switches(
    int index_md,
    double k,
    perturb_workspace* ppw,
    double tau_ini,
    double tau_end,
    double precision,
    int interval_number,
    const int* interval_number_of,
    double* interval_limit, /* interval_limit[index_interval] (already allocated) */
    int** interval_approx   /* interval_approx[index_interval][index_ap] (already allocated) */
) {
  /** Summary: */

  int index_ap;
  int index_switch;
  int index_switch_tot;

  /** - write in output arrays the initial time and approximation */

  interval_limit[0] = tau_ini;

  perturb_approximations(index_md, k, tau_ini, ppw);

  for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
    interval_approx[0][index_ap] = ppw->approx[index_ap];
  }

  /** - if there are no approximation switches, just write final time and return */

  if (interval_number == 1) {
    interval_limit[1] = tau_end;
  }

  /** - if there are switches, consider approximations one after each
      other.  Find switching time by bisection. Store all switches in
      arbitrary order in array unsorted_tau_switch[ ] */

  else {
    std::vector<double> unsorted_tau_switch(interval_number - 1);

    index_switch_tot = 0;

    for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
      if (interval_number_of[index_ap] > 1) {
        int num_switch = interval_number_of[index_ap] - 1;

        double tau_min = tau_ini;

        int flag_ini = interval_approx[0][index_ap];

        for (index_switch = 0; index_switch < num_switch; index_switch++) {
          double mid = bisect_value(tau_min, tau_end, precision, [&](double m) {
            perturb_approximations(index_md, k, m, ppw);
            return ppw->approx[index_ap] > flag_ini + index_switch;
          });

          unsorted_tau_switch[index_switch_tot] = mid;
          index_switch_tot++;

          tau_min = mid;
        }
      }
    }

    class_test(index_switch_tot != (interval_number - 1),
               "bug in approximation switch search routine: should have %d = %d",
               index_switch_tot,
               interval_number - 1);

    /** - now sort interval limits in correct order */

    index_switch_tot = 1;

    while (index_switch_tot < interval_number) {
      double next_tau_switch = tau_end;
      for (index_switch = 0; index_switch < interval_number - 1; index_switch++) {
        if ((unsorted_tau_switch[index_switch] > interval_limit[index_switch_tot - 1]) &&
            (unsorted_tau_switch[index_switch] < next_tau_switch)) {
          next_tau_switch = unsorted_tau_switch[index_switch];
        }
      }
      interval_limit[index_switch_tot] = next_tau_switch;
      index_switch_tot++;
    }

    interval_limit[index_switch_tot] = tau_end;

    class_test(index_switch_tot != interval_number,
               "most probably two approximation switching time were found to be equal, which "
               "cannot be handled\n");

    /** - store each approximation in chronological order */

    for (index_switch = 1; index_switch < interval_number; index_switch++) {
      perturb_approximations(index_md,
                             k,
                             0.5 *
                                 (interval_limit[index_switch] + interval_limit[index_switch + 1]),
                             ppw);

      for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
        interval_approx[index_switch][index_ap] = ppw->approx[index_ap];

        /* check here that approximation does not go backward (remember
           that by definition the value of an approximation can only
           increase) */
        class_test(interval_approx[index_switch][index_ap] <
                       interval_approx[index_switch - 1][index_ap],
                   "The approximation with label %d is not defined correctly: it goes backward "
                   "(from %d to %d) for k=%e and between tau=%e and %e; this cannot be handled\n",
                   index_ap,
                   interval_approx[index_switch - 1][index_ap],
                   interval_approx[index_switch][index_ap],
                   k,
                   0.5 * (interval_limit[index_switch - 1] + interval_limit[index_switch]),
                   0.5 * (interval_limit[index_switch] + interval_limit[index_switch + 1]));
      }

      /* check here that more than one approximation is not switched on at a given time */
      int num_switching_at_given_time = 0;
      for (index_ap = 0; index_ap < ppw->ap_size; index_ap++) {
        if (interval_approx[index_switch][index_ap] !=
            interval_approx[index_switch - 1][index_ap]) {
          num_switching_at_given_time++;
        }
      }
      class_test(num_switching_at_given_time != 1,
                 "for k=%e, at tau=%g, you switch %d approximations at the same time, this cannot "
                 "be handled. Usually happens in two cases: triggers for different approximations "
                 "coincide, or one approx is reversible\n",
                 k,
                 interval_limit[index_switch],
                 num_switching_at_given_time);

      if (ppt->perturbations_verbose > 2) {
        if (_scalars_) {
          if ((interval_approx[index_switch - 1][ppw->index_ap_tca] == static_cast<int>(tca_on)) &&
              (interval_approx[index_switch][ppw->index_ap_tca] == static_cast<int>(tca_off))) {
            fprintf(stdout,
                    "Mode k=%e: will switch off tight-coupling approximation at tau=%e\n",
                    k,
                    interval_limit[index_switch]);
          }
          //fprintf(stderr,"Mode k=%e: will switch off tight-coupling approximation at tau=%e\n",k,interval_limit[index_switch]);  //TBC

          if ((interval_approx[index_switch - 1][ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
              (interval_approx[index_switch][ppw->index_ap_rsa] == static_cast<int>(rsa_on))) {
            fprintf(stdout,
                    "Mode k=%e: will switch on radiation streaming approximation at tau=%e\n",
                    k,
                    interval_limit[index_switch]);
          }

          if (all_species_.contains("IDM_DR_IDR")) {
            if ((interval_approx[index_switch - 1][ppw->index_ap_rsa_idr] ==
                 static_cast<int>(rsa_idr_off)) &&
                (interval_approx[index_switch][ppw->index_ap_rsa_idr] ==
                 static_cast<int>(rsa_idr_on))) {
              fprintf(stdout,
                      "Mode k=%e: will switch on dark radiation streaming approximation at "
                      "tau=%e\n",
                      k,
                      interval_limit[index_switch]);
            }
          }

          if (all_species_.contains("IDM_DR_IDR")) {
            if ((interval_approx[index_switch - 1][ppw->index_ap_tca_idm_dr] ==
                 static_cast<int>(tca_idm_dr_on)) &&
                (interval_approx[index_switch][ppw->index_ap_tca_idm_dr] ==
                 static_cast<int>(tca_idm_dr_off))) {
              fprintf(stdout,
                      "Mode k=%e: will switch off dark tight-coupling approximation at tau=%e\n",
                      k,
                      interval_limit[index_switch]);
            }
          }

          for (size_t i = 0; i < all_species_.size(); ++i) {
            for (int which = 0; which < all_species_[i]->ApproximationCount(); ++which) {
              const int slot = ppw->species_approx_index[i] + which;
              if (interval_approx[index_switch][slot] != interval_approx[index_switch - 1][slot]) {
                fprintf(stdout,
                        "Mode k=%e: %s will switch its approximation %d to regime %d at tau=%e\n",
                        k,
                        all_species_[i]->name().c_str(),
                        which,
                        interval_approx[index_switch][slot],
                        interval_limit[index_switch]);
              }
            }
          }

          if (!resolved_.ur.empty()) {
            if ((interval_approx[index_switch - 1][ppw->index_ap_ufa] ==
                 static_cast<int>(ufa_off)) &&
                (interval_approx[index_switch][ppw->index_ap_ufa] == static_cast<int>(ufa_on))) {
              fprintf(stdout,
                      "Mode k=%e: will switch on ur fluid approximation at tau=%e\n",
                      k,
                      interval_limit[index_switch]);
            }
          }
          if (all_species_.has_ncdm()) {
            if ((interval_approx[index_switch - 1][ppw->index_ap_ncdmfa] ==
                 static_cast<int>(ncdmfa_off)) &&
                (interval_approx[index_switch][ppw->index_ap_ncdmfa] ==
                 static_cast<int>(ncdmfa_on))) {
              fprintf(stdout,
                      "Mode k=%e: will switch on ncdm fluid approximation at tau=%e\n",
                      k,
                      interval_limit[index_switch]);
            }
          }
        }

        if (_tensors_) {
          if ((interval_approx[index_switch - 1][ppw->index_ap_tca] == static_cast<int>(tca_on)) &&
              (interval_approx[index_switch][ppw->index_ap_tca] == static_cast<int>(tca_off))) {
            fprintf(stdout,
                    "Mode k=%e: will switch off tight-coupling approximation for tensors at "
                    "tau=%e\n",
                    k,
                    interval_limit[index_switch]);
          }

          if ((interval_approx[index_switch - 1][ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
              (interval_approx[index_switch][ppw->index_ap_rsa] == static_cast<int>(rsa_on))) {
            fprintf(stdout,
                    "Mode k=%e: will switch on radiation streaming approximation for tensors at "
                    "tau=%e\n",
                    k,
                    interval_limit[index_switch]);
          }
        }
      }
    }

    /* RAII: unsorted_tau_switch cleaned up automatically */

    perturb_approximations(index_md, k, tau_end, ppw);
  }
}

/**
 * Initialize the field '-->pv' of a perturb_workspace structure, which
 * is a perturb_vector structure. This structure contains indices and
 * values of all quantities which need to be integrated with respect
 * to time (and only them: quantities fixed analytically or obeying
 * constraint equations are NOT included in this vector). This routine
 * distinguishes between two cases:
 *
 * --> the input pa_old is set to the nullptr pointer:
 *
 * This happens when we start integrating over a new wavenumber and we
 * want to set initial conditions for the perturbations. Then, it is
 * assumed that ppw-->pv is not yet allocated. This routine allocates
 * it, defines all indices, and then fills the vector ppw-->pv-->y with
 * the initial conditions defined in perturb_initial_conditions.
 *
 * --> the input pa_old is not set to the nullptr pointer and describes
 * some set of approximations:
 *
 * This happens when we need to change approximation scheme while
 * integrating over a given wavenumber. The new approximation
 * described by ppw-->pa is then different from pa_old. Then, this
 * routine allocates a new vector with a new size and new index
 * values; it fills this vector with initial conditions taken from the
 * previous vector passed as an input in ppw-->pv, and eventually with
 * some analytic approximations for the new variables appearing at
 * this time; then the new vector comes in replacement of the old one,
 * which is freed.
 *
 * @param index_md Input: index of mode under consideration (scalar/.../tensor)
 * @param index_ic   Input: index of initial condition under consideration (ad, iso...)
 * @param k          Input: wavenumber
 * @param tau        Input: conformal time
 * @param ppw        Input/Output: workspace containing in input the approximation scheme, the background/thermodynamics/metric quantities, and eventually the previous vector y; and in output the new vector y.
 * @param pa_old     Input: nullptr is we need to set y to initial conditions for a new wavenumber; points towards a perturb_approximations if we want to switch of approximation.
 * @return the error status
 */

void PerturbationsModule::perturb_vector_init(
    int index_md,
    int index_ic,
    double k,
    double tau,
    perturb_workspace*
        ppw, /* ppw->pv unallocated if pa_old = nullptr, allocated and filled otherwise */
    const int* pa_old) {
  /** Summary: */

  /** - allocate a new perturb_vector structure to which ppw-->pv will point at the end of the routine */

  auto ppv = std::make_unique<perturb_vector>();

  // Create per-species layouts, one per all_species_ entry, in iteration order.
  ppv->species_layouts.reserve(all_species_.size());
  for (size_t i = 0; i < all_species_.size(); ++i) {
    ppv->species_layouts.push_back(all_species_[i]->CreatePerturbLayout());
  }

  // Hot-path: resolve the always-present photon/baryon layouts once per pv
  // (non-owning, base-typed views into species_layouts).
  ppv->photon_layout = ppv->species_layouts[all_species_.photons_index()].get();
  ppv->baryon_layout = ppv->species_layouts[all_species_.baryons_index()].get();
  if (resolved_.cdm_index < all_species_.size()) {
    ppv->cdm_layout = ppv->species_layouts[resolved_.cdm_index].get();
  }
  assert(ppv->photon_layout && ppv->baryon_layout);

  /** - define all indices in this new vector (depends on approximation scheme, described by the input structure ppw-->pa) */

  int index_pt = 0;

  if (_scalars_) {
    /* Per-species perturbation registration — single dispatch loop.
       Each species reads its own ppr->l_max_* values and fills its layout.
       Composites (IDM_DR_IDR, IDM_DRMD_IDR_DRMD, DCDM_DR, DNCDM_DR) register
       all children at their lex position in all_species_. */
    {
      /* Keep scalar fields last in active_species. In Newtonian gauge their
         StressEnergy() reconstructs psi from the accumulated total shear, and
         a canonical scalar field contributes no shear of its own. Keeping the
         y/layout registration below in all_species_ order preserves the
         parallel species_layouts indexing; only the dispatch view is ordered. */
      std::vector<perturb_vector::ActiveSpecies> scalar_active_species;
      for (size_t i = 0; i < all_species_.size(); ++i) {
        const int before = index_pt;
        all_species_.get(i)->RegisterPerturbationIndices(*ppv->species_layouts[i],
                                                         ppv.get(),
                                                         ppr,
                                                         index_pt,
                                                         ppw,
                                                         static_cast<int>(ppt->gauge));
        if (index_pt > before) {
          perturb_vector::ActiveSpecies active{all_species_[i], ppv->species_layouts[i].get()};
          if (dynamic_cast<const ScalarFieldSpecies*>(all_species_[i])) {
            scalar_active_species.push_back(active);
          }
          else {
            ppv->active_species.push_back(active);
          }
        }
      }
      ppv->active_species.insert(ppv->active_species.end(),
                                 scalar_active_species.begin(),
                                 scalar_active_species.end());
    }

    /* Source-dispatch view: the species that emit a per-species transfer source
       (k-independent membership precomputed in species_emits_source_), paired
       with this pv's layouts. Empty without dTk/mTk/k_output. */
    {
      for (size_t i = 0; i < all_species_.size(); ++i) {
        if (species_emits_source_[i]) {
          ppv->source_species.push_back({all_species_[i], ppv->species_layouts[i].get()});
        }
      }
    }

    /* perturbed_recombination — owned by the module (extension of the
       baryon-photon system, not a standalone species). Indices defined
       once TCA is off. */
    if ((ppt->has_perturbed_recombination) &&
        (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
      class_define_index(ppv->index_pt_perturbed_recombination_delta_temp, true, index_pt, 1);
      class_define_index(ppv->index_pt_perturbed_recombination_delta_chi, true, index_pt, 1);
    }

    /* metric (only quantities to be integrated, not those obeying constraint equations) */

    /* metric perturbation eta of synchronous gauge */
    class_define_index(ppv->index_pt_eta, ppt->gauge == possible_gauges::synchronous, index_pt, 1);

    /* metric perturbation phi of newtonian gauge ( we could fix it
       using Einstein equations as a constraint equation for phi, but
       integration is numerically more stable if we actually evolve
       phi) */
    class_define_index(ppv->index_pt_phi, ppt->gauge == possible_gauges::newtonian, index_pt, 1);
  }

  if (_vectors_) {
    /* Per-species vector-mode registration. */
    {
      for (size_t i = 0; i < all_species_.size(); ++i) {
        const int before = index_pt;
        all_species_.get(i)->RegisterVectorPerturbationIndices(*ppv->species_layouts[i],
                                                               ppv.get(),
                                                               ppr,
                                                               index_pt,
                                                               ppw,
                                                               static_cast<int>(ppt->gauge));
        if (index_pt > before) {
          ppv->active_species.push_back({all_species_[i], ppv->species_layouts[i].get()});
        }
      }
    }

    /* Vector relativistic-neutrino hierarchy (ur, and ncdm in the massless approximation), owned
       by pv like the tensor one. Not evolved under radiation streaming: class_public v3.4.0 drops
       it there, since it otherwise keeps the late-time integration slow. */
    if (evolve_vector_ur_ && (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off))) {
      auto& ur_lay  = ppv->vector_ur_layout;
      ur_lay.size   = resolved_.photons->VectorFreeStreamingSize(ppr->l_max_ur_vec);
      ur_lay.idx    = index_pt;
      index_pt     += ur_lay.size;
    }

    /** - (a) the metric perturbation V, in both gauges (the synchronous gauge shifts only the
        velocities: v_sync = v_newt - V, text after eq. 2.5 of 2410.03612) */
    class_define_index(ppv->index_pt_V, true, index_pt, 1);
  }

  if (_tensors_) {
    /* Unified per-species tensor-mode registration — unconditional dispatch loop.
       Each species self-gates: NCDMBaseSpecies::RegisterTensorPerturbationIndices
       early-returns when ppt_->tensor_method != tm_exact, so no module-side
       type check is needed. */
    {
      for (size_t i = 0; i < all_species_.size(); ++i) {
        const int before = index_pt;
        all_species_.get(i)->RegisterTensorPerturbationIndices(*ppv->species_layouts[i],
                                                               ppv.get(),
                                                               ppr,
                                                               index_pt,
                                                               ppw,
                                                               static_cast<int>(ppt->gauge));
        if (index_pt > before) {
          ppv->active_species.push_back({all_species_[i], ppv->species_layouts[i].get()});
        }
      }
    }

    /* Tensor relativistic-neutrino hierarchy (massless ur or massless-approximated
       ncdm). Owned by pv, not a species: register its slots directly. Same slot
       order/count as the former UR registration, so y-vector layout is unchanged. */
    if (evolve_tensor_ur_) {
      auto& ur_lay     = ppv->tensor_ur_layout;
      ur_lay.l_max     = ppr->l_max_ur;
      ur_lay.idx_delta = index_pt++;
      ur_lay.idx_theta = index_pt++;
      ur_lay.idx_shear = index_pt++;
      if (ur_lay.l_max >= 3) {
        ur_lay.idx_l3  = index_pt;
        index_pt      += ur_lay.l_max - 2;  // l3, l4, ..., l_max
      }
    }

    /** - (b) metric perturbation h is a propagating degree of freedom, so h and hdot are included
        in the vector of ordinary perturbations, no in that of metric perturbations */

    class_define_index(ppv->index_pt_gw,
                       true,
                       index_pt,
                       1); /* tensor metric perturbation h (gravitational waves) */
    class_define_index(ppv->index_pt_gwdot, true, index_pt, 1); /* its time-derivative */
  }

  ppv->pt_size = index_pt;

  /** - allocate vectors for storing the values of all these
      quantities and their time-derivatives at a given time */

  ppv->y.assign(ppv->pt_size, 0.0);
  ppv->dy.resize(ppv->pt_size);
  ppv->used_in_sources.resize(ppv->pt_size);

  /** - specify which perturbations are needed in the evaluation of source terms */

  /* take all of them by default */
  for (index_pt = 0; index_pt < ppv->pt_size; index_pt++) {
    ppv->used_in_sources[index_pt] = 1;
  }

  /* Per-species MarkUsedInSources: each species marks its approximation-irrelevant
     slots as false (omitting perturbations in this list does not change results,
     it only saves evaluation time). Scalar mode only — tensor/vector masking is
     handled by the _tensors_ / _vectors_ blocks below. */
  if (_scalars_) {
    for (size_t i = 0; i < all_species_.size(); ++i) {
      all_species_[i]->MarkUsedInSources(*ppv->species_layouts[i],
                                         ppw,
                                         ppv->used_in_sources.data());
    }
  }

  if (_tensors_) {
    for (size_t i = 0; i < all_species_.size(); ++i) {
      all_species_[i]->MarkTensorUsedInSources(*ppv->species_layouts[i],
                                               ppw,
                                               ppv->used_in_sources.data());
    }
    /* gw is a metric slot, not a species — module-owned. */
    ppv->used_in_sources[ppv->index_pt_gw] = 0;
  }

  /** - case of setting initial conditions for a new wavenumber */

  if (pa_old == nullptr) {
    if (ppt->perturbations_verbose > 2) {
      fprintf(stdout, "Mode k=%e: initializing vector at tau=%e\n", k, tau);
    }

    if (_scalars_) {
      /** - --> (a) check that current approximation scheme is consistent
          with initial conditions */

      class_test(ppw->approx[ppw->index_ap_rsa] == (int) rsa_on,
                 "scalar initial conditions assume radiation streaming approximation turned off");

      if (all_species_.contains("IDM_DR_IDR")) {
        class_test(ppw->approx[ppw->index_ap_rsa_idr] == (int) rsa_idr_on,
                   "scalar initial conditions assume dark radiation approximation turned off");
      }

      /* we do not need to do a check for tca_idm_dr, as the initial conditions are consistent with any tca_idm_dr */

      if (!resolved_.ur.empty()) {
        class_test(ppw->approx[ppw->index_ap_ufa] == (int) ufa_on,
                   "scalar initial conditions assume ur fluid approximation turned off");
      }

      if (all_species_.has_ncdm()) {
        class_test(ppw->approx[ppw->index_ap_ncdmfa] == (int) ncdmfa_on,
                   "scalar initial conditions assume ncdm fluid approximation turned off");
      }

      class_test(ppw->approx[ppw->index_ap_tca] == (int) tca_off,
                 "scalar initial conditions assume tight-coupling approximation turned on");
    }

    if (_vectors_) {
      class_test(ppw->approx[ppw->index_ap_tca] == (int) tca_off,
                 "vector initial conditions assume tight-coupling approximation turned on");

      class_test(ppw->approx[ppw->index_ap_rsa] == (int) rsa_on,
                 "vector initial conditions assume radiation streaming approximation turned off");
    }

    if (_tensors_) {
      class_test(ppw->approx[ppw->index_ap_tca] == (int) tca_off,
                 "tensor initial conditions assume tight-coupling approximation turned on");

      class_test(ppw->approx[ppw->index_ap_rsa] == (int) rsa_on,
                 "tensor initial conditions assume radiation streaming approximation turned off");
    }

    /** - --> (b) let ppw-->pv points towards the perturb_vector structure
        that we just created */

    ppw->pv = std::move(ppv);

    /** - --> (c) fill the vector ppw-->pv-->y with appropriate initial conditions */

    perturb_initial_conditions(index_md, index_ic, k, tau, ppw);
  }

  /** - case of switching approximation while a wavenumber is being integrated */

  else {
    // Dispatch per-species CopyPerturbationsAcrossSwitch. Each migrated species
    // performs its own slot-by-slot copy or non-trivial migration (NCDM fa-collapse).
    {
      PerturbSwitchContext switch_ctx;
      switch_ctx.k          = k;
      switch_ctx.a          = ppw->pvecback[background_module_->index_bg_a_];
      switch_ctx.pvecback   = ppw->pvecback.data();
      switch_ctx.ppw        = ppw;
      switch_ctx.old_approx = pa_old;
      for (size_t i = 0; i < all_species_.size(); ++i) {
        all_species_[i]->CopyPerturbationsAcrossSwitch(*ppw->pv->species_layouts[i],
                                                       *ppv->species_layouts[i],
                                                       ppw->pv->y.data(),
                                                       ppv->y.data(),
                                                       switch_ctx);
      }
    }

    /** - --> (a) for the scalar mode: */

    if (_scalars_) {
      /** - ---> (a.1.) check that the change of approximation scheme makes
          sense (note: before calling this routine there is already a
          check that we wish to change only one approximation flag at
          a time) */

      class_test((pa_old[ppw->index_ap_tca] == (int) tca_off) &&
                     (ppw->approx[ppw->index_ap_tca] == (int) tca_on),
                 "at tau=%g: the tight-coupling approximation can be switched off, not on",
                 tau);

      if (all_species_.contains("IDM_DR_IDR")) {
        class_test((pa_old[ppw->index_ap_tca_idm_dr] == (int) tca_idm_dr_off) &&
                       (ppw->approx[ppw->index_ap_tca_idm_dr] == (int) tca_idm_dr_on),
                   "at tau=%g: the dark tight-coupling approximation can be switched off, not on",
                   tau);
      }

      /** - ---> (a.2.) some variables (b, cdm, fld, ...) are not affected by
          any approximation. They need to be reconducted whatever
          the approximation switching is. These are handled generically by the
          per-species CopyPerturbationsAcrossSwitch dispatch above (DCDM_DR's dcdm
          + DR hierarchies included). Below we will treat other variables case by
          case. */

      if (ppt->gauge == possible_gauges::synchronous) {
        ppv->y[ppv->index_pt_eta] = ppw->pv->y[ppw->pv->index_pt_eta];
      }

      if (ppt->gauge == possible_gauges::newtonian) {
        ppv->y[ppv->index_pt_phi] = ppw->pv->y[ppw->pv->index_pt_phi];
      }

      /* -- case of switching off tight coupling
         approximation. Provide correct initial conditions to new set
         of variables */

      if ((pa_old[ppw->index_ap_tca] == static_cast<int>(tca_on)) &&
          (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout, "Mode k=%e: switch off tight-coupling approximation at tau=%e\n", k, tau);
        }

        const auto& new_g_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(
            *ppv->photon_layout);
        resolved_.photons
            ->StartScalarHierarchy(new_g_lay,
                                   ppv->y.data(),
                                   k,
                                   ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_],
                                   ppw);

        /* perturbed recombination */
        /* the initial conditions are set when tca is switched off (current block) */
        if (ppt->has_perturbed_recombination) {
          const size_t b_pr_i  = all_species_.index_of("Baryons");
          const auto& b_pr_lay = static_cast<const BaryonsSpecies::PerturbLayout&>(
              *ppv->species_layouts[b_pr_i]);
          ppv->y[ppv->index_pt_perturbed_recombination_delta_temp] = 1. / 3. *
                                                                     ppv->y[b_pr_lay.idx_delta];
          ppv->y[ppv->index_pt_perturbed_recombination_delta_chi]  = 0.;
        }

      }  // end of block tca ON -> tca OFF

      /* perturbed recombination */
      /* For any other transition in the approximation scheme, we should just copy the value of the perturbations, provided tca is already off (otherwise the indices are not yet allocated). For instance, we do not want to copy the values in the (k,tau) region where both UFA and TCA are engaged.*/

      if ((ppt->has_perturbed_recombination) &&
          (pa_old[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
        ppv->y[ppv->index_pt_perturbed_recombination_delta_temp] =
            ppw->pv->y[ppw->pv->index_pt_perturbed_recombination_delta_temp];
        ppv->y[ppv->index_pt_perturbed_recombination_delta_chi] =
            ppw->pv->y[ppw->pv->index_pt_perturbed_recombination_delta_chi];
      }

      /* -- case of switching on radiation streaming
         approximation. Provide correct initial conditions to new set
         of variables */

      if ((pa_old[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
          (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout,
                  "Mode k=%e: switch on radiation streaming approximation at tau=%e with "
                  "Omega_r=%g\n",
                  k,
                  tau,
                  ppw->pvecback[background_module_->index_bg_Omega_r_]);
        }
      }

      /* -- case of switching on ur fluid
         approximation. Provide correct initial conditions to new set
         of variables */

      if (!resolved_.ur.empty()) {
        if ((pa_old[ppw->index_ap_ufa] == static_cast<int>(ufa_off)) &&
            (ppw->approx[ppw->index_ap_ufa] == static_cast<int>(ufa_on))) {
          if (ppt->perturbations_verbose > 2) {
            fprintf(stdout, "Mode k=%e: switch on ur fluid approximation at tau=%e\n", k, tau);
          }
        }
      }

      /* Case of switching on rsa for interacting dark radiation */
      if (all_species_.contains("IDM_DR_IDR")) {
        if ((pa_old[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_off)) &&
            (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on))) {
          if (ppt->perturbations_verbose > 2) {
            fprintf(stdout,
                    "Mode k=%e: switch on dark radiation approximation at tau=%e\n",
                    k,
                    tau);
          }
        }
      }

      if (all_species_.contains("IDM_DR_IDR")) {
        /* Case of switching off interacting dark radiation tight coupling approximation */

        if ((pa_old[ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_on)) &&
            (ppw->approx[ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_off))) {
          if (ppt->perturbations_verbose > 2) {
            fprintf(stdout,
                    "Mode k=%e: switch off dark tight coupling approximation at tau=%e\n",
                    k,
                    tau);
          }

          /* idr is always free streaming if tca_idm_dr is on */
          auto& idm_dr_idr = static_cast<IDM_DR_IDR_Species&>(*all_species_.at("IDM_DR_IDR"));
          if (idm_dr_idr.idr().idr_nature() == idr_free_streaming) {
            const size_t idr_swi    = all_species_.index_of("IDM_DR_IDR");
            const auto& old_idr_lay = IDM_DR_IDR_Species::idr_layout(
                *ppw->pv->species_layouts[idr_swi]);
            const auto& new_idr_lay = IDM_DR_IDR_Species::idr_layout(
                *ppv->species_layouts[idr_swi]);
            ppv->y[new_idr_lay.idx_shear] =
                idm_dr_idr.idr().TcaShearIdr(old_idr_lay, ppw->pv->y.data(), ppw);
            ppv->y[new_idr_lay.idx_l3] =
                6. / 7. * k * ppv->y[new_idr_lay.idx_shear] /
                ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] /
                idm_dr_idr.idr().alpha_idm_dr()[1];
          }
        }
      }

      /* -- case of switching on ncdm fluid
         approximation. Provide correct initial conditions to new set
         of variables */

      if (all_species_.has_ncdm()) {
        if ((pa_old[ppw->index_ap_ncdmfa] == static_cast<int>(ncdmfa_off)) &&
            (ppw->approx[ppw->index_ap_ncdmfa] == static_cast<int>(ncdmfa_on))) {
          if (ppt->perturbations_verbose > 2) {
            fprintf(stdout, "Mode k=%e: switch on ncdm fluid approximation at tau=%e\n", k, tau);
          }
        }
      }
    }

    /** - --> (b) for the vector mode */

    if (_vectors_) {
      /** - ---> (b.1.) check that the change of approximation scheme makes
          sense (note: before calling this routine there is already a
          check that we wish to change only one approximation flag at
          a time) */

      class_test((pa_old[ppw->index_ap_tca] == (int) tca_off) &&
                     (ppw->approx[ppw->index_ap_tca] == (int) tca_on),
                 "at tau=%g: the tight-coupling approximation can be switched off, not on",
                 tau);

      /** - ---> (b.2.) V and the baryon slot are not affected by any approximation, nor is the ur
          hierarchy while it is evolved on both sides. */

      ppv->y[ppv->index_pt_V] = ppw->pv->y[ppw->pv->index_pt_V];

      const auto& b_old = static_cast<const BaryonsSpecies::PerturbLayout&>(
          *ppw->pv->baryon_layout);
      const auto& b_new = static_cast<const BaryonsSpecies::PerturbLayout&>(*ppv->baryon_layout);
      ppv->y[b_new.idx_theta] = ppw->pv->y[b_old.idx_theta];

      const auto& ur_old = ppw->pv->vector_ur_layout;
      const auto& ur_new = ppv->vector_ur_layout;
      if ((ur_old.idx >= 0) && (ur_new.idx >= 0)) {
        for (int i = 0; i < ur_new.size; i++) {
          ppv->y[ur_new.idx + i] = ppw->pv->y[ur_old.idx + i];
        }
      }

      /* -- case of switching off tight coupling approximation. Under tight coupling the baryon
         slot holds the velocity of the tight-coupled fluid, v_fl = (v_g + R v_b)/(1 + R) with
         R = 3 rho_b/(4 rho_g), and the slip v_b - v_g is tca_slip_vector (2410.03612 eqs. 2.31,
         2.34, 2.36): hand the baryons and the photon hierarchy their own velocities. */

      if ((pa_old[ppw->index_ap_tca] == static_cast<int>(tca_on)) &&
          (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout,
                  "Mode k=%e: switch off tight-coupling approximation at tau=%e for vector modes\n",
                  k,
                  tau);
        }
        background_module_->background_at_tau(tau,
                                              pba->normal_info,
                                              pba->inter_normal,
                                              &(ppw->last_index_back),
                                              ppw->pvecback.data());
        const double R          = 3. / 4. * all_species_.baryons().Rho(ppw->pvecback.data()) /
                                  all_species_.photons().Rho(ppw->pvecback.data());
        const double v_fl       = ppw->pv->y[b_old.idx_theta];
        const double slip       = ppw->tca_slip_vector;
        ppv->y[b_new.idx_theta] = v_fl + slip / (1. + R);
        resolved_.photons->StartVectorHierarchy(static_cast<const PhotonsSpecies::PerturbLayout&>(
                                                    *ppv->photon_layout),
                                                ppv->y.data(),
                                                PhotonsSpecies::VectorState{v_fl -
                                                                                R / (1. + R) * slip,
                                                                            ppw->tca_T2_vector});
      }

      /* -- case of switching on radiation streaming approximation: the photons and the ur
         hierarchy are no longer evolved, nothing to hand over */

      if ((pa_old[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
          (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout,
                  "Mode k=%e: switch on radiation streaming approximation at tau=%e with "
                  "Omega_r=%g\n",
                  k,
                  tau,
                  ppw->pvecback[background_module_->index_bg_Omega_r_]);
        }
      }
    }

    /** - --> (c) for the tensor mode */

    if (_tensors_) {
      /** - ---> (c.1.) check that the change of approximation scheme makes
          sense (note: before calling this routine there is already a
          check that we wish to change only one approximation flag at
          a time) */

      class_test((pa_old[ppw->index_ap_tca] == (int) tca_off) &&
                     (ppw->approx[ppw->index_ap_tca] == (int) tca_on),
                 "at tau=%g: the tight-coupling approximation can be switched off, not on",
                 tau);

      /** - ---> (c.2.) some variables (gw, gwdot, ...) are not affected by
          any approximation. They need to be reconducted whatever
          the approximation switching is. We treat them here. Below
          we will treat other variables case by case. */

      ppv->y[ppv->index_pt_gw] = ppw->pv->y[ppw->pv->index_pt_gw];

      ppv->y[ppv->index_pt_gwdot] = ppw->pv->y[ppw->pv->index_pt_gwdot];

      if (evolve_tensor_ur_) {
        /* relativistic-neutrino tensor hierarchy (pv-owned) */
        const auto& old_ur_lay       = ppw->pv->tensor_ur_layout;
        const auto& new_ur_lay       = ppv->tensor_ur_layout;
        ppv->y[new_ur_lay.idx_delta] = ppw->pv->y[old_ur_lay.idx_delta];
        ppv->y[new_ur_lay.idx_theta] = ppw->pv->y[old_ur_lay.idx_theta];
        ppv->y[new_ur_lay.idx_shear] = ppw->pv->y[old_ur_lay.idx_shear];
        ppv->y[new_ur_lay.idx_l3]    = ppw->pv->y[old_ur_lay.idx_l3];
        for (int l = 4; l <= new_ur_lay.l_max; l++) {
          ppv->y[new_ur_lay.idx_delta + l] = ppw->pv->y[old_ur_lay.idx_delta + l];
        }
      }

      /* -- case of switching off tight coupling
         approximation. Provide correct initial conditions to new set
         of variables */

      if ((pa_old[ppw->index_ap_tca] == static_cast<int>(tca_on)) &&
          (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout, "Mode k=%e: switch off tight-coupling approximation at tau=%e\n", k, tau);
        }

        /* Hand the exact hierarchy the state tight coupling was standing in for. */
        /* gw'' from the last Einstein evaluation, which is at (or within one
           rejected step of) this switch time. It only enters the first-order
           correction, so an error in it is second order. */
        const double dkappa = ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];
        const double drift =
            PhotonsSpecies::TensorTcaDrift(ppw->pv->y[ppw->pv->index_pt_gwdot],
                                           dkappa,
                                           ppw->pvecmetric[ppw->index_mt_gw_prime_prime],
                                           ppw->pvecthermo[thermodynamics_module_
                                                               ->index_th_ddkappa_]);
        const PhotonsSpecies::TensorTcaClosure tca =
            PhotonsSpecies::TensorTightCoupling(ppw->pv->y[ppw->pv->index_pt_gwdot], dkappa, drift);
        resolved_.photons->StartTensorHierarchy(static_cast<const PhotonsSpecies::PerturbLayout&>(
                                                    *ppv->photon_layout),
                                                ppv->y.data(),
                                                tca);
      }

      /* -- case of switching on radiation streaming
         approximation. Provide correct initial conditions to new set
         of variables */

      if ((pa_old[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
          (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on))) {
        if (ppt->perturbations_verbose > 2) {
          fprintf(stdout,
                  "Mode k=%e: switch on radiation streaming approximation at tau=%e with "
                  "Omega_r=%g\n",
                  k,
                  tau,
                  ppw->pvecback[background_module_->index_bg_Omega_r_]);
        }
      }
    }

    /** - --> (d) let ppw-->pv point towards the perturb_vector structure
        that we just created; the move-assignment frees the previous one */

    ppw->pv = std::move(ppv);
  }
}

/**
 * 8piG/3 times the matter, radiation and free-streaming radiation densities at an early time: photons and
 * baryons seed rho_r and rho_m, every other species is counted by its energy type, a mixed one (ncdm leaving
 * the relativistic regime) split by its pressure, dark energy left out. Shared by the initial conditions and
 * by the start time of the non-adiabatic modes, so both use the same om = a rho_m / sqrt(rho_r).
 */
PerturbationsModule::EarlyDensities PerturbationsModule::early_densities(
    const double* pvecback) const {
  EarlyDensities d{all_species_.baryons().Rho(pvecback), all_species_.photons().Rho(pvecback), 0.};
  for (const auto& [name, sp] : all_species_) {
    if (name == "Photons" || name == "Baryons") {
      continue;
    }
    const double rho = sp->Rho(pvecback);
    switch (sp->energy_type()) {
      case BaseSpecies::EnergyType::Matter:
        d.rho_m += rho;
        break;
      case BaseSpecies::EnergyType::Radiation:
        d.rho_r += rho;
        break;
      case BaseSpecies::EnergyType::Other:
        // Mixed (e.g. NCDM semi-relativistic): split by equation of state
        d.rho_r += 3. * sp->P(pvecback);
        d.rho_m += rho - 3. * sp->P(pvecback);
        break;
      default:  // DarkEnergy: no rho_r/rho_m contribution
        break;
    }
    d.rho_nu += sp->FreestreamingRho(pvecback);
  }
  return d;
}

double PerturbationsModule::relativistic_hierarchy_rho(const double* pvecback,
                                                       bool with_massless_ncdm) const {
  double rho = 0.;
  for (const BaseSpecies* sp : resolved_.ur) {
    rho += sp->Rho(pvecback);
  }
  if (with_massless_ncdm && all_species_.has_ncdm()) {
    for (const auto& sp : all_species_) {
      rho += sp->MasslessRelativisticRho(pvecback);
    }
  }
  return rho;
}

PerturbationsModule::VectorTca PerturbationsModule::vector_tight_coupling(
    const double* y, double k, const perturb_workspace* ppw) const {
  const double* pvecback = ppw->pvecback.data();
  const double a         = pvecback[background_module_->index_bg_a_];
  const double aH        = a * pvecback[background_module_->index_bg_H_];
  const double dkappa    = ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];
  const double R         = 3. / 4. * all_species_.baryons().Rho(pvecback) /
                           all_species_.photons().Rho(pvecback);
  const double kappa0_2  = _SQRT3_ * sqrt(std::max(k * k - 2. * pba->K, 0.));
  const double V         = y[ppw->pv->index_pt_V];
  const double v_slot =
      y[static_cast<const BaryonsSpecies::PerturbLayout&>(*ppw->pv->baryon_layout).idx_theta];
  const bool newtonian = (ppt->gauge == possible_gauges::newtonian);
  const double v_newt  = v_slot + (newtonian ? 0. : V);
  const double v_sync  = v_slot - (newtonian ? V : 0.);
  VectorTca t;
  t.T2   = 4. / 9. * kappa0_2 / dkappa * v_newt;
  t.slip = -R / (1. + R) / dkappa * (aH * v_sync - kappa0_2 / 5. * t.T2);
  return t;
}

PerturbationsModule::VectorPhotonBaryonState PerturbationsModule::vector_photon_baryon_state(
    const double* y, double k, const perturb_workspace* ppw) const {
  VectorPhotonBaryonState st;
  const double theta_slot =
      y[static_cast<const BaryonsSpecies::PerturbLayout&>(*ppw->pv->baryon_layout).idx_theta];

  if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
    /* free streaming: the photon multipoles average out in the Newtonian frame (Theta_l = 0 for
       l >= 1, 2410.03612 figure 3), so Theta_1 = -V in the synchronous one */
    st.theta_g = (ppt->gauge == possible_gauges::synchronous) ? -y[ppw->pv->index_pt_V] : 0.;
    st.theta_b = theta_slot;
    return st;
  }

  if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on)) {
    /* the baryon slot holds the tight-coupled fluid; the velocities follow from the slip
       (2410.03612 section 2.2.4), the quadrupole from eq. 3.32, and P = Theta_2/4 */
    const double R      = 3. / 4. * all_species_.baryons().Rho(ppw->pvecback.data()) /
                          all_species_.photons().Rho(ppw->pvecback.data());
    const VectorTca tca = vector_tight_coupling(y, k, ppw);
    const double slip   = tca.slip;
    st.theta_g          = theta_slot - R / (1. + R) * slip;
    st.theta2_g         = tca.T2;
    st.P                = (st.theta2_g - _SQRT6_ * PhotonsSpecies::VectorTcaE2(st.theta2_g)) / 10.;
    st.theta_b          = theta_slot + slip / (1. + R);
    return st;
  }

  const auto& g_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(*ppw->pv->photon_layout);
  st.theta_g        = resolved_.photons->VectorDipole(g_lay, y);
  st.theta2_g       = resolved_.photons->VectorQuadrupole(g_lay, y);
  st.P              = resolved_.photons->VectorPolarisationSource(g_lay, y);
  st.theta_b        = theta_slot;
  return st;
}

/**
 * For each mode, wavenumber and initial condition, this function
 * initializes in the vector all values of perturbed variables (in a
 * given gauge). It is assumed here that all values have previously been
 * set to zero, only non-zero values are set here.
 *
 * @param index_md   Input: index of mode under consideration (scalar/.../tensor)
 * @param index_ic   Input: index of initial condition under consideration (ad, iso...)
 * @param k          Input: wavenumber
 * @param tau        Input: conformal time
 * @param ppw        Input/Output: workspace containing in input the approximation scheme, the background/thermodynamics/metric quantities, and eventually the previous vector y; and in output the new vector y.
 * @return the error status
 */

void PerturbationsModule::perturb_initial_conditions(
    int index_md, int index_ic, double k, double tau, perturb_workspace* ppw) {
  /** Summary: */

  /** --> For scalars */

  if (_scalars_) {
    double eta   = 0.;
    double alpha = 0.;

    /** - (a) compute relevant background quantities: compute rho_r,
        rho_m, rho_nu (= all relativistic except photons), and their
        ratio. */

    background_module_->background_at_tau(tau,
                                          pba->normal_info,
                                          pba->inter_normal,
                                          &(ppw->last_index_back),
                                          ppw->pvecback.data());

    double a = ppw->pvecback[background_module_->index_bg_a_];

    double a_prime_over_a = ppw->pvecback[background_module_->index_bg_H_] * a;

    /* 8piG/3 rho_r(t_i), rho_m(t_i) and rho_nu(t_i) (all neutrinos and collisionless relics being
       relativistic at that time) */
    const EarlyDensities early = early_densities(ppw->pvecback.data());
    const double rho_r         = early.rho_r;
    const double rho_m         = early.rho_m;
    const double rho_nu        = early.rho_nu;

    class_test(rho_r == 0., "stop to avoid division by zero");

    /* f_nu = Omega_nu(t_i) / Omega_r(t_i) */
    double fracnu = rho_nu / rho_r;

    /* f_g = Omega_g(t_i) / Omega_r(t_i) */
    double fracg = all_species_.photons().Rho(ppw->pvecback.data()) / rho_r;

    /* f_b = Omega_b(t_i) / Omega_m(t_i) */
    double fracb = all_species_.baryons().Rho(ppw->pvecback.data()) / rho_m;

    /* f_cdm = Omega_cdm(t_i) / Omega_m(t_i) */
    double fraccdm = 0.;
    if (all_species_.contains("CDM")) {
      fraccdm = all_species_.at("CDM")->Rho(ppw->pvecback.data()) / rho_m;
    }

    /* omega = Omega_m(t_i) a(t_i) H(t_i) / sqrt(Omega_r(t_i))
       = Omega_m(t_0) a(t_0) H(t_0) / sqrt(Omega_r(t_0)) assuming rho_m in a-3 and rho_r in a^-4
       = (8piG/3 rho_m(t_i)) a(t_i) / sqrt(8piG/3 rho_r(t_i))  in Mpc-1
       This (a priori strange) parameter is the relevant one for expressing a
       as a function of tau during radiation and matter domination (but not DE domination).
       Indeed the exact solution of Friedmann when there is only radiation and matter in
       the universe is
       a = [H(t_0)^2 Omega_m(t_0) a(t_0)^3 / 4] x [tau^2 + 4 tau / omega]
    */
    double om = a * rho_m / sqrt(rho_r);

    /* (k tau)^2, (k tau)^3 */
    double ktau_two   = k * k * tau * tau;
    double ktau_three = k * tau * ktau_two;

    /* curvature-dependent factors */

    double s2_squared = 1. - 3. * pba->K / k / k;

    PerturbIcContext ic_ctx;
    ic_ctx.fracnu         = fracnu;
    ic_ctx.fracg          = fracg;
    ic_ctx.fracb          = fracb;
    ic_ctx.om             = om;
    ic_ctx.ktau_two       = ktau_two;
    ic_ctx.ktau_three     = ktau_three;
    ic_ctx.s2_squared     = s2_squared;
    ic_ctx.k              = k;
    ic_ctx.tau            = tau;
    ic_ctx.a              = a;
    ic_ctx.a_prime_over_a = a_prime_over_a;
    ic_ctx.index_ic       = index_ic;
    ic_ctx.gauge          = static_cast<int>(ppt->gauge);
    ic_ctx.ppw            = ppw;
    ic_ctx.ppr            = ppr;
    ic_ctx.p_mod          = this;

    auto dispatch_species_ic = [&]() {
      eta = ic_ctx.eta;
      {
        for (size_t i = 0; i < all_species_.size(); ++i) {
          all_species_.get(i)->ApplyInitialConditions(*ppw->pv->species_layouts[i],
                                                      ppw->pv->y.data(),
                                                      ic_ctx);
        }
      }
    };

    /** - (b) starts by setting everything in synchronous gauge. If
        another gauge is needed, we will perform a gauge
        transformation below. */

    /** - --> (b.1.) adiabatic */

    if ((ppt->has_ad) && (index_ic == index_ic_ad_)) {
      /* The following formulas are valid at leading order in
         (k*tau) and (om*tau), and order zero in
         tight-coupling. Identical to first order terms in CRS,
         except for normalization (when ppr->curvature_ini=1, tau=1:
         leads to factor 1/2 difference between CRS formulas with
         beta1=0). Identical to CAMB when om set to zero in theta_g,
         theta_ur, shear_ur, tau

         In the non-flat case the relation R=eta is still valid
         outside the horizon for adiabatic IC. Hence eta is still
         set to ppr->curvature_ini at leading order.  Factors s2
         appear through the solution of Einstein equations and
         equations of motion. */

      ic_ctx.delta_g_ic = -ktau_two / 3. * (1. - om * tau / 5.) * ppr->curvature_ini * s2_squared;
      ic_ctx.theta_g_ic = -k * ktau_three / 36. *
                          (1. - 3. * (1. + 5. * fracb - fracnu) / 20. / (1. - fracnu) * om * tau) *
                          ppr->curvature_ini * s2_squared;

      /* Every free-streaming relativistic species starts from these, so they are set
         whichever such species are present. */
      ic_ctx.delta_ur = ic_ctx.delta_g_ic;
      ic_ctx.theta_ur = -k * ktau_three / 36. / (4. * fracnu + 15.) *
                        (4. * fracnu + 11. + 12. * s2_squared -
                         3. * (8. * fracnu * fracnu + 50. * fracnu + 275.) / 20. /
                             (2. * fracnu + 15.) * tau * om) *
                        ppr->curvature_ini * s2_squared;
      ic_ctx.shear_ur = ktau_two / (45. + 12. * fracnu) * (3. * s2_squared - 1.) *
                        (1. + (4. * fracnu - 5.) / 4. / (2. * fracnu + 15.) * tau * om) *
                        ppr->curvature_ini;
      /* from the l=3 equation, l3_ur' = k/7 (6 s_2 s_3 shear_ur - ...): twice the value used before
         2026-11, which was half of what shear_ur implies */
      ic_ctx.l3_ur = ktau_three * 2. / 7. / (12. * fracnu + 45.) * (3. * s2_squared - 1.) *
                     ppw->s_l[2] * ppw->s_l[3] * ppr->curvature_ini;

      ic_ctx.eta = ppr->curvature_ini * (1. - ktau_two / 12. / (15. + 4. * fracnu) *
                                                  (5. + 4. * s2_squared * fracnu -
                                                   (16. * fracnu * fracnu + 280. * fracnu + 325) /
                                                       10. / (2. * fracnu + 15.) * tau * om));
      dispatch_species_ic();
    }

    /* isocurvature initial conditions taken from Bucher, Moodely,
       Turok 99, with just a different normalization convention for
       tau and the scale factor. [k tau] from BMT99 is left invariant
       because it is the ratio [k/aH]. But [Omega_i,0 tau] from BMT99
       must be replaced by [frac_i*om*tau/4]. We also checked that for
       bi,cdi,nid, everything coincides exactly with the CAMB formulas.
       All five modes were rechecked in 2026-11 against the power-series
       solution of the equations (scripts/initial_conditions_series.py),
       which corrected the niv shear_ur, l3_ur and eta and the adiabatic
       l3_ur. Since om*tau is the leading order of these modes, they
       start no later than om*tau = start_isocurvature_at_omega_tau. */

    /** - --> (b.2.) Cold dark matter Isocurvature */

    if ((ppt->has_cdi) && (index_ic == index_ic_cdi_)) {
      class_test(!all_species_.contains("CDM"), "not consistent to ask for CDI in absence of CDM!");

      ic_ctx.delta_g_ic = ppr->entropy_ini * fraccdm * om * tau * (-2. / 3. + om * tau / 4.);
      ic_ctx.theta_g_ic = -ppr->entropy_ini * fraccdm * om * ktau_two / 12.;
      ic_ctx.delta_ur   = 0.;
      ic_ctx.theta_ur   = 0.;
      ic_ctx.shear_ur   = 0.;
      ic_ctx.l3_ur      = 0.;

      if (!resolved_.ur.empty() || (all_species_.has_ncdm())) {
        ic_ctx.delta_ur = ic_ctx.delta_g_ic;
        ic_ctx.theta_ur = ic_ctx.theta_g_ic;
        ic_ctx.shear_ur = -ppr->entropy_ini * fraccdm * ktau_two * tau * om / 6. /
                          (2. * fracnu + 15.);
      }

      ic_ctx.eta = -ppr->entropy_ini * fraccdm * om * tau * (1. / 6. - om * tau / 16.);
      dispatch_species_ic();
    }

    /** - --> (b.3.) Baryon Isocurvature */

    if ((ppt->has_bi) && (index_ic == index_ic_bi_)) {
      ic_ctx.delta_g_ic = ppr->entropy_ini * fracb * om * tau * (-2. / 3. + om * tau / 4.);
      ic_ctx.theta_g_ic = -ppr->entropy_ini * fracb * om * ktau_two / 12.;
      ic_ctx.delta_ur   = 0.;
      ic_ctx.theta_ur   = 0.;
      ic_ctx.shear_ur   = 0.;
      ic_ctx.l3_ur      = 0.;

      if (!resolved_.ur.empty() || (all_species_.has_ncdm())) {
        ic_ctx.delta_ur = ic_ctx.delta_g_ic;
        ic_ctx.theta_ur = ic_ctx.theta_g_ic;
        ic_ctx.shear_ur = -ppr->entropy_ini * fracb * ktau_two * tau * om / 6. /
                          (2. * fracnu + 15.);
      }

      ic_ctx.eta = -ppr->entropy_ini * fracb * om * tau * (1. / 6. - om * tau / 16.);
      dispatch_species_ic();
    }

    /** - --> (b.4.) Neutrino density Isocurvature */

    if ((ppt->has_nid) && (index_ic == index_ic_nid_)) {
      class_test(resolved_.ur.empty() && !all_species_.has_ncdm(),
                 "not consistent to ask for NID in absence of ur or ncdm species!");

      ic_ctx.delta_g_ic = ppr->entropy_ini * fracnu / fracg * (-1. + ktau_two / 6.);
      ic_ctx.theta_g_ic = -ppr->entropy_ini * fracnu / fracg * k * k * tau *
                          (1. / 4. - fracb / fracg * 3. / 16. * om * tau);
      ic_ctx.delta_ur   = ppr->entropy_ini * (1. - ktau_two / 6.);
      ic_ctx.theta_ur   = ppr->entropy_ini * k * k * tau / 4.;
      ic_ctx.shear_ur   = ppr->entropy_ini * ktau_two / (4. * fracnu + 15.) / 2.;
      ic_ctx.l3_ur      = ppr->entropy_ini * ktau_three / 7. / (4. * fracnu + 15.) * ppw->s_l[2] *
                          ppw->s_l[3]; /* l3_ur' = 6/7 k s_2 s_3 shear_ur */
      ic_ctx.eta        = -ppr->entropy_ini * fracnu / (4. * fracnu + 15.) / 6. * ktau_two;
      dispatch_species_ic();
    }

    /** - --> (b.5.) Neutrino velocity Isocurvature */

    if ((ppt->has_niv) && (index_ic == index_ic_niv_)) {
      class_test(resolved_.ur.empty() && !all_species_.has_ncdm(),
                 "not consistent to ask for NIV in absence of ur or ncdm species!");

      ic_ctx.delta_g_ic = ppr->entropy_ini * k * tau * fracnu / fracg *
                          (1. - 3. / 16. * fracb * (2. + fracg) / fracg * om * tau);
      ic_ctx.theta_g_ic = ppr->entropy_ini * fracnu / fracg * 3. / 4. * k *
                          (-1. + 3. / 4. * fracb / fracg * om * tau +
                           3. / 16. * om * om * tau * tau * fracb / fracg / fracg *
                               (fracg - 3. * fracb) +
                           ktau_two / 6.);
      ic_ctx.delta_ur   = -ppr->entropy_ini * k * tau *
                          (1. + 3. / 16. * fracb * fracnu / fracg * om * tau);
      ic_ctx.theta_ur   = ppr->entropy_ini * 3. / 4. * k *
                          (1. - 1. / 6. * ktau_two * (4. * fracnu + 9.) / (4. * fracnu + 5.));
      /* shear_ur, l3_ur and eta checked (2026-11) against the power-series solution of the synchronous-gauge
         equations: shear_ur' = (1/2)(8/15 theta_ur + 8/5 eta') with theta_ur = 3/4 k and
         eta' = -fracnu k/(4 fracnu+5) gives 1/(4 fracnu+5) at leading order (it was 1/(4 fracnu+15)),
         l3_ur follows from l3_ur' = 6/7 k s_2 s_3 shear_ur (it was 0), and the fracb term of eta is of order
         om*tau (it was added at leading order). The old values made the C_l's depend on the starting
         time by orders of magnitude. */
      ic_ctx.shear_ur = ppr->entropy_ini / (4. * fracnu + 5.) * k * tau *
                        (1. + 3. * om * tau * fracnu / (4. * fracnu + 15.));
      ic_ctx.l3_ur    = ppr->entropy_ini * 3. / 7. / (4. * fracnu + 5.) * ktau_two * ppw->s_l[2] *
                        ppw->s_l[3];
      ic_ctx.eta =
          ppr->entropy_ini * fracnu * k * tau *
          (-1. / (4. * fracnu + 5.) +
           (-3. / 64. * fracb / fracg + 15. / 4. / (4. * fracnu + 15.) / (4. * fracnu + 5.)) * om *
               tau);
      dispatch_species_ic();
    }

    /** - (c) If the needed gauge is really the synchronous gauge, we need to affect the previously computed value of eta to the actual variable eta */

    if (ppt->gauge == possible_gauges::synchronous) {
      ppw->pv->y[ppw->pv->index_pt_eta] = eta;
    }

    /** - (d) If the needed gauge is the newtonian gauge, we must compute alpha and then perform a gauge transformation for each variable */

    if (ppt->gauge == possible_gauges::newtonian) {
      /* alpha is like in Ma & Bertschinger: (h'+6 eta')/(2k^2). We obtain it from the first two Einstein equations:

         alpha = [eta + 3/2 (a'/a)^2 (delta_rho/rho_c) / k^2 /s_2^2 + 3/2 (a'/a)^3 3 ((rho+p)theta/rho_c) / k^4 / s_2^2] / (a'/a)
         = [eta + 3/2 (a'/a)^2 / k^2 /s_2^2 {delta_tot + 3 (a'/a) /k^2 velocity_tot}] / (a'/a)

         with

         delta_tot = (delta_rho/rho_c)
         = [rho_r delta_r + rho_m delta_m] / (rho_r + rho_m)
         = [delta_r + (rho_m/rho_r) delta_m] / (1 + rho_m/rho_r)
         = [(f_g delta_g + f_nu delta_nu) + (rho_m/rho_r) (f_b delta_b + f_cdm delta_cdm)] / (1 + rho_m/rho_r)

         velocity_tot = ((rho+p)theta/rho_c)
         = [(4/3) rho_r theta_r + rho_m theta_m] / (rho_r + rho_m)
         = [(4/3) theta_r + (rho_m/rho_r) theta_m] / (1 + rho_m/rho_r)
         = [(4/3) (f_g theta_g + f_nu theta_nu) + (rho_m/rho_r) (f_b delta_b + f_cdm 0)] / (1 + rho_m/rho_r)
      */

      /* delta_tot = δρ/ρ_c and velocity_tot = (ρ+p)θ/ρ_c with ρ_c = rho_r + rho_m,
         summed over every non-dark-energy species. This is the synchronous-gauge total
         density/momentum perturbation that sources alpha, read from the just-set
         synchronous y[]. Downcast-free analogue of perturb_total_stress_energy; it now
         includes every matter species (the old fraccdm channel counted only literal
         "CDM", silently dropping DCDM/IDM_DR), all radiation, and the full NCDM moment.

         The scalar context is forced to synchronous here so each species returns its
         synchronous Delta/Theta: the gauge-agnostic species read y[] directly, and the
         scalar field correctly returns 0 from its zero IC field perturbation (its
         Newtonian-branch metric terms would need workspace state not valid at IC).
         scalar_ctx is re-set in perturb_total_stress_energy before the ODE uses it. */
      ppw->scalar_ctx.gauge = static_cast<int>(possible_gauges::synchronous);
      ppw->scalar_ctx.a     = a;
      ppw->scalar_ctx.a2    = a * a;
      ppw->scalar_ctx.k     = k;
      ppw->scalar_ctx.k2    = k * k;

      double delta_rho_ic        = 0.;
      double rho_plus_p_theta_ic = 0.;
      {
        for (size_t i = 0; i < all_species_.size(); ++i) {
          const BaseSpecies* sp = all_species_[i];
          if (sp->energy_type() == BaseSpecies::EnergyType::DarkEnergy) {
            continue;
          }
          const auto& layout = *ppw->pv->species_layouts[i];
          const auto se =
              sp->StressEnergy(layout, ppw->pv.get(), ppw->pv->y.data(), ppw->pvecback.data(), ppw);
          delta_rho_ic        += se.delta_rho;
          rho_plus_p_theta_ic += se.rho_plus_p_theta;
        }
      }
      double delta_tot    = delta_rho_ic / (rho_r + rho_m);
      double velocity_tot = rho_plus_p_theta_ic / (rho_r + rho_m);

      alpha = (eta + 3. / 2. * a_prime_over_a * a_prime_over_a / k / k / s2_squared *
                         (delta_tot + 3. * a_prime_over_a / k / k * velocity_tot)) /
              a_prime_over_a;

      ppw->pv->y[ppw->pv->index_pt_phi] = eta - a_prime_over_a * alpha;

      /** Per-species synchronous->Newtonian gauge transformation. Each species
          shifts its own variables in place (the synchronous IC is already in y[]
          from ApplyInitialConditions, which runs in both gauges). This replaces
          the former inline per-species shift blocks and the relativistic re-seed
          in former section (e). */
      ic_ctx.alpha       = alpha;
      ic_ctx.alpha_prime = 0.;  // no species IC transform currently requires alpha'
      {
        size_t sp_idx = 0;
        for (const auto& sp : all_species_) {
          sp->PerturbSynchronousToNewtonian(*ppw->pv->species_layouts[sp_idx],
                                            ppw->pv->y.data(),
                                            ic_ctx);
          ++sp_idx;
        }
      }
    } /* end of gauge transformation to newtonian gauge */
  }
  /** --> For tensors */

  /** --> For vectors: Cyril Pitrou's initial conditions, 2410.03612 section 3 (class_public
      v3.4.0), written in the synchronous frame and moved once into the Newtonian frame. */

  if (_vectors_) {
    background_module_->background_at_tau(tau,
                                          pba->normal_info,
                                          pba->inter_normal,
                                          &(ppw->last_index_back),
                                          ppw->pvecback.data());
    const double* pvecback = ppw->pvecback.data();
    const double a         = pvecback[background_module_->index_bg_a_];
    const double rho_g     = all_species_.photons().Rho(pvecback);
    const double rho_b     = all_species_.baryons().Rho(pvecback);
    const double K         = pba->K;
    const double k2        = k * k;

    /* 8piG/3 rho_r and rho_m, as for the scalar modes; rho_nu is the free-streaming radiation
       that sources V: the species of the vector ur hierarchy and the ncdm ones, all relativistic
       now */
    const EarlyDensities early = early_densities(pvecback);
    const double rho_r         = early.rho_r;
    const double rho_m         = early.rho_m;
    const double rho_nu        = relativistic_hierarchy_rho(pvecback, true);
    class_test(rho_nu <= 0.,
               "vector modes need free-streaming relativistic species (ur or ncdm): their "
               "initial conditions are set by the neutrino velocity or octupole");

    /* R as in Hu & Sugiyama, 3 rho_b / (4 rho_g) */
    const double R      = 3. / 4. * rho_b / rho_g;
    const double ssqrt3 = sqrt(1. - 2. * K / k2);
    /* om = Omega_m H_0 / sqrt(Omega_r), eq. 3.2 of 2410.03612: a = (H_0^2 Omega_m / 4) (tau^2 +
       4 tau / om) during radiation and matter domination */
    const double om = a * rho_m / sqrt(rho_r);
    /* eq. 3.9 */
    const double c_H = om * 15. * rho_r / (30. * rho_r + 8. * rho_nu);

    const double Phi0 = 1.;
    double V          = 0.;
    double v_fl       = 0.; /* the tight-coupled fluid, which the baryon slot holds */
    double N1         = 0.;
    double N2         = 0.;
    double N3         = 0.;
    double N4         = 0.;

    /* iso, section 3.1: the neutrinos' and the photons' vorticities balance */
    if (ppt->has_iso_v && (index_ic == index_ic_iso_v_)) {
      V    = Phi0 * (1. - c_H * tau);
      N1   = -Phi0 * (5. * rho_r + 4. * rho_nu) / (4. * rho_nu);
      v_fl = Phi0 / (1. + R) * (5. * rho_r + 4. * rho_nu) / (4. * rho_g); /* eq. 3.8 */
      N2 = -Phi0 * k * _SQRT3_ * ssqrt3 * (5. / 12. * rho_r / rho_nu * tau + c_H / 6. * tau * tau);
      /* q/sqrt(K) = 3 has no l = 3 */
      if ((K <= 0.) || (k2 > 7. * K)) {
        /* C. Pitrou */
        N3 = -Phi0 / (2. * _SQRT6_) * sqrt((k2 - 2. * K) * (k2 - 7. * K)) * rho_r / rho_nu * tau *
             tau;
      }
    }

    /* oct, section 3.2: a neutrino octupole */
    if (ppt->has_oct_v && (index_ic == index_ic_oct_v_)) {
      V  = Phi0 * (1. - c_H * tau);                                /* eq. 3.27 */
      N1 = Phi0 / 8. * (k2 - 2. * K) * rho_r / rho_nu * tau * tau; /* eq. 3.28 */
      N2 = -Phi0 * k * _SQRT3_ * ssqrt3 * (5. / 12. * rho_r / rho_nu * tau + c_H / 6. * tau * tau);
      if ((K <= 0.) || (k2 > 7. * K)) {
        /* eq. 3.30 */
        N3 = Phi0 * 7. / 3. * (_SQRT6_ / 4.) * sqrt((k2 - 2. * K) / (k2 - 7. * K)) *
             (5. * rho_r + 4. * rho_nu) / (4. * rho_nu);
      }
      /* q/sqrt(K) = 4 has no l = 4 */
      if ((K <= 0.) || (k2 > 14. * K)) {
        /* C. Pitrou */
        N4 = Phi0 * (5. * rho_r + 4. * rho_nu) / rho_nu / 8. * _SQRT5_ / _SQRT2_ *
             sqrt((k2 - 2. * K) * (k2 - 14. * K) / (k2 - 7. * K)) * tau;
      }
    }

    /* the ncdm (vector_method = exact) start from the synchronous frame, in the optimal basis */
    const double F_sync[4] = {-2. * _SQRT2_ * N1 + 2. / _SQRT3_ * N3,
                              -2. * _SQRT2_ / _SQRT3_ * N2 + 2. / _SQRT5_ * N4,
                              -2. / _SQRT3_ * N3,
                              -2. / _SQRT5_ * N4};

    /* The Newtonian frame: v_newt = v_sync + V, for every velocity (the dipoles), once. class_public
       v3.4.0 adds V twice to theta_b and to the neutrino dipole, which makes its Newtonian-gauge
       spectra wrong. */
    const double V_newtonian  = (ppt->gauge == possible_gauges::newtonian) ? V : 0.;
    v_fl                     += V_newtonian;
    N1                       += V_newtonian;

    ppw->pv->y[ppw->pv->index_pt_V] = V;
    ppw->pv
        ->y[static_cast<const BaryonsSpecies::PerturbLayout&>(*ppw->pv->baryon_layout).idx_theta] =
        v_fl;

    const double N[5]  = {0., N1, N2, N3, N4};
    const auto& ur_lay = ppw->pv->vector_ur_layout;
    if (ur_lay.idx >= 0) {
      resolved_.photons->StartVectorFreeStreaming(ppw->pv->y.data() + ur_lay.idx, ur_lay.size, N);
    }
    /* The ncdm hierarchies (vector_method = exact) are in the optimal basis whatever the photons',
       as in class_public: the state F_0^(1) .. F_3^(1) from Theta_l^(1) = -sqrt(l (l+1))/4
       (F_{l-1} + F_{l+1}) (B.15 of 1305.3261) with F_l = 0 above l = 3, which each species moves to
       the Newtonian frame with its own epsilon/q. In curved space the optimal basis is an
       approximation (see PhotonsSpecies::VectorFreeStreamingSize). */
    for (const auto& [species, layout] : ppw->pv->active_species) {
      species->ApplyVectorInitialConditions(*layout,
                                            ppw->pv->y.data(),
                                            F_sync,
                                            V_newtonian,
                                            pvecback);
    }
  }

  if (_tensors_) {
    /** tensor initial conditions take into account the fact that
        scalar (resp. tensor) \f$ C_l\f$'s are related to the real space
        power spectrum of curvature (resp. of the tensor part of
        metric perturbations)

        \f[ <R(x) R(x)>  \ \  \sum_{ij} <h_{ij}(x) h^{ij}(x)> \f]

        In momentum space it is conventional to use the modes R(k)
        and h(k) where the quantity h obeying to the equation of
        propagation:

        \f[ h'' + \frac{2a'}{a} h + [k2+2K] h = 12\pi Ga2 (\rho+p) \sigma = 8\pi Ga2 p \pi \f]

        and the power spectra in real space and momentum space are related through:

        \f[ <R(x) R(x)> = \int \frac{dk}{k} \left[ \frac{k^3}{2\pi^2} <R(k)R(k)^*>\right] = \int \frac{dk}{k} \mathcal{P}_R(k) \f]
        \f[\sum_{ij} <h_{ij}(x) h^{ij}(x)> = \frac{dk}{k} \left[ \frac{k^3}{2\pi^2} F\left(\frac{k^2}{K}\right) <h(k)h(k)^*>\right] = \int \frac{dk}{k} F\left(\frac{k^2}{K}\right) \mathcal{P}_h(k) \f]

        where \f$ \mathcal{P}_R\f$ and \f$ \mathcal{P}_h\f$ are the dimensionless spectrum of
        curvature R, and F is a function of k2/K, where K is the curvature
        parameter. F is equal to one in flat space (K=0), and coming
        from the contraction of the laplacian eigentensor \f$ Q_{ij}\f$ with
        itself. We will give F explicitly below.

        Similarly the scalar (S) and tensor (T) \f$ C_l\f$'s are given by

        \f[ C_l^S = 4\pi \int \frac{dk}{k} [\Delta_l^S(q)]^2 \mathcal{P}_R(k) \f]
        \f[ C_l^T = 4\pi \int \frac{dk}{k} [\Delta_l^T(q)]^2 F\left(\frac{k^2}{K}\right) \mathcal{P}_h(k) \f]

        The usual convention for the tensor-to-scalar ratio
        \f$ r = A_t / A_s \f$ at pivot scale
        = 16 epsilon in single-field inflation
        is such that for constant \f$ \mathcal{P}_R(k)\f$ and \f$ \mathcal{P}_h(k)\f$,

        \f[ r = 6 \frac{\mathcal{P}_h(k)}{\mathcal{P}_R(k)} \f]

        so

        \f[ \mathcal{P}_h(k) = \frac{\mathcal{P}_R(k) r}{6} = \frac{A_s r}{6} = \frac{A_t}{6} \f]

        A priori it would make sense to say that for a power-law
        primordial spectrum there is an extra factor \f$ (k/k_{pivot})^{n_t} \f$
        (and eventually running and so on and so forth...)

        However it has been shown that the minimal models of
        inflation in a negatively curved bubble lead to
        \f$ \mathcal{P}_h(k)=\tanh(\pi*\nu/2)\f$. In open models it is customary to
        define the tensor tilt in a non-flat universe as a deviation
        from this behavior rather than from true scale-invariance in
        the above sense.

        Hence we should have

        \f[ \mathcal{P}_h(k) = \frac{A_t}{6} [ \tanh(\pi*\frac{\nu}{2})]  (k/k_{pivot})^{(n_t+...)}\f]

        where the brackets \f[ [...] \f] mean "if K<0"

        Then

        \f[ C_l^T = 4\pi \int \frac{dk}{k} [\Delta_l^T(q)]^2 F\left(\frac{k^2}{K}\right) \frac{A_t}{6} [\tanh(\pi*\frac{\nu}{2})] (k/k_{pivot})^{(n_t+...)} \f]

        In the code, it is then a matter of choice to write:

        - In the primordial module: \f$ \mathcal{P}_h(k) = \frac{A_t}{6} \tanh{(\pi*\frac{\nu}{2})} (k/k^*)^{n_T}\f$
        - In the perturbation initial conditions: \f$ h = 1\f$
        - In the spectra module: \f$ C_l^T = \frac{4}{\pi} \int \frac{dk}{k} [\Delta_l^T(q)]^2 F\left(\frac{k^2}{K}\right) \mathcal{P}_h(k) \f$

        or:

        - In the primordial module: \f$ \mathcal{P}_h(k) = A_t (k/k^*)^{n_T} \f$
        - In the perturbation initial conditions: \f$ h = \sqrt{[F\left(\frac{k^2}{K}\right) / 6] \tanh{(\pi*\frac{\nu}{2})}} \f$
        - In the spectra module: \f$ C_l^T = \frac{4}{\pi} \int \frac{dk}{k} [\Delta_l^T(q)]^2 \mathcal{P}_h(k) \f$

        We choose this last option, such that the primordial and
        spectra module differ minimally in flat and non-flat space. Then we must impose

        \f[ h = \sqrt{\left(\frac{F}{6}\right) \tanh{(\pi*\frac{\nu}{2})}} \f]

        The factor F is found to be given by:

        \f[ \sum_{ij}<h_{ij}(x) h^{ij}(x)> = \int \frac{dk}{k}  \frac{k2(k2-K)}{(k2+3K)(k2+2K)} \mathcal{P}_h(k) \f]

        Introducing as usual \f$ q2 = k2 - 3K \f$  and using qdq = kdk this gives

        \f[ \sum_{ij}<h_{ij}(x) h^{ij}(x)> = \int \frac{dk}{k} \frac{(q2-3K)(q2-4K)}{q2(q2-K)} \mathcal{P}_h(k) \f]

        Using qdq = kdk this is equivalent to

        \f[ \sum_{ij}<h_{ij}(x) h^{ij}(x)> = \int \frac{dq}{q} \frac{q2-4K}{q2-K} \mathcal{P}_h(k(q)) \f]

        Finally, introducing \f$ \nu=q/\sqrt{|K|}\f$ and sgnK=SIGN(k)\f$=\pm 1\f$, this could also be written

        \f[ \sum_{ij}<h_{ij}(x) h^{ij}(x)> = \int \frac{d\nu}{\nu} \frac{(\nu2-4sgnK)}{(\nu2-sgnK)} \mathcal{P}_h(k(\nu)) \f]

        Equation (43,44) of Hu, Seljak, White, Zaldarriaga is
        equivalent to absorbing the above factor
        \f$ (\nu2-4sgnK)/(\nu2-sgnK)\f$ in the definition of the primordial
        spectrum. Since the initial condition should be written in terms of k rather than nu, they should read

        \f[ h = \sqrt{ [k2(k2-K)]/[(k2+3K)(k2+2K)] / 6 * \tanh{(\pi*\frac{\nu}{2})} } \f]

        We leave the freedom to multiply by an arbitrary number
        ppr->gw_ini. The standard convention corresponding to
        standard definitions of r, \f$ A_T\f$, \f$ n_T\f$ is however ppr->gw_ini=1.
        *
        */

    if (index_ic == index_ic_ten_) {
      ppw->pv->y[ppw->pv->index_pt_gw] = ppr->gw_ini / _SQRT6_;
    }

    double k2 = k * k;

    if (pba->sgnK != 0) {
      ppw->pv->y[ppw->pv->index_pt_gw] *= sqrt(k2 * (k2 - pba->K) / (k2 + 3. * pba->K) /
                                               (k2 + 2. * pba->K));
    }

    if (pba->sgnK == -1) {
      if (k * k + 3 * pba->K >= 0.) {
        ppw->pv->y[ppw->pv->index_pt_gw] *= sqrt(
            tanh(_PI_ / 2. * sqrt(k2 + 3 * pba->K) / sqrt(-pba->K)));
      }
      else {
        ppw->pv->y[ppw->pv->index_pt_gw] = 0.;
      }
    }

    /** Term of order (k tau)^2 (C. Pitrou, class_public v3.3.0). In the radiation era a^2 rho_tot = 1/tau^2
        and the equation of the gravitational wave is

        \f[ h'' + \frac{2}{\tau} h' + (k^2+2K) h = -\frac{8}{5} \frac{\rho_{fs}}{\rho_r} \frac{h - h_{ini}}{\tau^2} \f]

        The right-hand side is the anisotropic stress of the free-streaming species, whose monopole
        follows \f$ F_0 = \sqrt{6} (h - h_{ini}) \f$ at this order. Thus

        \f[ h = h_{ini} \left[ 1 - \frac{(k^2+2K) \tau^2}{6 + \frac{8}{5} \rho_{fs}/\rho_r} \right] \f]

        A mode that starts with h' = 0 keeps an error of this order for ever, so that the tensor C_l's depend
        on the starting time. rho_fs counts the species whose stress enters the equation of h in
        perturb_einstein(): those of the relativistic neutrino hierarchy, and ncdm when its own hierarchy is
        evolved. The photons are tightly coupled at this time and have no stress. */
    background_module_->background_at_tau(tau,
                                          pba->normal_info,
                                          pba->inter_normal,
                                          &(ppw->last_index_back),
                                          ppw->pvecback.data());
    const double* pvecback = ppw->pvecback.data();
    double rho_fs =
        evolve_tensor_ur_
            ? relativistic_hierarchy_rho(pvecback, ppt->tensor_method == tm_massless_approximation)
            : 0.;
    if (evolve_tensor_ncdm_) {
      for (const auto& sp : all_species_) {
        rho_fs += sp->MasslessRelativisticRho(pvecback);
      }
    }
    const double h_corr_2 = -ppw->pv->y[ppw->pv->index_pt_gw] * (k2 + 2. * pba->K) /
                            (6. + 8. / 5. * rho_fs / early_densities(pvecback).rho_r) * tau * tau;
    ppw->pv->y[ppw->pv->index_pt_gw]    += h_corr_2;
    ppw->pv->y[ppw->pv->index_pt_gwdot]  = 2. * h_corr_2 / tau;

    /* F_0' = sqrt(6) h' + ... for a massless free-streaming species */
    const double f0 = _SQRT6_ * h_corr_2;
    if (evolve_tensor_ur_) {
      ppw->pv->y[ppw->pv->tensor_ur_layout.idx_delta] = f0;
    }
    for (const auto& [species, layout] : ppw->pv->active_species) {
      species->ApplyTensorInitialConditions(*layout, ppw->pv->y.data(), f0, pvecback);
    }
  }
}

/**
 * Evaluate background/thermodynamics at \f$ \tau \f$, infer useful flags / time scales for integrating perturbations.
 *
 * Evaluate background quantities at \f$ \tau \f$, as well as thermodynamics for scalar mode; infer useful flags and time scales for integrating the perturbations:
 * - check whether tight-coupling approximation is needed.
 * - check whether radiation (photons, massless neutrinos...) perturbations are needed.
 * - compare the time scales involved in the equations:
 *     -# that of recombination, \f$ \tau_c = 1/\kappa' \f$
 *     -# Hubble time scale, \f$ \tau_h = a/a' \f$
 *     -# Fourier mode, \f$ \tau_k = 1/k \f$
 *
 * So, in general, min_time_scale = \f$ \min(\tau_c, \tau_b, \tau_h, \tau_k) \f$.
 *
 * However, if \f$ \tau_c \ll \tau_h \f$ and \f$ \tau_c
 * \ll \tau_k \f$, we can use the tight-coupling regime for photons
 * and write equations in such way that the time scale \f$
 * \tau_c \f$ becomes irrelevant (no effective mass term in \f$
 * 1/\tau_c \f$).  Then, the smallest
 * scale in the equations is only \f$ \min(\tau_h, \tau_k) \f$.
 * In practise, it is sufficient to use only the condition \f$ \tau_c \ll \tau_h \f$.
 *
 * Also, if \f$ \rho_{matter} \gg \rho_{radiation} \f$ and \f$ k \gg
 * aH \f$, we can switch off radiation perturbations (i.e. switch on
 * the free-streaming approximation) and then the smallest scale is
 * simply \f$ \tau_h \f$.
 *
 * @param index_md   Input: index of mode under consideration (scalar/.../tensor)
 * @param k          Input: wavenumber
 * @param tau        Input: conformal time
 * @param ppw        Input/Output: in output contains the approximation to be used at this time
 * @return the error status
 */

void PerturbationsModule::perturb_approximations(int index_md,
                                                 double k,
                                                 double tau,
                                                 perturb_workspace* ppw) {
  /** Summary: */

  /** - define local variables */

  /* (a) time scale of Fourier mode, \f$ \tau_k = 1/k \f$ */
  double tau_k;
  /* (b) time scale of expansion, \f$ \tau_h = a/a' \f$ */
  double tau_h;
  /* (c) time scale of recombination, \f$ \tau_{\gamma} = 1/\kappa' \f$ */
  double tau_c;

  /** - compute Fourier mode time scale = \f$ \tau_k = 1/k \f$ */

  class_test(k == 0., "stop to avoid division by zero");

  tau_k = 1. / k;

  /** - evaluate background quantities with background_at_tau() and
      Hubble time scale \f$ \tau_h = a/a' \f$ */

  background_module_->background_at_tau(tau,
                                        pba->normal_info,
                                        ppw->inter_mode,
                                        &(ppw->last_index_back),
                                        ppw->pvecback.data());

  class_test(ppw->pvecback[background_module_->index_bg_H_] *
                     ppw->pvecback[background_module_->index_bg_a_] ==
                 0.,
             "aH=0, stop to avoid division by zero");

  tau_h = 1. / (ppw->pvecback[background_module_->index_bg_H_] *
                ppw->pvecback[background_module_->index_bg_a_]);

  /** - for scalar modes: */

  if (_scalars_) {
    /** - --> (a) evaluate thermodynamical quantities with thermodynamics_module_->thermodynamics_at_z() */

    thermodynamics_module_
        ->thermodynamics_at_z(1. / ppw->pvecback[background_module_->index_bg_a_] -
                                  1., /* redshift z=1/a-1 */
                              ppw->inter_mode,
                              &(ppw->last_index_thermo),
                              ppw->pvecback.data(),
                              ppw->pvecthermo.data());

    /** - ---> (b.1.) if \f$ \kappa'=0 \f$, recombination is finished; tight-coupling approximation must be off */

    if (ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] == 0.) {
      ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
    }

    /** - ---> (b.2.) if \f$ \kappa' \neq 0 \f$, recombination is not finished: check tight-coupling approximation */

    else {
      /** - ----> (b.2.a) compute recombination time scale for photons, \f$ \tau_{\gamma} = 1/ \kappa' \f$ */
      tau_c = 1. / ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];

      class_test(tau_c < 0.,
                 "tau_c = 1/kappa' should always be positive unless there is something wrong in "
                 "the thermodynamics module. However you have here tau_c=%e at z=%e, conformal "
                 "time=%e x_e=%e. (This could come from the interpolation of a too poorly sampled "
                 "reionisation history?).\n",
                 tau_c,
                 1. / ppw->pvecback[background_module_->index_bg_a_] - 1.,
                 tau,
                 ppw->pvecthermo[thermodynamics_module_->index_th_xe_]);

      /** - ----> (b.2.b) check whether tight-coupling approximation should be on */

      if ((tau_c / tau_h < ppr->tight_coupling_trigger_tau_c_over_tau_h) &&
          (tau_c / tau_k < ppr->tight_coupling_trigger_tau_c_over_tau_k)) {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_on);
      }
      else {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
      }
    }

    if (resolved_.idm_dr_idr) {
      const auto& idm_dr_idr = *resolved_.idm_dr_idr;
      if (ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] == 0.) {
        ppw->approx[ppw->index_ap_tca_idm_dr] = static_cast<int>(tca_idm_dr_off);
      }
      else {
        class_test(1. / ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] < 0.,
                   "negative tau_idm_dr=1/dmu_idm_dr=%e at z=%e, conformal time=%e.\n",
                   1. / ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_],
                   1. / ppw->pvecback[background_module_->index_bg_a_] - 1.,
                   tau);

        if ((1. / tau_h / ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] <
             ppr->idm_dr_tight_coupling_trigger_tau_c_over_tau_h) &&
            (1. / tau_k / ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] <
             ppr->idm_dr_tight_coupling_trigger_tau_c_over_tau_k) &&
            (idm_dr_idr.idm_dr().nindex_idm_dr() >= 2) &&
            (idm_dr_idr.idr().idr_nature() == idr_free_streaming)) {
          ppw->approx[ppw->index_ap_tca_idm_dr] = static_cast<int>(tca_idm_dr_on);
        }
        else {
          ppw->approx[ppw->index_ap_tca_idm_dr] = static_cast<int>(tca_idm_dr_off);
          //printf("tca_idm_dr_off = %d\n",tau);
        }
      }
    }

    /** - --> (c) free-streaming approximations */

    if ((tau / tau_k > ppr->radiation_streaming_trigger_tau_over_tau_k) &&
        (tau > thermodynamics_module_->tau_free_streaming_) &&
        (ppr->radiation_streaming_approximation != static_cast<int>(rsa_method::rsa_none))) {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_on);
    }
    else {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_off);
    }

    /* interacting dark radiation free streaming approximation*/
    if (resolved_.idm_dr_idr) {
      const auto& idm_idr = *resolved_.idm_dr_idr;
      if (idm_idr.idm_dr().IsPresent()) {
        /* IDM_DR component present: apply nindex_idm_dr threshold */
        if ((tau / tau_k > ppr->idr_streaming_trigger_tau_over_tau_k) &&
            ((tau > thermodynamics_module_->tau_idr_free_streaming_) &&
             (idm_idr.idm_dr().nindex_idm_dr() >= 2)) &&
            (ppr->idr_streaming_approximation != static_cast<int>(rsa_idr_method::rsa_idr_none))) {
          ppw->approx[ppw->index_ap_rsa_idr] = static_cast<int>(rsa_idr_on);
        }

        else {
          ppw->approx[ppw->index_ap_rsa_idr] = static_cast<int>(rsa_idr_off);
        }
      }

      else {
        /* IDR alone (no IDM_DR): simpler threshold */
        if ((tau / tau_k > ppr->idr_streaming_trigger_tau_over_tau_k) &&
            (tau > thermodynamics_module_->tau_idr_free_streaming_) &&
            (ppr->idr_streaming_approximation != static_cast<int>(rsa_idr_method::rsa_idr_none))) {
          ppw->approx[ppw->index_ap_rsa_idr] = static_cast<int>(rsa_idr_on);
        }

        else {
          ppw->approx[ppw->index_ap_rsa_idr] = static_cast<int>(rsa_idr_off);
        }
      }
    }

    if (!resolved_.ur.empty()) {
      if ((tau / tau_k > ppr->ur_fluid_trigger_tau_over_tau_k) &&
          (ppr->ur_fluid_approximation != static_cast<int>(ufa_method::ufa_none))) {
        ppw->approx[ppw->index_ap_ufa] = static_cast<int>(ufa_on);
      }
      else {
        ppw->approx[ppw->index_ap_ufa] = static_cast<int>(ufa_off);
      }
    }

    if (all_species_.has_ncdm()) {
      if ((tau / tau_k > ppr->ncdm_fluid_trigger_tau_over_tau_k) &&
          (ppr->ncdm_fluid_approximation != static_cast<int>(ncdmfa_method::ncdmfa_none))) {
        ppw->approx[ppw->index_ap_ncdmfa] = static_cast<int>(ncdmfa_on);
      }
      else {
        ppw->approx[ppw->index_ap_ncdmfa] = static_cast<int>(ncdmfa_off);
      }
    }

    /** - --> (d) approximations owned by species */
    for (size_t i = 0; i < all_species_.size(); ++i) {
      for (int which = 0; which < all_species_[i]->ApproximationCount(); ++which) {
        ppw->approx[ppw->species_approx_index[i] + which] =
            all_species_[i]->ApproximationRegimeAt(which, k, ppw->pvecback.data());
      }
    }
  }

  /** - for vector modes: as for tensors, with the vector triggers */

  if (_vectors_) {
    thermodynamics_module_
        ->thermodynamics_at_z(1. / ppw->pvecback[background_module_->index_bg_a_] -
                                  1., /* redshift z=1/a-1 */
                              ppw->inter_mode,
                              &(ppw->last_index_thermo),
                              ppw->pvecback.data(),
                              ppw->pvecthermo.data());

    if (ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] == 0.) {
      ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
    }
    else {
      tau_c = 1. / ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];
      if ((tau_c / tau_h < ppr->tight_coupling_trigger_tau_c_over_tau_h_vec) &&
          (tau_c / tau_k < ppr->tight_coupling_trigger_tau_c_over_tau_k_vec)) {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_on);
      }
      else {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
      }
    }

    if ((tau / tau_k > ppr->radiation_streaming_trigger_tau_over_tau_k) &&
        (tau > thermodynamics_module_->tau_free_streaming_) &&
        (ppr->radiation_streaming_approximation != static_cast<int>(rsa_method::rsa_none))) {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_on);
    }
    else {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_off);
    }
  }

  /** - for tensor modes: */

  if (_tensors_) {
    /** - --> (a) evaluate thermodynamical quantities with thermodynamics_module_->thermodynamics_at_z() */

    thermodynamics_module_
        ->thermodynamics_at_z(1. / ppw->pvecback[background_module_->index_bg_a_] -
                                  1., /* redshift z=1/a-1 */
                              ppw->inter_mode,
                              &(ppw->last_index_thermo),
                              ppw->pvecback.data(),
                              ppw->pvecthermo.data());

    /** - ---> (b.1.) if \f$ \kappa'=0 \f$, recombination is finished; tight-coupling approximation must be off */

    if (ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] == 0.) {
      ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
    }

    /** - ---> (b.2.) if \f$ \kappa' \neq 0 \f$, recombination is not finished: check tight-coupling approximation */

    else {
      /** - ----> (b.2.a) compute recombination time scale for photons, \f$ \tau_{\gamma} = 1/ \kappa' \f$ */
      tau_c = 1. / ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];

      /** - ----> (b.2.b) check whether tight-coupling approximation should be on */
      if ((tau_c / tau_h < ppr->tight_coupling_trigger_tau_c_over_tau_h_ten) &&
          (tau_c / tau_k < ppr->tight_coupling_trigger_tau_c_over_tau_k_ten)) {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_on);
      }
      else {
        ppw->approx[ppw->index_ap_tca] = static_cast<int>(tca_off);
      }
    }

    if ((tau / tau_k > ppr->radiation_streaming_trigger_tau_over_tau_k) &&
        (tau > thermodynamics_module_->tau_free_streaming_) &&
        (ppr->radiation_streaming_approximation != static_cast<int>(rsa_method::rsa_none))) {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_on);
    }
    else {
      ppw->approx[ppw->index_ap_rsa] = static_cast<int>(rsa_off);
    }
  }
}

/**
 * Compute metric perturbations (those not integrated over time) using Einstein equations
 *
 * @param index_md   Input: index of mode under consideration (scalar/.../tensor)
 * @param k          Input: wavenumber
 * @param tau        Input: conformal time
 * @param y          Input: vector of perturbations (those integrated over time) (already allocated)
 * @param ppw        Input/Output: in output contains the updated metric perturbations
 * @return the error status
 */

void PerturbationsModule::perturb_einstein(
    int index_md, double k, double tau, double* y, perturb_workspace* ppw) {
  /** Summary: */

  /** - define wavenumber and scale factor related quantities */

  double k2             = k * k;
  double a              = ppw->pvecback[background_module_->index_bg_a_];
  double a2             = a * a;
  double a_prime_over_a = ppw->pvecback[background_module_->index_bg_H_] * a;
  double s2_squared     = 1. - 3. * pba->K / k2;

  /** - sum up perturbations from all species */
  perturb_total_stress_energy(index_md, k, y, ppw);

  /** - for scalar modes: */

  if (_scalars_) {
    double shear_g   = 0.;
    double shear_idr = 0.;

    /** - --> infer metric perturbations from Einstein equations */

    /* newtonian gauge */
    if (ppt->gauge == possible_gauges::newtonian) {
      /* in principle we could get phi from the constrain equation:

         ppw->pvecmetric[ppw->index_mt_phi] = -1.5 * (a2/k2/k2/s2/s2) * (k2 * delta_rho + 3.*a_prime_over_a * rho_plus_p_theta);

         with s2_squared = sqrt(1-3K/k2) = ppw->s_l[2]*ppw->s_l[2]

         This was the case in class v1.3. However the integration is
         more stable is we treat phi as a dynamical variable
         y[ppw->pv->index_pt_phi], which derivative is given by the
         second equation below (credits to Guido Walter Pettinari). */

      /* equation for psi */
      ppw->pvecmetric[ppw->index_mt_psi] = y[ppw->pv->index_pt_phi] -
                                           4.5 * (a2 / k2) * ppw->rho_plus_p_shear;

      /* equation for phi' */
      ppw->pvecmetric[ppw->index_mt_phi_prime] = -a_prime_over_a *
                                                     ppw->pvecmetric[ppw->index_mt_psi] +
                                                 1.5 * (a2 / k2) * ppw->rho_plus_p_theta;

      /* eventually, infer radiation streaming approximation for
         gamma and ur (this is exactly the right place to do it
         because the result depends on h_prime) */

      if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
        perturb_rsa_delta_and_theta(k, y, a_prime_over_a, ppw->pvecthermo.data(), ppw);
      }

      if (resolved_.idm_dr_idr &&
          (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on))) {
        perturb_rsa_idr_delta_and_theta(k, y, a_prime_over_a, ppw->pvecthermo.data(), ppw);
      }
    }

    /* synchronous gauge */
    if (ppt->gauge == possible_gauges::synchronous) {
      /* A species that modifies gravity replaces each of the four equations below. */
      const ModifiedGravity* gravity = resolved_.gravity;

      /* first equation involving total density fluctuation */
      ppw->pvecmetric[ppw->index_mt_h_prime] =
          gravity ? gravity->HPrime(k, y, ppw)
                  : (k2 * s2_squared * y[ppw->pv->index_pt_eta] + 1.5 * a2 * ppw->delta_rho) /
                        (0.5 * a_prime_over_a); /* h' */

      /* eventually, infer radiation streaming approximation for
         gamma and ur (this is exactly the right place to do it
         because the result depends on h_prime) */

      if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
        perturb_rsa_delta_and_theta(k, y, a_prime_over_a, ppw->pvecthermo.data(), ppw);
      }

      if (resolved_.idm_dr_idr &&
          (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on))) {
        perturb_rsa_idr_delta_and_theta(k, y, a_prime_over_a, ppw->pvecthermo.data(), ppw);

        ppw->rho_plus_p_theta += 4. / 3. * resolved_.idm_dr_idr->idr().Rho(ppw->pvecback.data()) *
                                 ppw->rsa_theta_idr;
      }

      /* second equation involving total velocity */
      ppw->pvecmetric[ppw->index_mt_eta_prime] =
          gravity ? gravity->EtaPrime(k, y, ppw)
                  : (1.5 * a2 * ppw->rho_plus_p_theta +
                     0.5 * pba->K * ppw->pvecmetric[ppw->index_mt_h_prime]) /
                        k2 / s2_squared; /* eta' */

      /* third equation involving total pressure */
      ppw->pvecmetric[ppw->index_mt_h_prime_prime] =
          gravity ? gravity->HPrimePrime(k, y, ppw)
                  : -2. * a_prime_over_a * ppw->pvecmetric[ppw->index_mt_h_prime] +
                        2. * k2 * s2_squared * y[ppw->pv->index_pt_eta] - 9. * a2 * ppw->delta_p;

      /* alpha = (h'+6eta')/2k^2 */
      ppw->pvecmetric[ppw->index_mt_alpha] = (ppw->pvecmetric[ppw->index_mt_h_prime] +
                                              6. * ppw->pvecmetric[ppw->index_mt_eta_prime]) /
                                             2. / k2;

      /* eventually, infer first-order tight-coupling approximation for photon
         shear, then correct the total shear */
      if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on)) {
        const auto& g_ein_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(
            *ppw->pv->photon_layout);
        shear_g = 16. / 45. / ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] *
                  (y[g_ein_lay.idx_theta] + k2 * ppw->pvecmetric[ppw->index_mt_alpha]);

        ppw->rho_plus_p_shear += 4. / 3. * all_species_.photons().Rho(ppw->pvecback.data()) *
                                 shear_g;
      }

      if (resolved_.idm_dr_idr &&
          (ppw->approx[ppw->index_ap_tca_idm_dr] == static_cast<int>(tca_idm_dr_on))) {
        const auto& idr_th_lay = IDM_DR_IDR_Species::idr_layout(
            *ppw->pv->species_layouts[resolved_.idm_dr_idr_index]);
        shear_idr = 0.5 * 8. / 15. / ppw->pvecthermo[thermodynamics_module_->index_th_dmu_idm_dr_] /
                    resolved_.idm_dr_idr->idr().alpha_idm_dr()[0] *
                    (y[idr_th_lay.idx_theta] + k2 * ppw->pvecmetric[ppw->index_mt_alpha]);

        ppw->rho_plus_p_shear += 4. / 3. * resolved_.idm_dr_idr->idr().Rho(ppw->pvecback.data()) *
                                 shear_idr;
      }

      /* fourth equation involving total shear */
      ppw->pvecmetric[ppw->index_mt_alpha_prime] =  //TBC
          gravity ? gravity->AlphaPrime(k, y, ppw)
                  : -2. * a_prime_over_a * ppw->pvecmetric[ppw->index_mt_alpha] +
                        y[ppw->pv->index_pt_eta] - 4.5 * (a2 / k2) * ppw->rho_plus_p_shear;
    }

    /* transform (delta_m, theta_m) of the current gauge into
       gauge-independent variables (you could comment this out if you
       really want gauge-dependent results) */

    // The comoving density is delta + 3aH sum[(rho+p) theta]/(k^2 sum rho). theta_m is
    // weighted by sum(rho+p), hence the factor (1+w_m): exact for any stable species.
    // Before #497 it was taken as 1, which a relativistic ncdm in delta_m violates by
    // its p/rho_m, about 1e-5 for m = 1e-3 eV today; Newtonian gauge cancels its
    // delta and velocity terms to (k/aH)^2 on super-horizon scales and turned that
    // into a 2.5% gap at k = 1e-5 h/Mpc. (Until 2.4.3 the factor was (-2 H'/H)
    // instead of 3aH, from a confusion between (1+w_total) and (1+w_matter), the
    // relevant one; the same typo is in the CLASSgal paper 1307.1459v1-v3.)
    //
    // Still exact only for stable species: a decaying one has rho' != -3aH(rho+p).
    if (has_source_delta_m_) {
      ppw->delta_m += 3. * ppw->pvecback[background_module_->index_bg_a_] *
                      ppw->pvecback[background_module_->index_bg_H_] * ppw->one_plus_w_m *
                      ppw->theta_m / k2;
    }

    if (has_source_delta_cb_) {
      ppw->delta_cb += 3. * ppw->pvecback[background_module_->index_bg_a_] *
                       ppw->pvecback[background_module_->index_bg_H_] * ppw->one_plus_w_cb *
                       ppw->theta_cb / k2;
    }

    if (has_source_theta_m_) {
      if (ppt->gauge == possible_gauges::synchronous) {
        ppw->theta_m += ppw->pvecmetric[ppw->index_mt_alpha] * k2;
      }
    }
    if (has_source_theta_cb_) {
      if (ppt->gauge == possible_gauges::synchronous) {
        ppw->theta_cb += ppw->pvecmetric[ppw->index_mt_alpha] * k2;  //check gauge transformation
      }
    }
  }
  /** - for vector modes */

  if (_vectors_) {
    /* Eq. 2.12 of 2410.03612 (A16 of astro-ph/9709066), the same in both gauges; the 3 because
       the densities of CLASS are 8piG/3 rho */
    ppw->pvecmetric[ppw->index_mt_V_prime] = -2. * a_prime_over_a * y[ppw->pv->index_pt_V] -
                                             3. * ppw->vector_source_pi / k;
  }

  /** - for tensor modes */

  if (_tensors_) {
    /* single einstein equation for tensor perturbations */
    ppw->pvecmetric[ppw->index_mt_gw_prime_prime] = -2. * a_prime_over_a *
                                                        y[ppw->pv->index_pt_gwdot] -
                                                    (k2 + 2. * pba->K) * y[ppw->pv->index_pt_gw] +
                                                    ppw->gw_source;
  }
}

void PerturbationsModule::perturb_total_stress_energy(int index_md,
                                                      double k,
                                                      double* y,
                                                      perturb_workspace* ppw) {
  /** Summary: */

  /** - wavenumber and scale factor related quantities */

  double a              = ppw->pvecback[background_module_->index_bg_a_];
  double a2             = a * a;
  double a_prime_over_a = ppw->pvecback[background_module_->index_bg_H_] * a;
  double k2             = k * k;

  /** - for scalar modes */

  if (_scalars_) {
    const double* pb         = ppw->pvecback.data();
    const perturb_vector* pv = ppw->pv.get();

    ppw->scalar_ctx.k          = k;
    ppw->scalar_ctx.k2         = k2;
    ppw->scalar_ctx.a          = a;
    ppw->scalar_ctx.a2         = a2;
    ppw->scalar_ctx.gauge      = static_cast<int>(ppt->gauge);
    ppw->scalar_ctx.idr_nature = resolved_.idr_nature;

    BaseSpecies::StressEnergyContribution total;
    BaseSpecies::StressEnergyContribution total_cold;
    BaseSpecies::StressEnergyContribution total_warm;  // module-owned accumulators

    /* Single pass: each species (or composite, via DelegateTally over its children)
       accumulates its stress-energy into `total` and folds its matter contribution
       into the cold/warm buckets (per-child, using the species' cached classification).
       A canonical scalar field's Newtonian StressEnergy reconstructs psi from the
       running shear in ppw->rho_plus_p_shear (active_species orders scalar fields last,
       see perturb_vector_init), so we keep that field synced from `total` after each
       species. See docs/superpowers/specs/2026-06-27-composite-child-iteration-and-matter-tally-design.md */
    ppw->rho_plus_p_shear = 0.;
    for (const auto& e : pv->active_species) {
      e.species->TallyStressEnergy(*e.layout, pv, y, pb, ppw, total, total_cold, total_warm);
      // Sync per active species (not per child): a composite's whole shear contribution
      // lands here at once. A scalar-field child inside a composite that needed the
      // running shear for Newtonian psi reconstruction would see a total missing its
      // siblings. Harmless today: Type-3 is synchronous-only and canonical scalar fields
      // carry zero shear; revisit before adding a Newtonian composite-with-scalar-field.
      ppw->rho_plus_p_shear = total.rho_plus_p_shear;
    }

    ppw->delta_rho        = total.delta_rho;
    ppw->rho_plus_p_theta = total.rho_plus_p_theta;
    ppw->delta_p          = total.delta_p;
    ppw->rho_plus_p_tot   = total.rho + total.p;
    // ppw->rho_plus_p_shear already holds total.rho_plus_p_shear (last sync above).

    if (has_source_delta_m_ && has_source_delta_cb_) {
      ppw->delta_cb = total_cold.delta_rho / total_cold.rho;
    }
    if ((has_source_delta_m_ || has_source_theta_m_) &&
        (has_source_delta_cb_ || has_source_theta_cb_)) {
      ppw->theta_cb      = total_cold.rho_plus_p_theta / (total_cold.rho + total_cold.p);
      ppw->one_plus_w_cb = (total_cold.rho + total_cold.p) / total_cold.rho;
    }

    if (auto* f = ppf_fluid()) {
      f->ComputePpf(k, a, a_prime_over_a, ppr, y, ppw);
      ppw->delta_rho        += ppw->delta_rho_fld;
      ppw->rho_plus_p_theta += ppw->rho_plus_p_theta_fld;
      ppw->delta_p          += ppw->delta_p_fld;
      ppw->rho_plus_p_tot   += f->Rho(pb) + f->P(pb);
    }

    if (has_source_delta_m_) {
      ppw->delta_m = (total_cold.delta_rho + total_warm.delta_rho) /
                     (total_cold.rho + total_warm.rho);
    }
    if (has_source_delta_m_ || has_source_theta_m_) {
      ppw->theta_m      = (total_cold.rho_plus_p_theta + total_warm.rho_plus_p_theta) /
                          ((total_cold.rho + total_cold.p) + (total_warm.rho + total_warm.p));
      ppw->one_plus_w_m = ((total_cold.rho + total_cold.p) + (total_warm.rho + total_warm.p)) /
                          (total_cold.rho + total_warm.rho);
    }
  }

  /** - for vector modes */

  if (_vectors_) {
    /* a^2 p pi^(1) summed over the free-streaming species (and the photons when their hierarchy is
       evolved). Under tight coupling the photon stress is suppressed by 1/kappa' and left out, as in
       class_public; under radiation streaming the photons and the ur hierarchy have none. */
    ppw->vector_source_pi = 0.;
    const double ssqrt3   = sqrt(1. - 2. * pba->K / k2);

    if ((ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
        (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
      const auto& g_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(
          *ppw->pv->photon_layout);
      ppw->vector_source_pi +=
          PhotonsSpecies::VectorStress(a2,
                                       all_species_.photons().Rho(ppw->pvecback.data()),
                                       resolved_.photons->VectorQuadrupole(g_lay, y),
                                       ssqrt3);
    }

    const auto& ur_lay = ppw->pv->vector_ur_layout;
    if (ur_lay.idx >= 0) {
      const double rho_fs = relativistic_hierarchy_rho(ppw->pvecback.data(),
                                                       ppt->vector_method ==
                                                           vm_massless_approximation);
      ppw->vector_source_pi +=
          PhotonsSpecies::VectorStress(a2,
                                       rho_fs,
                                       resolved_.photons
                                           ->VectorFreeStreamingMultipole(y + ur_lay.idx,
                                                                          ur_lay.size,
                                                                          2),
                                       ssqrt3);
    }

    /* ncdm with vector_method = exact: their own hierarchies */
    for (const auto& [species, layout] : ppw->pv->active_species) {
      species->ContributeVectorStress(*layout, a, ssqrt3, y, ppw);
    }
  }

  /** - for tensor modes */

  if (_tensors_) {
    ppw->gw_source = 0.0;

    /** - --> photon contribution to gravitational wave source: */
    if (ppw->approx[ppw->index_ap_rsa] ==
        static_cast<int>(rsa_off)) { /* if radiation streaming approximation is off */
      if (ppw->approx[ppw->index_ap_tca] ==
          static_cast<int>(tca_off)) { /* if tight-coupling approximation is off */
        ppw->gw_source +=
            resolved_.photons->TensorGwSource(static_cast<const PhotonsSpecies::PerturbLayout&>(
                                                  *ppw->pv->photon_layout),
                                              y,
                                              a2,
                                              all_species_.photons().Rho(ppw->pvecback.data()));
      }
      else {
        /* Tightly coupled photons still carry an anisotropic stress, of order h'/kappa'
           (C. Pitrou, class_public v3.4.0). Left out, h feels the photons only once tight
           coupling ends, and depends on when that happens (2e-3 in TT, and in EE and BB above
           l = 100). The stress of the closure's state is that of its F_0, in either basis.
           Leading order: the drift term needs h'', which this source is part of. */
        const PhotonsSpecies::TensorTcaClosure tca =
            PhotonsSpecies::TensorTightCoupling(y[ppw->pv->index_pt_gwdot],
                                                ppw->pvecthermo[thermodynamics_module_
                                                                    ->index_th_dkappa_]);
        ppw->gw_source += -_SQRT6_ * 4 * a2 * all_species_.photons().Rho(ppw->pvecback.data()) *
                          (1. / 15. * tca.F0);
      }
    }

    /** - --> ur contribution to gravitational wave source: */
    if (evolve_tensor_ur_) {
      const double rho_relativistic = relativistic_hierarchy_rho(ppw->pvecback.data(),
                                                                 ppt->tensor_method ==
                                                                     tm_massless_approximation);

      const auto& ur_tens_lay  = ppw->pv->tensor_ur_layout;
      ppw->gw_source          += (-_SQRT6_ * 4 * a2 * rho_relativistic *
                                  (1. / 15. * y[ur_tens_lay.idx_delta] +
                                   4. / 21. * y[ur_tens_lay.idx_shear] +
                                   1. / 35. * y[ur_tens_lay.idx_l3 + 1]));
    }

    /** - --> ncdm contribution to gravitational wave source: */
    if (evolve_tensor_ncdm_) {
      for (size_t i = 0; i < all_species_.size(); ++i) {
        const BaseSpecies* sp = all_species_[i];
        if (dynamic_cast<const NCDMSpecies*>(sp)) {
          sp->ContributeTensorGwSource(*ppw->pv->species_layouts[i], a, y, ppw);
        }
        else if (const auto* composite = dynamic_cast<const DNCDM_DR_Species*>(sp)) {
          composite->dncdm().ContributeTensorGwSource(DNCDM_DR_Species::dncdm_layout(
                                                          *ppw->pv->species_layouts[i]),
                                                      a,
                                                      y,
                                                      ppw);
        }
      }
    }
  }
}

/**
 * Compute the source functions (three terms for temperature, one for
 * E or B modes, etc.)
 *
 * @param tau                      Input: conformal time
 * @param y                        Input: vector of perturbations
 * @param dy                       Input: vector of time derivative of perturbations
 * @param index_tau                Input: index in the array tau_sampling
 * @param pppaw Input/Output: in input, all parameters needed by perturb_derivs, in output, source terms
 * @param error_message            Output: error message
 * @return the error status
 */

void PerturbationsModule::perturb_sources(
    double tau, double* y, double* dy, int index_tau, perturb_parameters_and_workspace* pppaw) {
  /** Summary: */

  /** - rename structure fields (just to avoid heavy notations) */

  int index_md                  = pppaw->index_md;
  int index_ic                  = pppaw->index_ic;
  int index_k                   = pppaw->index_k;
  double k                      = pppaw->k;
  struct perturb_workspace* ppw = pppaw->ppw;

  double* pvecback   = ppw->pvecback.data();
  double* pvecthermo = ppw->pvecthermo.data();
  double* pvecmetric = ppw->pvecmetric.data();

  /** - get background/thermo quantities in this point */

  background_module_->background_at_tau(tau,
                                        pba->normal_info,
                                        pba->inter_closeby,
                                        &(ppw->last_index_back),
                                        pvecback);

  double z = 1. / pvecback[background_module_->index_bg_a_] - 1.;

  thermodynamics_module_->thermodynamics_at_z(z,
                                              thermodynamics_module_->inter_closeby_,
                                              &(ppw->last_index_thermo),
                                              pvecback,
                                              pvecthermo);

  double a  = ppw->pvecback[background_module_->index_bg_a_];
  double a2 = a * a;

  double a_prime_over_a = pvecback[background_module_->index_bg_a_] *
                          pvecback[background_module_->index_bg_H_]; /* (a'/a)=aH */
  double a_prime_over_a_prime =
      pvecback[background_module_->index_bg_H_prime_] * pvecback[background_module_->index_bg_a_] +
      pow(pvecback[background_module_->index_bg_H_] * pvecback[background_module_->index_bg_a_],
          2); /* (a'/a)' = aH'+(aH)^2 */

  double P = 0.;

  /** - for scalars */
  if (_scalars_) {
    /** - --> compute metric perturbations */

    perturb_einstein(index_md, k, tau, y, ppw);

    /** - --> compute quantities depending on approximation schemes */

    const auto& g_src_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(
        *ppw->pv->photon_layout);
    const auto& b_src_lay = static_cast<const BaryonsSpecies::PerturbLayout&>(
        *ppw->pv->baryon_layout);

    double delta_g;
    if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
      delta_g = ppw->rsa_delta_g;
      P       = 0.;
    }
    else {
      delta_g = y[g_src_lay.idx_delta];
      if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on)) {
        P = 5. * ppw->s_l[2] * ppw->tca_shear_g / 8.; /* (2.5+0.5+2)shear_g/8 */
      }
      else {
        P = resolved_.photons->ScalarPolarisationSource(g_src_lay, y, ppw);
      }
    }

    /** - --> for each type, compute source terms */

    /* scalar temperature */
    if (has_source_t_) {
      /* check whether integrated Sachs-Wolf term should be included */
      int switch_isw = 1;
      if ((ppt->switch_eisw == 0) && (z >= ppt->eisw_lisw_split_z)) {
        switch_isw = 0;
      }
      if ((ppt->switch_lisw == 0) && (z < ppt->eisw_lisw_split_z)) {
        switch_isw = 0;
      }

      /* newtonian gauge: simplest form, not efficient numerically */
      /*
        if (ppt->gauge == newtonian) {
        _set_source_(index_tp_t0_) = pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * pvecmetric[ppw->index_mt_phi_prime] + pvecthermo[thermodynamics_module_->index_th_g_] * delta_g / 4.;
        _set_source_(index_tp_t1_) = pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * k* pvecmetric[ppw->index_mt_psi] + pvecthermo[thermodynamics_module_->index_th_g_] * y[b_src_lay.idx_theta]/k;
        _set_source_(index_tp_t2_) = pvecthermo[thermodynamics_module_->index_th_g_] * P;
        }
      */

      /* newtonian gauge: slightly more complicated form, but more efficient numerically */

      if (ppt->gauge == possible_gauges::newtonian) {
        _set_source_(index_tp_t0_) =
            ppt->switch_sw * pvecthermo[thermodynamics_module_->index_th_g_] *
                (delta_g / 4. + pvecmetric[ppw->index_mt_psi]) +
            switch_isw * (pvecthermo[thermodynamics_module_->index_th_g_] *
                              (y[ppw->pv->index_pt_phi] - pvecmetric[ppw->index_mt_psi]) +
                          pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * 2. *
                              pvecmetric[ppw->index_mt_phi_prime]) +
            ppt->switch_dop / k / k *
                (pvecthermo[thermodynamics_module_->index_th_g_] * dy[b_src_lay.idx_theta] +
                 pvecthermo[thermodynamics_module_->index_th_dg_] * y[b_src_lay.idx_theta]);

        _set_source_(index_tp_t1_) = switch_isw *
                                     pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * k *
                                     (pvecmetric[ppw->index_mt_psi] - y[ppw->pv->index_pt_phi]);

        _set_source_(index_tp_t2_) = ppt->switch_pol *
                                     pvecthermo[thermodynamics_module_->index_th_g_] * P;
      }

      /* synchronous gauge: simplest form, not efficient numerically */
      /*
        if (ppt->gauge == synchronous) {
        _set_source_(index_tp_t0_) = - pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * pvecmetric[ppw->index_mt_h_prime] / 6. + pvecthermo[thermodynamics_module_->index_th_g_] / 4. * delta_g;
        _set_source_(index_tp_t1_) = pvecthermo[thermodynamics_module_->index_th_g_] * y[b_src_lay.idx_theta] / k;
        _set_source_(index_tp_t2_) = pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * k*k* 2./3. * ppw->s_l[2] * pvecmetric[ppw->index_mt_alpha] + pvecthermo[thermodynamics_module_->index_th_g_] * P;
        }
      */

      /* synchronous gauge: slightly more complicated form, but more efficient numerically */

      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_t0_) =
            ppt->switch_sw * pvecthermo[thermodynamics_module_->index_th_g_] *
                (delta_g / 4. + pvecmetric[ppw->index_mt_alpha_prime]) +
            switch_isw * (pvecthermo[thermodynamics_module_->index_th_g_] *
                              (y[ppw->pv->index_pt_eta] - pvecmetric[ppw->index_mt_alpha_prime] -
                               2 * a_prime_over_a * pvecmetric[ppw->index_mt_alpha]) +
                          pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * 2. *
                              (pvecmetric[ppw->index_mt_eta_prime] -
                               a_prime_over_a_prime * pvecmetric[ppw->index_mt_alpha] -
                               a_prime_over_a * pvecmetric[ppw->index_mt_alpha_prime])) +
            ppt->switch_dop *
                (pvecthermo[thermodynamics_module_->index_th_g_] *
                     (dy[b_src_lay.idx_theta] / k / k + pvecmetric[ppw->index_mt_alpha_prime]) +
                 pvecthermo[thermodynamics_module_->index_th_dg_] *
                     (y[b_src_lay.idx_theta] / k / k + pvecmetric[ppw->index_mt_alpha]));

        _set_source_(index_tp_t1_) =
            switch_isw * pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] * k *
            (pvecmetric[ppw->index_mt_alpha_prime] +
             2. * a_prime_over_a * pvecmetric[ppw->index_mt_alpha] - y[ppw->pv->index_pt_eta]);

        _set_source_(index_tp_t2_) = ppt->switch_pol *
                                     pvecthermo[thermodynamics_module_->index_th_g_] * P;
      }
    }

    /* scalar polarization */
    if (has_source_p_) {
      /* all gauges. Note that the correct formula for the E source
         should have a minus sign, as shown in Hu & White. We put a
         plus sign to comply with the 'historical convention'
         established in CMBFAST and CAMB. */

      _set_source_(index_tp_p_) = sqrt(6.) * pvecthermo[thermodynamics_module_->index_th_g_] * P;
    }

    /* now, non-CMB sources */

    /* H_T_prime in N-body gauge. (H_T=3zeta where zeta is the comoving curvature perturbation.).
       See equation A.5 in 1811.00904.*/
    double H_T_Nb_prime = 0.;
    if (has_source_H_T_Nb_prime_) {
      double rho_plus_p_tot = (pvecback[background_module_->index_bg_rho_tot_] +
                               pvecback[background_module_->index_bg_p_tot_]);
      /* Well-conditioned form of H_T_Nb' = 3 zeta'. The naive momentum-constraint
         combination (-delta_p + p' theta/k^2 + shear) suffers a catastrophic
         cancellation deep in the super-horizon regime in Newtonian gauge: -delta_p
         and p' theta/k^2 are each O(1) and cancel to O(1e-4), so the finite
         integrator precision of the two terms surfaces as ~5% noise in H_T_Nb'
         (and hence in gamma). Rewrite it exactly (general, no super-horizon
         assumption) with the adiabatic sound speed c_a^2 = p'/rho' as
             H_T_Nb' = 3H/(rho+p) [ -delta_p_nad - c_a^2 delta_rho_com + shear ],
         where delta_p_nad = delta_p - c_a^2 delta_rho is the non-adiabatic pressure
         and delta_rho_com is the comoving density perturbation. delta_rho_com is
         taken from the Poisson equation (see perturb_einstein) as
         -(2/3) k^2 phi / a^2 instead of the algebraically equal
         delta_rho + 3H(rho+p) theta/k^2: both are the same quantity, but the phi
         form is manifestly O(k^2) and free of the cancellation, so it stays smooth
         on all scales. In synchronous gauge the terms do not cancel and this
         reproduces the previous result. The Poisson constraint carries the
         curvature factor s2_squared = 1 - 3K/k^2 (see perturb_einstein), so
         delta_rho_com = -(2/3)(k^2 s2_squared) phi / a^2; for flat models
         s2_squared = 1. */
      double s2_squared    = 1. - 3. * pba->K / (k * k);
      double ca2           = pvecback[background_module_->index_bg_p_tot_prime_] /
                             (-3. * a_prime_over_a * rho_plus_p_tot);
      double phi_bardeen   = (ppt->gauge == possible_gauges::newtonian)
                                 ? y[ppw->pv->index_pt_phi]
                                 : y[ppw->pv->index_pt_eta] -
                                       a_prime_over_a * pvecmetric[ppw->index_mt_alpha];
      double delta_rho_com = -2. / 3. * k * k * s2_squared * phi_bardeen / a2;
      double delta_p_nad   = ppw->delta_p - ca2 * ppw->delta_rho;
      H_T_Nb_prime         = 3. * a_prime_over_a / rho_plus_p_tot *
                             (-delta_p_nad - ca2 * delta_rho_com + ppw->rho_plus_p_shear);
      _set_source_(index_tp_H_T_Nb_prime_) = H_T_Nb_prime;
      /** gamma in Nbody gauge, see Eq. A.2 in 1811.00904. This stores only the
          partial value; the remaining -H_T_Nb'' term (conformal-time derivative
          of H_T_Nb') is added as a post-processing spline derivative in
          perturb_solve, because it cannot be formed analytically here (it needs
          the total shear derivative). */
      if (has_source_k2gamma_Nb_) {
        _set_source_(index_tp_k2gamma_Nb_) = -a_prime_over_a * H_T_Nb_prime +
                                             9. / 2. * a2 * ppw->rho_plus_p_shear;
      }
    }

    /* Bardeen potential -PHI_H = phi in Newtonian gauge */
    if (has_source_phi_) {
      if (ppt->gauge == possible_gauges::newtonian) {
        _set_source_(index_tp_phi_) = y[ppw->pv->index_pt_phi];
      }

      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_phi_) = y[ppw->pv->index_pt_eta] -
                                      a_prime_over_a * pvecmetric[ppw->index_mt_alpha];
      }
    }

    /* its derivative phi' */
    if (has_source_phi_prime_) {
      if (ppt->gauge == possible_gauges::newtonian) {
        _set_source_(index_tp_phi_prime_) = dy[ppw->pv->index_pt_phi];
      }

      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_phi_prime_) = dy[ppw->pv->index_pt_eta] -
                                            a_prime_over_a_prime * pvecmetric[ppw->index_mt_alpha] -
                                            a_prime_over_a * pvecmetric[ppw->index_mt_alpha_prime];
      }
    }

    /* diff of Bardeen potentials PHI_A-PHI_H = psi + phi in newtonian gauge */
    if (has_source_phi_plus_psi_) {
      if (ppt->gauge == possible_gauges::newtonian) {
        _set_source_(index_tp_phi_plus_psi_) = y[ppw->pv->index_pt_phi] +
                                               pvecmetric[ppw->index_mt_psi];
      }

      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_phi_plus_psi_) = y[ppw->pv->index_pt_eta] +
                                               pvecmetric[ppw->index_mt_alpha_prime];
      }
    }

    /* Bardeen potential PHI_A = psi in newtonian gauge */
    if (has_source_psi_) {
      if (ppt->gauge == possible_gauges::newtonian) {
        _set_source_(index_tp_psi_) = pvecmetric[ppw->index_mt_psi];
      }

      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_psi_) = a_prime_over_a * pvecmetric[ppw->index_mt_alpha] +
                                      pvecmetric[ppw->index_mt_alpha_prime];
      }
    }

    /* the metric potentials h and eta in synchronous gauge */
    if (ppt->gauge == possible_gauges::synchronous) {
      /* cdm is always on in synchronous gauge, see error message above that checks gauge and has_cdm */
      if (has_source_h_) {
        const auto& cdm_lay = static_cast<const CDMSpecies::PerturbLayout&>(*ppw->pv->cdm_layout);
        _set_source_(index_tp_h_) = -2 * y[cdm_lay.idx_delta];
      }

      if (has_source_h_prime_) {
        _set_source_(index_tp_h_prime_) = pvecmetric[ppw->index_mt_h_prime];
      }

      if (has_source_eta_) {
        _set_source_(index_tp_eta_) = y[ppw->pv->index_pt_eta];
      }

      if (has_source_eta_prime_) {
        _set_source_(index_tp_eta_prime_) = dy[ppw->pv->index_pt_eta];
      }
    }

    /* total matter overdensity (gauge-invariant, defined as in arXiv:1307.1459) */
    if (has_source_delta_m_) {
      _set_source_(index_tp_delta_m_) = ppw->delta_m;
    }

    /* cdm and baryon over density */
    if (has_source_delta_cb_) {
      _set_source_(index_tp_delta_cb_) = ppw->delta_cb;
    }

    /* compute the corrections that have to be applied to each (delta_i, theta_i) in N-body gauge */
    double theta_over_k2;
    double theta_shift;
    if (ppt->has_Nbody_gauge_transfers) {
      theta_over_k2 = ppw->rho_plus_p_theta / (pvecback[background_module_->index_bg_rho_tot_] +
                                               pvecback[background_module_->index_bg_p_tot_]);
      theta_shift   = H_T_Nb_prime;
      if (ppt->gauge == possible_gauges::synchronous) {
        theta_shift += pvecmetric[ppw->index_mt_alpha] * k * k;
      }
    }
    else {
      theta_over_k2 = 0.;
      theta_shift   = 0.;
    }

    PerturbSourceContext src_ctx;
    src_ctx.p_mod          = this;
    src_ctx.ppw            = ppw;
    src_ctx.index_md       = index_md;
    src_ctx.index_ic       = index_ic;
    src_ctx.index_k        = index_k;
    src_ctx.index_tau      = index_tau;
    src_ctx.k              = k;
    src_ctx.a              = a;
    src_ctx.a2             = a2;
    src_ctx.a_prime_over_a = a_prime_over_a;
    src_ctx.theta_over_k2  = theta_over_k2;
    src_ctx.theta_shift    = theta_shift;

    /* delta_tot */
    if (has_source_delta_tot_) {
      double rho_tot = pvecback[background_module_->index_bg_rho_tot_];
      /** We follow the (debatable) CMBFAST/CAMB convention of not including rho_lambda in rho_tot */
      if (resolved_.lambda) {
        rho_tot -= resolved_.lambda->Rho(pvecback);
      }

      _set_source_(index_tp_delta_tot_) =
          ppw->delta_rho / rho_tot + 3 * a_prime_over_a *
                                         (1 + pvecback[background_module_->index_bg_p_tot_] /
                                                  pvecback[background_module_->index_bg_rho_tot_]) *
                                         theta_over_k2;
    }

    // Species-specific sources (delta_g, theta_g, delta_b, theta_b, delta_cdm, ...).
    // Only source-emitting species are dispatched; in a standard run (no
    // dTk/mTk/k_output) pv->source_species is empty and this loop costs nothing.
    for (const auto& e : ppw->pv->source_species) {
      e.species->FillSources(*e.layout, y, dy, src_ctx);
    }

    /* total velocity  */
    if (has_source_theta_tot_) {
      _set_source_(index_tp_theta_tot_) = ppw->rho_plus_p_theta /
                                              (pvecback[background_module_->index_bg_rho_tot_] +
                                               pvecback[background_module_->index_bg_p_tot_]) +
                                          theta_shift;  // N-body gauge correction
    }

    /* total matter velocity (gauge-invariant, defined as in arXiv:1307.1459) */
    if (has_source_theta_m_) {
      _set_source_(index_tp_theta_m_) = ppw->theta_m;
    }

    /* cdm and baryon velocity */
    if (has_source_theta_cb_) {
      _set_source_(index_tp_theta_cb_) = ppw->theta_cb;
    }

    /* total velocity */
    if (has_source_theta_tot_) {
      _set_source_(index_tp_theta_tot_) = ppw->rho_plus_p_theta / ppw->rho_plus_p_tot +
                                          theta_shift;  // N-body gauge correction
    }
  }

  /** - for vectors: 2410.03612 eq. 2.26 (35 of astro-ph/9709066) in the Newtonian gauge. In the
      synchronous gauge the dipole is that of the synchronous frame, which moves the metric term
      from j = 1 (V') to j = 2 (V): 7.25 of 1909.13687 with B -> -V. The two give the same C_l,
      by parts, since the j = 1 radial function is k/sqrt(3) sqrt(1-2K/k^2) times the j = 2 one
      integrated. */
  if (_vectors_) {
    const VectorPhotonBaryonState st = vector_photon_baryon_state(y, k, ppw);
    const double g                   = pvecthermo[thermodynamics_module_->index_th_g_];
    const double exp_m_kappa         = pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_];
    const double V                   = y[ppw->pv->index_pt_V];

    if (has_source_t_) {
      if (ppt->gauge == possible_gauges::synchronous) {
        _set_source_(index_tp_vector_t1_) = g * st.theta_b;
        _set_source_(index_tp_t2_) =
            k * sqrt(1. - 2. * pba->K / (k * k)) / _SQRT3_ * V * exp_m_kappa + g * st.P;
      }
      else {
        /* V' from dy: the evolver interpolates y and dy to this time without calling
           perturb_derivs, so ppw->pvecmetric belongs to another time */
        _set_source_(index_tp_vector_t1_) = dy[ppw->pv->index_pt_V] * exp_m_kappa + g * st.theta_b;
        _set_source_(index_tp_t2_)        = g * st.P;
      }
    }

    /* the sign of CMBFAST and CAMB, as for scalars and tensors (Hu & White have the opposite) */
    if (has_source_p_) {
      _set_source_(index_tp_p_) = _SQRT6_ * g * st.P;
    }

    if (ppt->has_vector_velocity_transfers) {
      _set_source_(index_tp_V_)              = V;
      _set_source_(index_tp_vector_theta_g_) = st.theta_g;
      _set_source_(index_tp_vector_theta_b_) = st.theta_b;
      if (index_tp_vector_theta_ur_ >= 0) {
        const auto& ur_lay = ppw->pv->vector_ur_layout;
        _set_source_(index_tp_vector_theta_ur_) =
            (ur_lay.idx >= 0)
                ? resolved_.photons->VectorFreeStreamingMultipole(y + ur_lay.idx, ur_lay.size, 1)
                : ((ppt->gauge == possible_gauges::synchronous) ? -V : 0.);
      }
    }
  }

  /** - for tensors */
  if (_tensors_) {
    /** - --> compute quantities depending on approximation schemes */
    if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) {
      if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off)) {
        const auto& g_tsrc_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(
            *ppw->pv->photon_layout);
        P = resolved_.photons->TensorPolarisationSource(g_tsrc_lay, y);
      }
      else {
        const double dkappa = ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_];
        P                   = PhotonsSpecies::TensorTightCoupling(
                                  y[ppw->pv->index_pt_gwdot],
                                  dkappa,
                                  PhotonsSpecies::TensorTcaDrift(y[ppw->pv->index_pt_gwdot],
                                                                 dkappa,
                                                                 dy[ppw->pv->index_pt_gwdot], /* = gw'' */
                                                                 ppw->pvecthermo[thermodynamics_module_
                                                                                     ->index_th_ddkappa_]))
                                  .P2;
      }
    }
    else {
      P = 0.;
    }

    /* tensor temperature */
    if (has_source_t_) {
      _set_source_(index_tp_t2_) = -y[ppw->pv->index_pt_gwdot] *
                                       pvecthermo[thermodynamics_module_->index_th_exp_m_kappa_] +
                                   pvecthermo[thermodynamics_module_->index_th_g_] * P;
    }

    /* tensor polarization */
    if (has_source_p_) {
      /* Note that the correct formula for the polarization source
         should have a minus sign, as shown in Hu & White. We put a
         plus sign to comply with the 'historical convention'
         established in CMBFAST and CAMB. */

      _set_source_(index_tp_p_) = sqrt(6.) * pvecthermo[thermodynamics_module_->index_th_g_] * P;
    }
  }
}

/**
 * When testing the code or a cosmological model, it can be useful to
 * output perturbations at each step of integration (and not just the
 * delta's at each source sampling point, which is achieved simply by
 * asking for matter transfer functions). Then perturb_solve() hands
 * it to the evolver as print_variables, for the k values listed in
 * k_output_values; for every other k the option is left unset.
 *
 * @param tau                      Input: conformal time
 * @param y                        Input: vector of perturbations
 * @param dy                       Input: vector of its derivatives (already allocated)
 * @param pppaw Input: fixed parameters (e.g. indices)
 * @param error_message            Output: error message
 *
 */

void PerturbationsModule::perturb_print_variables(double tau,
                                                  double* y,
                                                  double* dy,
                                                  perturb_parameters_and_workspace* pppaw) {
  /** Summary: */

  /** - rename structure fields (just to avoid heavy notations) */

  double k     = pppaw->k;
  int index_md = pppaw->index_md;

  struct perturb_workspace* ppw = pppaw->ppw;
  double* pvecback              = ppw->pvecback.data();
  double* pvecthermo            = ppw->pvecthermo.data();
  double* pvecmetric            = ppw->pvecmetric.data();

  /** - update background/thermo quantities in this point */

  background_module_->background_at_tau(tau,
                                        pba->normal_info,
                                        pba->inter_closeby,
                                        &(ppw->last_index_back),
                                        pvecback);

  thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] - 1.,
                                              thermodynamics_module_->inter_closeby_,
                                              &(ppw->last_index_thermo),
                                              pvecback,
                                              pvecthermo);

  /** - update metric perturbations in this point */

  perturb_einstein(index_md, k, tau, y, ppw);

  double a = pvecback[background_module_->index_bg_a_];

  /** - calculate perturbed recombination */

  double delta_temp = 0.;
  double delta_chi  = 0.;
  if ((ppt->has_perturbed_recombination) &&
      (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
    delta_temp = y[ppw->pv->index_pt_perturbed_recombination_delta_temp];
    delta_chi  = y[ppw->pv->index_pt_perturbed_recombination_delta_chi];
  }

  /* Physics variables: used in _tensors_ block (UR multipoles set fresh there);
   * phi, psi, alpha computed in _scalars_ block for the gauge-potential output columns. */
  double delta_ur = 0.;
  double shear_ur = 0.;
  double phi      = 0.;
  double psi      = 0.;
  double alpha    = 0.;

  OutputTable& row = k_output_tables_[index_md][pppaw->index_ic][ppw->index_ikout];

  /** - for scalar modes */
  if (_scalars_) {
    /* gravitational potentials (phi and psi written directly to output columns) */
    if (ppt->gauge == possible_gauges::synchronous) {
      alpha = pvecmetric[ppw->index_mt_alpha];
      psi = pvecback[background_module_->index_bg_H_] * pvecback[background_module_->index_bg_a_] *
                alpha +
            pvecmetric[ppw->index_mt_alpha_prime];
      phi = y[ppw->pv->index_pt_eta] - pvecback[background_module_->index_bg_H_] *
                                           pvecback[background_module_->index_bg_a_] * alpha;
    }
    else if (ppt->gauge == possible_gauges::newtonian) {
      psi = pvecmetric[ppw->index_mt_psi];
      phi = y[ppw->pv->index_pt_phi];
    }
    else {
      psi = 0.0;
      phi = 0.0;
    }

    row.Set("tau [Mpc]", tau);
    row.Set("a", pvecback[background_module_->index_bg_a_]);
    // Indexed, not a counter alongside a range-for: species_layouts is parallel to
    // all_species_, and SpeciesCollection::operator[] exists for exactly this pairing.
    for (size_t i = 0; i < all_species_.size(); ++i) {
      all_species_[i]->AddPerturbationOutput(row, *ppw->pv->species_layouts[i], tau, y, *this, ppw);
    }
    row.Set("psi", psi);
    row.Set("phi", phi);
    /* perturbed recombination */
    if (ppt->has_perturbed_recombination) {
      row.Set("delta_Tb", delta_temp);
      row.Set("delta_chi", delta_chi);
    }
    row.EndRow();
  }
  /** - for vector modes: class_public's columns, in the TAM variables whatever the basis */

  if (_vectors_) {
    const VectorPhotonBaryonState st = vector_photon_baryon_state(y, k, ppw);
    const double V                   = y[ppw->pv->index_pt_V];
    const bool evolved = (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
                         (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off));

    row.Set("tau [Mpc]", tau);
    row.Set("a", pvecback[background_module_->index_bg_a_]);
    row.Set("V (vec. mod.)", V);
    row.Set("theta_b", st.theta_b);
    const PhotonsSpecies::VectorState g_state{st.theta_g, st.theta2_g};
    resolved_.photons
        ->AddVectorPerturbationOutput(row,
                                      static_cast<const PhotonsSpecies::PerturbLayout&>(
                                          *ppw->pv->photon_layout),
                                      y,
                                      evolved ? nullptr : &g_state);
    /* the slip v_b - v_g, which sources the magnetic field (2410.03612 section 2.3); under tight
       coupling straight from the slip, not as a difference of two nearly equal columns */
    row.Set("delta_v",
            (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on))
                ? vector_tight_coupling(y, k, ppw).slip
                : st.theta_b - st.theta_g);

    if (evolve_vector_ur_) {
      /* at rest in the Newtonian frame under radiation streaming */
      const auto& ur_lay = ppw->pv->vector_ur_layout;
      double N[4]        = {0., (ppt->gauge == possible_gauges::synchronous) ? -V : 0., 0., 0.};
      if (ur_lay.idx >= 0) {
        for (int l = 1; l <= 3; l++) {
          N[l] = resolved_.photons->VectorFreeStreamingMultipole(y + ur_lay.idx, ur_lay.size, l);
        }
      }
      row.Set("N_1", N[1]);
      row.Set("N_2", N[2]);
      row.Set("N_3", N[3]);
    }
    row.EndRow();
  }

  /** - for tensor modes: */

  if (_tensors_) {
    double l4_ur = 0.;

    /* The photons' columns come from the tight-coupling state while it stands in for their
       hierarchy. */
    std::optional<PhotonsSpecies::TensorTcaClosure> tca;
    if ((ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) &&
        (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on))) {
      const double dkappa = pvecthermo[thermodynamics_module_->index_th_dkappa_];
      // y, not ppw->pv->y: the evolver hands print_variables the state at the
      // output time, while pv->y is its own working vector (#136, PR #495).
      tca = PhotonsSpecies::
          TensorTightCoupling(y[ppw->pv->index_pt_gwdot],
                              dkappa,
                              PhotonsSpecies::TensorTcaDrift(y[ppw->pv->index_pt_gwdot],
                                                             dkappa,
                                                             dy[ppw->pv->index_pt_gwdot],
                                                             pvecthermo[thermodynamics_module_
                                                                            ->index_th_ddkappa_]));
    }

    if (evolve_tensor_ur_) {
      const auto& ur_pv_lay = ppw->pv->tensor_ur_layout;
      delta_ur              = y[ur_pv_lay.idx_delta];
      shear_ur              = y[ur_pv_lay.idx_shear];
      l4_ur                 = y[ur_pv_lay.idx_delta + 4];
    }

    row.Set("tau [Mpc]", tau);
    row.Set("a", pvecback[background_module_->index_bg_a_]);
    resolved_.photons
        ->AddTensorPerturbationOutput(row,
                                      static_cast<const PhotonsSpecies::PerturbLayout&>(
                                          *ppw->pv->photon_layout),
                                      y,
                                      tca ? &*tca : nullptr);
    row.Set("H (gw)", y[ppw->pv->index_pt_gw]);
    row.Set("Hdot (gwdot)", y[ppw->pv->index_pt_gwdot]);

    if (evolve_tensor_ur_) {
      row.Set("delta_ur", delta_ur);
      row.Set("shear_ur", shear_ur);
      row.Set("l4_ur", l4_ur);
    }

    /* Non-cold Dark Matter. Decaying NCDM with tensor modes is rejected in perturb_init
       (the guard where evolve_tensor_ncdm_ is set). */
    if (evolve_tensor_ncdm_) {
      for (size_t i = 0; i < all_species_.size(); ++i) {
        all_species_[i]
            ->AddTensorPerturbationOutput(row, *ppw->pv->species_layouts[i], k, a, y, pvecback);
      }
    }
    row.EndRow();
  }
}

/**
 * Compute derivative of all perturbations to be integrated
 *
 * For each mode (scalar/vector/tensor) and each wavenumber k, this
 * function computes the derivative of all values in the vector of
 * perturbed variables to be integrated.
 *
 * @param tau                      Input: conformal time
 * @param y                        Input: vector of perturbations
 * @param dy                       Output: vector of its derivatives (already allocated)
 * @param pppaw Input/Output: in input, fixed parameters (e.g. indices); in output, background and thermo quantities evaluated at tau.
 * @param error_message            Output: error message
 */

/**
 * Jacobian diagonal d(dy_i)/d(y_i) of the scalar perturbation RHS, for
 * evolver_etd. Species that report nothing leave their slots at zero, where the
 * phi functions reduce ETDRK4 to its explicit counterpart -- so the standard
 * sector is integrated exactly as it was.
 */
void PerturbationsModule::perturb_derivs_diagonal(double tau,
                                                  double* y,
                                                  double* diag,
                                                  perturb_parameters_and_workspace* pppaw) {
  perturb_workspace* ppw = pppaw->ppw;
  double* pvecback       = ppw->pvecback.data();

  std::fill(diag, diag + ppw->pv->pt_size, 0.);

  /* Same interpolation the RHS does, with the same flags and the same closeby
     hint: the two calls are at the same tau, so the hint stays warm. The
     diagonal deliberately re-derives its own background rather than reading
     whatever the last RHS left behind -- a diagonal paired with a DIFFERENT
     state than the RHS it linearises is the failure mode that stays stable
     while degrading the step for reasons nothing reports. */
  background_module_->background_at_tau(tau,
                                        pba->normal_info,
                                        pba->inter_closeby,
                                        &(ppw->last_index_back),
                                        pvecback);

  for (const auto& [species, layout] : ppw->pv->active_species) {
    species->PerturbDerivsDiagonal(*layout, tau, y, diag, *pppaw);
  }
}

void PerturbationsModule::perturb_derivs(double tau,
                                         double* y,
                                         double* dy,
                                         perturb_parameters_and_workspace* pppaw) {
  /** Summary: */

  /** - rename the fields of the input structure (just to avoid heavy notations) */

  double k                      = pppaw->k;
  double k2                     = k * k;
  int index_md                  = pppaw->index_md;
  struct perturb_workspace* ppw = pppaw->ppw;

  double* s_l               = ppw->s_l.data();
  double* pvecback          = ppw->pvecback.data();
  double* pvecthermo        = ppw->pvecthermo.data();
  double* pvecmetric        = ppw->pvecmetric.data();
  struct perturb_vector* pv = ppw->pv.get();

  /* multipole index, used throughout */
  int l;

  /* photon perturbations, used in scalars, vectors and tensors */
  double delta_g = 0.;
  double theta_g = 0.;

  /** - get background/thermo quantities in this point */

  background_module_->background_at_tau(tau,
                                        pba->normal_info,
                                        pba->inter_closeby,
                                        &(ppw->last_index_back),
                                        pvecback);

  thermodynamics_module_->thermodynamics_at_z(1. / pvecback[background_module_->index_bg_a_] -
                                                  1., /* redshift z=1/a-1 */
                                              thermodynamics_module_->inter_closeby_,
                                              &(ppw->last_index_thermo),
                                              pvecback,
                                              pvecthermo);

  /** - get metric perturbations with perturb_einstein() */
  perturb_einstein(index_md, k, tau, y, ppw);

  /** - compute related background quantities */

  double a              = pvecback[background_module_->index_bg_a_];
  double a2             = a * a;
  double a_prime_over_a = pvecback[background_module_->index_bg_H_] * a;
  double R = 4. / 3. * all_species_.photons().Rho(pvecback) / all_species_.baryons().Rho(pvecback);

  /** - Compute 'generalised cotK function of argument \f$ \sqrt{|K|}*\tau \f$, for closing hierarchy.
      (see equation 2.34 in arXiv:1305.3261): */
  double cotKgen;
  if (pba->sgnK == 0) {
    cotKgen = 1.0 / (k * tau);
  }
  else {
    double sqrt_absK = sqrt(fabs(pba->K));
    if (pba->K < 0) {
      cotKgen = sqrt_absK / k / tanh(sqrt_absK * tau);
    }
    else {
      cotKgen = sqrt_absK / k / tan(sqrt_absK * tau);
    }
  }

  ppw->cotKgen = cotKgen;

  double s2_squared = 1. - 3. * pba->K / k2;

  /** - for scalar modes: */
  if (_scalars_) {
    double metric_continuity = 0.;
    double metric_euler      = 0.;
    double metric_shear      = 0.;
    double metric_ufa_class  = 0.;

    /* perturbed recombination (just to simplify the notation) */
    double H0              = 0.;
    double Nnow            = 0.;
    double n_H             = 0.;
    double fHe             = 0.;
    double delta_temp      = 0.;
    double delta_chi       = 0.;
    double chi             = 0.;
    double alpha_rec       = 0.;
    double delta_alpha_rec = 0.;
    double a_rad           = 0.;
    double Compton_CR      = 0.;
    double Tb_in_K         = 0.;

    /** - --> (a) define short-cut notations for the scalar perturbations */
    const auto& g_dr_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(*pv->photon_layout);
    if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) {
      delta_g = y[g_dr_lay.idx_delta];
      theta_g = y[g_dr_lay.idx_theta];
    }

    const auto& b_dr_lay = static_cast<const BaryonsSpecies::PerturbLayout&>(*pv->baryon_layout);
    double delta_b       = y[b_dr_lay.idx_delta];
    double theta_b       = y[b_dr_lay.idx_theta];
    double cb2           = pvecthermo[thermodynamics_module_->index_th_cb2_];

    /** - --> (b) perturbed recombination **/

    if ((ppt->has_perturbed_recombination) &&
        (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
      delta_temp = y[ppw->pv->index_pt_perturbed_recombination_delta_temp];

      delta_chi = y[ppw->pv->index_pt_perturbed_recombination_delta_chi];
      chi       = pvecthermo[thermodynamics_module_->index_th_xe_];

      // Conversion of H0 in inverse seconds (pba->H0 is [H0/c] in inverse Mpcs)
      H0 = pba->H0 * _c_ / _Mpc_over_m_;

      //Computation of Nnow in SI units
      Nnow = 3. * H0 * H0 * pba->Omega0_b * (1. - thermodynamics_module_->YHe_) /
             (8. * _PI_ * _G_ * _m_H_);

      // total amount of hydrogen today
      n_H = Nnow / (a * a * a);

      // Helium-to-hydrogen ratio
      fHe = thermodynamics_module_->YHe_ / (_not4_ * (1 - thermodynamics_module_->YHe_));

      // The constant such that rho_gamma = a_rad * T^4
      a_rad = 8. / 15. * pow(_PI_, 5) * pow(_k_B_, 4) / pow(_c_ * _h_P_, 3);

      // Compton cooling rate in Mpc^(-1)
      Compton_CR = 8. / 3. * _sigma_ * a_rad / (_m_e_ * _c_ * _c_) * _Mpc_over_m_;

      // Temperature is already in Kelvin
      Tb_in_K = pvecthermo[thermodynamics_module_->index_th_Tb_];

      // Alpha in m^3/s, cf. Recfast paper
      alpha_rec = 1.14 * 4.309e-19 * pow((Tb_in_K * 1e-4), -0.6166) /
                  (1 + 0.6703 * pow((Tb_in_K * 1e-4), 0.53));

      // delta alpha, dimensionless
      delta_alpha_rec = (-0.6166 + 0.6703 * pow((Tb_in_K * 1e-4), 0.53) * (-0.6166 - 0.53)) /
                        (1 + 0.6703 * pow((Tb_in_K * 1e-4), 0.53)) * delta_temp;

    }  // end of perturbed recombination related quantities

    /** - --> (c) compute metric-related quantities (depending on gauge; additional gauges can be coded below)

        - Each continuity equation contains a term in (theta+metric_continuity) with
        metric_continuity = (h_prime/2) in synchronous gauge, (-3 phi_prime) in newtonian gauge

        - Each Euler equation contains a source term metric_euler with
        metric_euler = 0 in synchronous gauge, (k2 psi) in newtonian gauge

        - Each shear derivative equation contains a source term metric_shear equal to
        metric_shear = (h_prime+6eta_prime)/2 in synchronous gauge, 0 in newtonian gauge

        - metric_shear_prime is the derivative of metric_shear

        - In the ufa_class approximation, the leading-order source term is (h_prime/2) in synchronous gauge,
        (-3 (phi_prime+psi_prime)) in newtonian gauge: we approximate the later by (-6 phi_prime) */

    if (ppt->gauge == possible_gauges::synchronous) {
      metric_continuity = pvecmetric[ppw->index_mt_h_prime] / 2.;
      metric_euler      = 0.;
      metric_shear      = k2 * pvecmetric[ppw->index_mt_alpha];
      //metric_shear_prime = k2 * pvecmetric[ppw->index_mt_alpha_prime];
      metric_ufa_class = pvecmetric[ppw->index_mt_h_prime] / 2.;
    }

    if (ppt->gauge == possible_gauges::newtonian) {
      metric_continuity = -3. * pvecmetric[ppw->index_mt_phi_prime];
      metric_euler      = k2 * pvecmetric[ppw->index_mt_psi];
      metric_shear      = 0.;
      //metric_shear_prime = 0.;
      metric_ufa_class = -6. * pvecmetric[ppw->index_mt_phi_prime];
    }

    /** - --> (d) if some approximation schemes are turned on, enforce a few y[] values computed in perturb_einstein */

    if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
      delta_g = ppw->rsa_delta_g;
      theta_g = ppw->rsa_theta_g;
    }

    /** - --> (e-pre) populate scalar context for species PerturbDerivs */
    {
      auto& ctx             = ppw->scalar_ctx;
      ctx.k                 = k;
      ctx.k2                = k2;
      ctx.a                 = a;
      ctx.a2                = a2;
      ctx.a_prime_over_a    = a_prime_over_a;
      ctx.metric_continuity = metric_continuity;
      ctx.metric_euler      = metric_euler;
      ctx.metric_shear      = metric_shear;
      ctx.metric_ufa_class  = metric_ufa_class;
      ctx.cotKgen           = cotKgen;
      ctx.s2_squared        = s2_squared;
      ctx.delta_g           = delta_g;
      ctx.theta_g           = theta_g;
      ctx.delta_b           = delta_b;
      ctx.theta_b           = theta_b;
      ctx.b_idx_theta       = b_dr_lay.idx_theta;
      ctx.R                 = R;
      ctx.cb2               = cb2;
    }

    /** - --> (e) BEGINNING OF ACTUAL SYSTEM OF EQUATIONS OF EVOLUTION */

    /** - ---> photon temperature and baryon (species-delegated) */

    if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on)) {
      perturb_tca_slip_and_shear(y, pppaw);
    }

    /* Species contributions to the scalar perturbation ODE — single pass over
       the active (non-no-op) species. Non-scalars retain lexicographic order;
       scalar fields run last so their Newtonian stress-energy evaluation sees
       the complete accumulated shear. Photons/baryons are ordinary entries; the
       PPF fluid too (its dy[idx_Gamma] = Gamma_prime_fld is valid here because
       ComputePpf already ran in perturb_einstein() above). Order is otherwise
       free: each species reads scalar_ctx/y and writes only its own dy. */
    for (const auto& [species, layout] : pv->active_species) {
      species->PerturbDerivs(*layout, tau, y, dy, *pppaw);
    }

    /* perturbed recombination — derivatives of delta x_e and delta T_b. Runs
       after the species loop because it reads dy[baryon.idx_delta]. */
    if ((ppt->has_perturbed_recombination) &&
        (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_off))) {
      /* alpha * n_H is in inverse seconds, so we have to multiply it by Mpc_in_sec */
      dy[ppw->pv->index_pt_perturbed_recombination_delta_chi] =
          -alpha_rec * a * chi * n_H * (delta_alpha_rec + delta_chi + delta_b) * _Mpc_over_m_ / _c_;

      /* see the documentation for this formula */
      dy[ppw->pv->index_pt_perturbed_recombination_delta_temp] =
          2. / 3. * dy[b_dr_lay.idx_delta] -
          a * Compton_CR * pow(pba->T_cmb / a, 4) * chi / (1. + chi + fHe) *
              ((1. - pba->T_cmb / a / pvecthermo[thermodynamics_module_->index_th_Tb_]) *
                   (delta_g + delta_chi * (1. + fHe) / (1. + chi + fHe)) +
               pba->T_cmb / a / pvecthermo[thermodynamics_module_->index_th_Tb_] *
                   (delta_temp - 1. / 4. * delta_g));
    }

    /** - --> metric */

    if (ppt->gauge == possible_gauges::synchronous) {
      dy[pv->index_pt_eta] = pvecmetric[ppw->index_mt_eta_prime];
    }

    if (ppt->gauge == possible_gauges::newtonian) {
      dy[pv->index_pt_phi] = pvecmetric[ppw->index_mt_phi_prime];
    }
  }

  /** - vector mode: Cyril Pitrou's equations (class_public v3.4.0, 2410.03612 section 2) */
  if (_vectors_) {
    const double cb2    = pvecthermo[thermodynamics_module_->index_th_cb2_];
    const double dkappa = pvecthermo[thermodynamics_module_->index_th_dkappa_];
    const int idx_b =
        static_cast<const BaryonsSpecies::PerturbLayout&>(*pv->baryon_layout).idx_theta;
    const double V       = y[pv->index_pt_V];
    const double V_prime = pvecmetric[ppw->index_mt_V_prime];
    const bool newtonian = (ppt->gauge == possible_gauges::newtonian);
    /* R as in Hu & Sugiyama (and CAMB), 3 rho_b / (4 rho_g): the inverse of Ma & Bertschinger's */
    const double R = 3. / 4. * all_species_.baryons().Rho(pvecback) /
                     all_species_.photons().Rho(pvecback);
    /* {}_0 kappa_2^1 = sqrt(3 (k^2 - 2K)) */
    const double kappa0_2 = _SQRT3_ * sqrt(std::max(k2 - 2. * pba->K, 0.));

    if (ppw->approx[ppw->index_ap_tca] == static_cast<int>(tca_on)) {
      /* The baryon slot holds the tight-coupled fluid, v_fl = (v_g + R v_b)/(1 + R). Its Euler
         equation (2.35 of 2410.03612 in flat space, A18 with (40) of astro-ph/9709066 in curved
         space) keeps the photon quadrupole at first order, Theta_2 = 4/9 {}_0kappa_2 Theta_1^newt /
         kappa' (eq. 3.32): it is the leading term for the oct mode, whose fluid starts at rest,
         and it makes the hand-over to the hierarchy continuous. The slip v_b - v_g is (2.36), in
         curved space too, with the synchronous-frame fluid velocity. */
      const VectorTca tca  = vector_tight_coupling(y, k, ppw);
      ppw->tca_T2_vector   = tca.T2; /* for the hand-over in perturb_vector_init */
      ppw->tca_slip_vector = tca.slip;
      dy[idx_b]            = -a_prime_over_a * R / (1. + R) * y[idx_b] -
                             kappa0_2 / 5. / (1. + R) * ppw->tca_T2_vector;
      if (newtonian) {
        dy[idx_b] += V_prime + a_prime_over_a * R / (1. + R) * V;
      }
    }
    else {
      /* Baryons: 2.32 of 2410.03612 (A18 of astro-ph/9709066), dragged by the photon dipole. Under
         radiation streaming the photons are at rest in the Newtonian frame, the paper's choice
         (class_public's equation puts them at rest in the synchronous frame instead, and drops
         the 1/R of the drag). */
      double theta_g = (ppt->gauge == possible_gauges::synchronous) ? -V : 0.;
      if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) {
        theta_g = resolved_.photons->VectorDipole(static_cast<const PhotonsSpecies::PerturbLayout&>(
                                                      *pv->photon_layout),
                                                  y);
      }
      dy[idx_b] = -(1. - 3. * cb2) * a_prime_over_a * y[idx_b] - dkappa * (y[idx_b] - theta_g) / R;
      if (newtonian) {
        dy[idx_b] += V_prime + (1. - 3. * cb2) * a_prime_over_a * V;
      }
    }

    /** - --> species Boltzmann hierarchies (vector modes): the photons when evolved, the ncdm
        with vector_method = exact */
    for (const auto& [species, layout] : pv->active_species) {
      species->PerturbVectorDerivs(*layout, tau, y, dy, *pppaw);
    }

    /** - --> the relativistic-neutrino hierarchy, in the photons' basis */
    const auto& ur_lay = pv->vector_ur_layout;
    if (ur_lay.idx >= 0) {
      resolved_.photons->VectorFreeStreamingDerivs(y + ur_lay.idx,
                                                   dy + ur_lay.idx,
                                                   ur_lay.size,
                                                   V,
                                                   V_prime,
                                                   *pppaw);
    }

    /* the metric perturbation V, in both gauges */
    dy[pv->index_pt_V] = V_prime;
  }

  /** - tensor modes: */
  if (_tensors_) {
    /** - --> species Boltzmann hierarchies (tensor modes) */
    for (const auto& [species, layout] : pv->active_species) {
      species->PerturbTensorDerivs(*layout, tau, y, dy, *pppaw);
    }

    /** - --> relativistic-neutrino tensor hierarchy (pv-owned: ur and/or
        massless-approximated ncdm), sourced by the gravitational waves. */
    if (evolve_tensor_ur_) {
      const auto& ur_lay  = pv->tensor_ur_layout;
      const int idx_delta = ur_lay.idx_delta;
      const int idx_theta = ur_lay.idx_theta;
      const int idx_shear = ur_lay.idx_shear;
      const int idx_l3    = ur_lay.idx_l3;
      const int l_max     = ur_lay.l_max;

      dy[idx_delta] = -4. / 3. * y[idx_theta] + _SQRT6_ * y[pv->index_pt_gwdot];

      dy[idx_theta] = k2 * (y[idx_delta] / 4. - s2_squared * y[idx_shear]);

      dy[idx_shear] = (4. / 15. * y[idx_theta] - 3. / 10. * k * s_l[3] / s_l[2] * y[idx_shear + 1]);

      l          = 3;
      dy[idx_l3] = k / (2. * l + 1.) *
                   (l * 2. * s_l[l] * s_l[2] * y[idx_shear] -
                    (l + 1.) * s_l[l + 1] * y[idx_l3 + 1]);

      for (l = 4; l < l_max; l++) {
        dy[idx_delta + l] = k / (2. * l + 1) *
                            (l * s_l[l] * y[idx_delta + l - 1] -
                             (l + 1.) * s_l[l + 1] * y[idx_delta + l + 1]);
      }

      l                 = l_max;
      dy[idx_delta + l] = k *
                          (s_l[l] * y[idx_delta + l - 1] - (1. + l) * cotKgen * y[idx_delta + l]);
    }

    /** - --> tensor metric perturbation h (gravitational waves) */
    dy[pv->index_pt_gw] = y[pv->index_pt_gwdot];

    /** - --> its time-derivative */
    dy[pv->index_pt_gwdot] = pvecmetric[ppw->index_mt_gw_prime_prime];
  }
}

/**
 * Compute the baryon-photon slip (theta_g - theta_b)' and the photon
 * shear in the tight-coupling approximation
 *
 * @param y                        Input: vector of perturbations
 * @param pppaw Input/Output: in input, fixed parameters (e.g. indices); in output, slip and shear
 * @param error_message            Output: error message
 */

void PerturbationsModule::perturb_tca_slip_and_shear(const double* y,
                                                     perturb_parameters_and_workspace* pppaw) {
  /** Summary: */

  /** - rename the fields of the input structure (just to avoid heavy notations) */

  double k  = pppaw->k;
  double k2 = k * k;

  struct perturb_workspace* ppw = pppaw->ppw;

  double* pvecback          = ppw->pvecback.data();
  double* pvecthermo        = ppw->pvecthermo.data();
  double* pvecmetric        = ppw->pvecmetric.data();
  struct perturb_vector* pv = ppw->pv.get();

  /** - compute related background quantities */

  double a                   = pvecback[background_module_->index_bg_a_];
  double a_prime_over_a      = pvecback[background_module_->index_bg_H_] * a;
  double a_primeprime_over_a = pvecback[background_module_->index_bg_H_prime_] * a +
                               2. * a_prime_over_a * a_prime_over_a;
  double R = 4. / 3. * all_species_.photons().Rho(pvecback) / all_species_.baryons().Rho(pvecback);
  double s2_squared = 1. - 3. * pba->K / k2;

  /** - --> (a) define short-cut notations for the scalar perturbations */
  const auto& g_tca_lay = static_cast<const PhotonsSpecies::PerturbLayout&>(*pv->photon_layout);
  const auto& b_tca_lay = static_cast<const BaryonsSpecies::PerturbLayout&>(*pv->baryon_layout);
  double delta_g        = 0.;
  double theta_g        = 0.;
  if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_off)) {
    delta_g = y[g_tca_lay.idx_delta];
    theta_g = y[g_tca_lay.idx_theta];
  }
  double delta_b = y[b_tca_lay.idx_delta];
  double theta_b = y[b_tca_lay.idx_theta];
  double cb2     = pvecthermo[thermodynamics_module_->index_th_cb2_];
  /* during TCA one can show that sound speed = adiabatic sound speed,
     so no need to take into account corrections from perturbed
     recombination here */

  /** - --> (b) define short-cut notations used only in tight-coupling approximation */
  double tau_c = 1. / pvecthermo[thermodynamics_module_->index_th_dkappa_]; /* inverse of opacity */
  double dtau_c        = -pvecthermo[thermodynamics_module_->index_th_ddkappa_] * tau_c *
                         tau_c;           /* its first derivative wrt conformal time */
  double F             = tau_c / (1 + R); /* F = tau_c/(1+R) */
  double F_prime       = 0.;
  double F_prime_prime = 0.;
  if (ppr->tight_coupling_approximation >= static_cast<int>(tca_method::second_order_CLASS)) {
    F_prime = dtau_c / (1 + R) +
              tau_c * a_prime_over_a * R / (1 + R) /
                  (1 + R); /*F' needed by second_order_CLASS and compromise_CLASS */
    if (ppr->tight_coupling_approximation == static_cast<int>(tca_method::second_order_CLASS)) {
      F_prime_prime = (-pvecthermo[thermodynamics_module_->index_th_dddkappa_] * tau_c *
                           tau_c /* F'' needed by second_order_CLASS only */
                       + 2. * pvecthermo[thermodynamics_module_->index_th_ddkappa_] *
                             pvecthermo[thermodynamics_module_->index_th_ddkappa_] * tau_c * tau_c *
                             tau_c) /
                          (1 + R) +
                      2. * dtau_c * a_prime_over_a * R / (1 + R) / (1 + R) +
                      tau_c *
                          ((a_primeprime_over_a - 2. * a_prime_over_a * a_prime_over_a) +
                           2. * a_prime_over_a * a_prime_over_a * R / (1 + R)) *
                          R / (1 + R) / (1 + R);
    }
  }

  /** - --> (c) compute metric-related quantities (depending on gauge; additional gauges can be coded below)

      - Each continuity equation contains a term in (theta+metric_continuity) with
      metric_continuity = (h_prime/2) in synchronous gauge, (-3 phi_prime) in newtonian gauge

      - Each Euler equation contains a source term metric_euler with
      metric_euler = 0 in synchronous gauge, (k2 psi) in newtonian gauge

      - Each shear derivative equation contains a source term metric_shear equal to
      metric_shear = (h_prime+6eta_prime)/2 in synchronous gauge, 0 in newtonian gauge

      - metric_shear_prime is the derivative of metric_shear

      - In the ufa_class approximation, the leading-order source term is (h_prime/2) in synchronous gauge,
      (-3 (phi_prime+psi_prime)) in newtonian gauge: we approximate the later by (-6 phi_prime) */

  double metric_continuity  = 0.;
  double metric_euler       = 0.;
  double metric_shear       = 0.;
  double metric_shear_prime = 0.;

  if (ppt->gauge == possible_gauges::synchronous) {
    metric_continuity  = pvecmetric[ppw->index_mt_h_prime] / 2.;
    metric_euler       = 0.;
    metric_shear       = k2 * pvecmetric[ppw->index_mt_alpha];
    metric_shear_prime = k2 * pvecmetric[ppw->index_mt_alpha_prime];
  }

  if (ppt->gauge == possible_gauges::newtonian) {
    metric_continuity  = -3. * pvecmetric[ppw->index_mt_phi_prime];
    metric_euler       = k2 * pvecmetric[ppw->index_mt_psi];
    metric_shear       = 0.;
    metric_shear_prime = 0.;
  }

  /** - --> (d) if some approximation schemes are turned on, enforce a few y[ ] values computed in perturb_einstein */

  /* free-streaming photon velocity */
  if (ppw->approx[ppw->index_ap_rsa] == static_cast<int>(rsa_on)) {
    theta_g = ppw->rsa_theta_g;
  }

  /** - ---> like Ma & Bertschinger */
  double slip = 0.;
  if (ppr->tight_coupling_approximation == static_cast<int>(tca_method::first_order_MB)) {
    slip = 2. * R / (1. + R) * a_prime_over_a * (theta_b - theta_g) +
           F * (-a_primeprime_over_a * theta_b +
                k2 * (-a_prime_over_a * delta_g / 2. + cb2 * (-theta_b - metric_continuity) -
                      4. / 3. * (-theta_g - metric_continuity) / 4.) -
                a_prime_over_a * metric_euler);
  }

  /** - ---> relax assumption dkappa~a\f$^{-2}\f$ (like in CAMB) */
  if ((ppr->tight_coupling_approximation == static_cast<int>(tca_method::first_order_CAMB)) ||
      (ppr->tight_coupling_approximation == static_cast<int>(tca_method::compromise_CLASS))) {
    slip = (dtau_c / tau_c - 2. * a_prime_over_a / (1. + R)) * (theta_b - theta_g) +
           F * (-a_primeprime_over_a * theta_b +
                k2 * (-a_prime_over_a * delta_g / 2. + cb2 * (-theta_b - metric_continuity) -
                      4. / 3. * (-theta_g - metric_continuity) / 4.) -
                a_prime_over_a * metric_euler);
  }

  /** - ---> also relax assumption cb2~a\f$^{-1}\f$ */
  if ((ppr->tight_coupling_approximation == static_cast<int>(tca_method::first_order_CLASS)) ||
      (ppr->tight_coupling_approximation == static_cast<int>(tca_method::second_order_CLASS))) {
    slip = (dtau_c / tau_c - 2. * a_prime_over_a / (1. + R)) * (theta_b - theta_g) +
           F * (-a_primeprime_over_a * theta_b +
                k2 * (-a_prime_over_a * delta_g / 2. +
                      pvecthermo[thermodynamics_module_->index_th_dcb2_] * delta_b +
                      cb2 * (-theta_b - metric_continuity) -
                      4. / 3. * (-theta_g - metric_continuity) / 4.) -
                a_prime_over_a * metric_euler);
  }

  /** - ---> intermediate quantities for 2nd order tca: shear_g at first order in tight-coupling */
  double shear_g = 16. / 45. * tau_c * (theta_g + metric_shear);
  /* (Ma & Bertschinger give (1/9)*(4/3) instead of (2/15)*(4/3)
     because they didn't include the contribution of G_gamma0
     and G_gamma2, which are of the same order as sigma_g. This
     was already consistently included in CAMB) */

  /** - ---> intermediate quantities for 2nd order tca: zero order for theta_b' = theta_g' */
  double theta_prime = (-a_prime_over_a * theta_b + k2 * (cb2 * delta_b + R / 4. * delta_g)) /
                           (1. + R) +
                       metric_euler;

  /** - ---> intermediate quantities for 2nd order tca: shear_g_prime at first order in tight-coupling */
  double shear_g_prime =
      16. / 45. * (tau_c * (theta_prime + metric_shear_prime) + dtau_c * (theta_g + metric_shear));

  /** - ---> 2nd order as in CRS*/
  if (ppr->tight_coupling_approximation == static_cast<int>(tca_method::second_order_CRS)) {
    if (ppt->gauge == possible_gauges::newtonian) {
      class_stop(
          "the second_order_CRS approach to tight-coupling is coded in synchronous gauge, "
          "not newtonian: change gauge or try another tight-coupling scheme");
    }

    if (ppt->gauge == possible_gauges::synchronous) {
      class_test(pba->sgnK != 0,
                 "the second_order_CRS approach to tight-coupling is coded in the flat case only: "
                 "for non-flat try another tight-coupling scheme");

      /* infer Delta from h'' using Einstein equation */

      double Delta = 2 * k2 * y[pv->index_pt_eta] -
                     2 * a_prime_over_a * pvecmetric[ppw->index_mt_h_prime] -
                     pvecmetric[ppw->index_mt_h_prime_prime];

      /* monster expression for slip at second-order in tight-coupling */
      slip = (-2. / (1. + R) * a_prime_over_a -
              pvecthermo[thermodynamics_module_->index_th_ddkappa_] /
                  pvecthermo[thermodynamics_module_->index_th_dkappa_]) *
                 (theta_b - theta_g) +
             (-a_primeprime_over_a * theta_b - k2 * a_prime_over_a * (delta_g / 2. - 2. * shear_g) +
              k2 * (cb2 * (-theta_b - metric_continuity) -
                    4. / 3. * (-theta_g - metric_continuity) / 4. + shear_g_prime)) /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] / (1. + R) -
             2. * R *
                 (3. * a_prime_over_a * a_prime_over_a * cb2 +
                  (1. + R) * (a_primeprime_over_a - a_prime_over_a * a_prime_over_a) -
                  3. * a_prime_over_a * a_prime_over_a) /
                 (1. + R) / (1. + R) / (1. + R) * (theta_b - theta_g) /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] +
             (a_primeprime_over_a * a_prime_over_a * ((2. - 3. * cb2) * R - 2.) * theta_b /
                  (1. + R) +
              a_prime_over_a * k2 * (1. - 3. * cb2) * theta_b / 3. / (1. + R) +
              a_primeprime_over_a * k2 * cb2 * delta_b / (1. + R) +
              k2 * k2 * (3. * cb2 - 1.) * cb2 * delta_b / 3. / (1. + R) +
              k2 * k2 * R * (3. * cb2 - 1.) * delta_g / 12. / (1. + R) +
              a_primeprime_over_a * k2 * (2. + 3. * R) * delta_g / 4. / (1. + R) +
              a_prime_over_a * a_prime_over_a * k2 * ((2. - 3. * cb2) * R - 1.) * delta_g / 2. /
                  (1. + R) +
              a_prime_over_a * k2 * cb2 * (1. + (3. * cb2 - 2.) * R) *
                  (-theta_b - metric_continuity) / (1. + R) +
              a_prime_over_a * k2 * (2. + (5. - 3. * cb2) * R) * 4. / 3. *
                  (-theta_g - metric_continuity) / 4. / (1. + R) +
              a_prime_over_a * (1. - 3. * cb2) * k2 * 2. * metric_shear / 3. +
              k2 * k2 * (3. * cb2 - 1.) * y[pv->index_pt_eta] / 3. +
              2. * a_prime_over_a * k2 * (3. * cb2 - 1.) * pvecmetric[ppw->index_mt_eta_prime] +
              k2 * (1. - 3. * cb2) * Delta / 6.) /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] / (1. + R) / (1. + R) -
             (4. * a_primeprime_over_a * theta_b - 4. * k2 * cb2 * (-theta_b - metric_continuity) +
              2. * a_prime_over_a * k2 * delta_g + k2 * 4. / 3. * (-theta_g - metric_continuity)) /
                 2. / (1. + R) / (1. + R) * pvecthermo[thermodynamics_module_->index_th_ddkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] +
             4. * a_prime_over_a * R / (1. + R) / (1. + R) *
                 pvecthermo[thermodynamics_module_->index_th_ddkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] /
                 pvecthermo[thermodynamics_module_->index_th_dkappa_] * (theta_b - theta_g);

      /* second-order correction to shear */
      shear_g = (1. - 11. / 6. * dtau_c) * shear_g -
                11. / 6. * tau_c * 16. / 45. * tau_c *
                    (theta_prime + k2 * pvecmetric[ppw->index_mt_alpha_prime]);
    }
  }

  /** - ---> 2nd order like in CLASS paper */
  if (ppr->tight_coupling_approximation == static_cast<int>(tca_method::second_order_CLASS)) {
    if (ppt->gauge == possible_gauges::newtonian) {
      class_stop(
          "the second_order_CLASS approach to tight-coupling is coded in synchronous gauge, "
          "not newtonian: change gauge or try another tight-coupling scheme");
    }

    if (ppt->gauge == possible_gauges::synchronous) {
      /* zero order for theta_b'' = theta_g'' */
      double theta_prime_prime =
          ((R - 1.) * a_prime_over_a * theta_prime -
           (a_primeprime_over_a - a_prime_over_a * a_prime_over_a) * theta_b +
           k2 * (pvecthermo[thermodynamics_module_->index_th_dcb2_] * delta_b +
                 cb2 * (-theta_b - metric_continuity) - a_prime_over_a * R / 4. * delta_g +
                 R / 4. * 4. / 3. * (-theta_g - metric_continuity))) /
          (1. + R);

      /* zero-order quantities g0, g0', go'' */
      double g0       = -a_prime_over_a * theta_b + k2 * (cb2 * delta_b - delta_g / 4.);
      double g0_prime = -a_prime_over_a * theta_prime -
                        (a_primeprime_over_a - a_prime_over_a * a_prime_over_a) * theta_b +
                        k2 *
                            (pvecthermo[thermodynamics_module_->index_th_dcb2_] * delta_b +
                             (1. / 3. - cb2) * (theta_b + 0.5 * pvecmetric[ppw->index_mt_h_prime]));
      double g0_prime_prime =
          -a_prime_over_a * theta_prime_prime -
          2. * (a_primeprime_over_a - a_prime_over_a * a_prime_over_a) * theta_prime -
          (2. * a_prime_over_a * a_prime_over_a * a_prime_over_a -
           3. * a_primeprime_over_a * a_prime_over_a) *
              theta_b +
          k2 * (pvecthermo[thermodynamics_module_->index_th_ddcb2_] * delta_b -
                2. * pvecthermo[thermodynamics_module_->index_th_dcb2_] *
                    (theta_b + 0.5 * pvecmetric[ppw->index_mt_h_prime]) +
                (1. / 3. - cb2) * (theta_prime + 0.5 * pvecmetric[ppw->index_mt_h_prime_prime]));

      /* slip at second order */
      slip = (1. - 2 * a_prime_over_a * F) * slip +
             F * k2 * s2_squared * (2. * a_prime_over_a * shear_g + shear_g_prime) -
             F * (F_prime_prime * g0 + 2. * F_prime * g0_prime + F * g0_prime_prime);

      /* second-order correction to shear */
      shear_g = (1. - 11. / 6. * dtau_c) * shear_g -
                11. / 6. * tau_c * 16. / 45. * tau_c * (theta_prime + metric_shear_prime);
    }
  }

  /** - ---> add only the most important 2nd order terms */
  if (ppr->tight_coupling_approximation == static_cast<int>(tca_method::compromise_CLASS)) {
    /* slip at second order (only leading second-order terms) */
    slip = (1. - 2. * a_prime_over_a * F) * slip +
           F * k2 *
               (2. * a_prime_over_a * s2_squared * shear_g + s2_squared * shear_g_prime -
                (1. / 3. - cb2) * (F * theta_prime + 2. * F_prime * theta_b));

    /* second-order correction to shear */
    shear_g = (1. - 11. / 6. * dtau_c) * shear_g -
              11. / 6. * tau_c * 16. / 45. * tau_c * (theta_prime + metric_shear_prime);
  }

  /** - ---> store tight-coupling values of photon shear and its derivative */

  ppw->tca_shear_g = shear_g;
  ppw->tca_slip    = slip;
}

/**
 * Compute the density delta and velocity theta of photons and
 * ultra-relativistic neutrinos in the radiation streaming
 * approximation
 *
 * @param k                        Input: wavenumber
 * @param y                        Input: vector of perturbations
 * @param a_prime_over_a           Input: a'/a
 * @param pvecthermo               Input: vector of thermodynamics quantites
 * @param ppw                      Input/Output: in input, fixed parameters (e.g. indices); in output, delta and theta
 */

void PerturbationsModule::perturb_rsa_delta_and_theta(
    double k, const double* y, double a_prime_over_a, double* pvecthermo, perturb_workspace* ppw) {
  double k2 = k * k;

  class_test(ppw->approx[ppw->index_ap_rsa] == (int) rsa_off,
             "this function should not have been called now, bug was introduced");

  // formulas below TBC for curvaturema

  const auto& b_rsa_lay = static_cast<const BaryonsSpecies::PerturbLayout&>(
      *ppw->pv->baryon_layout);

  /* newtonian gauge */
  if (ppt->gauge == possible_gauges::newtonian) {
    if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_null)) {
      ppw->rsa_delta_g = 0.;
      ppw->rsa_theta_g = 0.;
    }
    else {
      ppw->rsa_delta_g = -4. * y[ppw->pv->index_pt_phi];
      ppw->rsa_theta_g = 6. * ppw->pvecmetric[ppw->index_mt_phi_prime];
    }

    if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_MD_with_reio)) {
      ppw->rsa_delta_g += -4. / k2 * ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] *
                          y[b_rsa_lay.idx_theta];

      ppw->rsa_theta_g += 3. / k2 *
                          (ppw->pvecthermo[thermodynamics_module_->index_th_ddkappa_] *
                               y[b_rsa_lay.idx_theta] +
                           ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] *
                               (-a_prime_over_a * y[b_rsa_lay.idx_theta] +
                                ppw->pvecthermo[thermodynamics_module_->index_th_cb2_] * k2 *
                                    y[b_rsa_lay.idx_delta] +
                                k2 * y[ppw->pv->index_pt_phi]));
    }

    if (!resolved_.ur.empty()) {
      if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_null)) {
        ppw->rsa_delta_ur = 0.;
        ppw->rsa_theta_ur = 0.;
      }
      else {
        ppw->rsa_delta_ur = -4. * y[ppw->pv->index_pt_phi];
        ppw->rsa_theta_ur = 6. * ppw->pvecmetric[ppw->index_mt_phi_prime];
      }
    }
  }

  /* synchronous gauge */
  if (ppt->gauge == possible_gauges::synchronous) {
    if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_null)) {
      ppw->rsa_delta_g = 0.;
      ppw->rsa_theta_g = 0.;
    }
    else {
      ppw->rsa_delta_g = 4. / k2 *
                         (a_prime_over_a * ppw->pvecmetric[ppw->index_mt_h_prime] -
                          k2 * y[ppw->pv->index_pt_eta]);
      ppw->rsa_theta_g = -0.5 * ppw->pvecmetric[ppw->index_mt_h_prime];
    }

    if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_MD_with_reio)) {
      ppw->rsa_delta_g += -4. / k2 * ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] *
                          (y[b_rsa_lay.idx_theta] + 0.5 * ppw->pvecmetric[ppw->index_mt_h_prime]);

      ppw->rsa_theta_g +=
          3. / k2 *
          (ppw->pvecthermo[thermodynamics_module_->index_th_ddkappa_] *
               (y[b_rsa_lay.idx_theta] + 0.5 * ppw->pvecmetric[ppw->index_mt_h_prime]) +
           ppw->pvecthermo[thermodynamics_module_->index_th_dkappa_] *
               (-a_prime_over_a * y[b_rsa_lay.idx_theta] +
                ppw->pvecthermo[thermodynamics_module_->index_th_cb2_] * k2 *
                    y[b_rsa_lay.idx_delta] -
                a_prime_over_a * ppw->pvecmetric[ppw->index_mt_h_prime] +
                k2 * y[ppw->pv->index_pt_eta]));
    }

    if (!resolved_.ur.empty()) {
      if (ppr->radiation_streaming_approximation == static_cast<int>(rsa_method::rsa_null)) {
        ppw->rsa_delta_ur = 0.;
        ppw->rsa_theta_ur = 0.;
      }
      else {
        ppw->rsa_delta_ur = 4. / k2 *
                            (a_prime_over_a * ppw->pvecmetric[ppw->index_mt_h_prime] -
                             k2 * y[ppw->pv->index_pt_eta]);
        ppw->rsa_theta_ur = -0.5 * ppw->pvecmetric[ppw->index_mt_h_prime];
      }
    }
  }

  /* update total delta and theta given rsa approximation results */

  ppw->delta_rho += all_species_.photons().Rho(ppw->pvecback.data()) * ppw->rsa_delta_g;
  ppw->delta_p   += 1. / 3. * all_species_.photons().Rho(ppw->pvecback.data()) * ppw->rsa_delta_g;
  ppw->rho_plus_p_theta += 4. / 3. * all_species_.photons().Rho(ppw->pvecback.data()) *
                           ppw->rsa_theta_g;

  for (const BaseSpecies* sp : resolved_.ur) {
    const double rho_ur    = sp->Rho(ppw->pvecback.data());
    ppw->delta_rho        += rho_ur * ppw->rsa_delta_ur;
    ppw->delta_p          += 1. / 3. * rho_ur * ppw->rsa_delta_ur;
    ppw->rho_plus_p_theta += 4. / 3. * rho_ur * ppw->rsa_theta_ur;
  }
}

/**
 * Compute the density delta and velocity theta of interacting dark
 * radiation in its streaming approximation
 *
 * @param k                        Input: wavenumber
 * @param y                        Input: vector of perturbations
 * @param a_prime_over_a           Input: a'/a
 * @param pvecthermo               Input: vector of thermodynamics quantites
 * @param ppw                      Input/Output: in input, fixed parameters (e.g. indices); in output, delta and theta
 */

void PerturbationsModule::perturb_rsa_idr_delta_and_theta(
    double k, const double* y, double a_prime_over_a, double* pvecthermo, perturb_workspace* ppw) {
  /* - define local variables */

  double k2;

  k2 = k * k;

  // formulas below TBC for curvaturema

  /* newtonian gauge */
  if (ppt->gauge == possible_gauges::newtonian) {
    if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on)) {
      ppw->rsa_delta_idr = -4. * y[ppw->pv->index_pt_phi];
      ppw->rsa_theta_idr = 6. * ppw->pvecmetric[ppw->index_mt_phi_prime];
    }
  }

  if (ppt->gauge == possible_gauges::synchronous) {
    if (ppw->approx[ppw->index_ap_rsa_idr] == static_cast<int>(rsa_idr_on)) {
      ppw->rsa_delta_idr = 4. / k2 *
                           (a_prime_over_a * ppw->pvecmetric[ppw->index_mt_h_prime] -
                            k2 * y[ppw->pv->index_pt_eta]);
      ppw->rsa_theta_idr = -0.5 * ppw->pvecmetric[ppw->index_mt_h_prime];
    }
  }
}
