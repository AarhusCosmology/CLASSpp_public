/** @file spectra_module.cpp
 * Combines transfer functions and primordial spectra into harmonic and matter
 * power spectra for the lifetime of a SpectraModule instance.
 */

#include "spectra_module.h"

#include <algorithm>
#include <ranges>

#include "errors.h"
#include "nonlinear_module.h"
#include "perturbations_module.h"
#include "primordial_module.h"
#include "thermodynamics_module.h"
#include "thread_pool.h"
#include "transfer_module.h"

SpectraModule::SpectraModule(InputModulePtr input_module,
                             PerturbationsModulePtr perturbations_module,
                             PrimordialModulePtr primordial_module,
                             NonlinearModulePtr nonlinear_module,
                             TransferModulePtr transfer_module)
    : BaseModule(std::move(input_module)), perturbations_module_(std::move(perturbations_module)),
      primordial_module_(std::move(primordial_module)),
      nonlinear_module_(std::move(nonlinear_module)), transfer_module_(std::move(transfer_module)) {
  spectra_init();
}

SpectraModule::~SpectraModule() = default;

std::map<std::string, int> SpectraModule::cl_output_index_map() const {
  std::map<std::string, int> index_map;
  for (const auto& [name, index_ct] : {std::pair{"tt", index_ct_tt_},
                                       std::pair{"ee", index_ct_ee_},
                                       std::pair{"te", index_ct_te_},
                                       std::pair{"bb", index_ct_bb_},
                                       std::pair{"pp", index_ct_pp_},
                                       std::pair{"tp", index_ct_tp_},
                                       std::pair{"ep", index_ct_ep_},
                                       std::pair{"tmu", index_ct_tmu_},
                                       std::pair{"ty", index_ct_ty_},
                                       std::pair{"emu", index_ct_emu_},
                                       std::pair{"ey", index_ct_ey_},
                                       std::pair{"mumu", index_ct_mumu_},
                                       std::pair{"muy", index_ct_muy_},
                                       std::pair{"yy", index_ct_yy_}}) {
    if (index_ct >= 0) { /* an absent type has index -1 */
      index_map[name] = index_ct;
    }
  }

  int index = static_cast<int>(index_map.size());
  for (const std::string& name : binned_cl_names()) {
    index_map[name] = index++;
  }
  return index_map;
}

std::vector<std::string> SpectraModule::binned_cl_names() const {
  auto dens = [](int index_d) { return "dens[" + std::to_string(index_d + 1) + "]"; };
  auto lens = [](int index_d) { return "lens[" + std::to_string(index_d + 1) + "]"; };

  std::vector<std::string> names;
  if (has_dd_) {
    for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
      for (int index_d2 = index_d1; index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
           index_d2++) {
        names.push_back(dens(index_d1) + "-" + dens(index_d2));
      }
    }
  }
  if (has_pd_) {
    for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
      names.push_back("phi-" + dens(index_d1));
    }
  }
  if (has_ll_) {
    for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
      for (int index_d2 = index_d1; index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
           index_d2++) {
        names.push_back(lens(index_d1) + "-" + lens(index_d2));
      }
    }
  }
  if (has_dl_) {
    for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
      for (int index_d2 = std::max(index_d1 - psp->non_diag, 0);
           index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
           index_d2++) {
        names.push_back(dens(index_d1) + "-" + lens(index_d2));
      }
    }
  }
  return names;
}

std::map<std::string, std::vector<double>> SpectraModule::cl_output(int lmax, int index_md) const {
  // Refused before anything is allocated.
  class_test_severe(!ppt->has_cls, "Error: Cls have not been computed! lmax = %d\n", lmax);
  class_test_severe(index_md >= md_size_,
                    "Error: mode index %d, but %d modes\n",
                    index_md,
                    md_size_);
  class_test_severe((lmax > l_max_tot_) || (lmax < 0),
                    "Error: lmax = %d is outside the allowed range [0, %d]\n",
                    lmax,
                    l_max_tot_);

  // One vector per C_l type, zero at l = 0 and 1.
  std::vector<std::vector<double>> cl(ct_size_, std::vector<double>(lmax + 1, 0.0));
  ClAtL cl_at_l;
  for (int l = 2; l <= lmax; l++) {
    spectra_cl_at_l(l, cl_at_l);
    const std::vector<double>& cl_l = (index_md < 0) ? cl_at_l.total : cl_at_l.by_mode[index_md];
    for (int index_ct = 0; index_ct < ct_size_; ++index_ct) {
      cl[index_ct][l] = cl_l[index_ct];
    }
  }

  std::map<std::string, std::vector<double>> output;
  for (const auto& [name, index_ct] : cl_output_index_map()) {
    output[name] = std::move(cl[index_ct]);
  }
  return output;
}

/**
 * Anisotropy power spectra \f$ C_l\f$'s for all types, modes and initial conditions.
 *
 * This routine evaluates all the \f$C_l\f$'s at a given value of l by
 * interpolating in the pre-computed table. When relevant, it also
 * sums over all initial conditions for each mode, and over all modes.
 *
 * This function can be called from whatever module at whatever time,
 * valid for the lifetime of the module instance.
 *
 * @param l   Input: multipole number
 * @param cl  Output: \f$C_l\f$'s for all types (TT, TE, EE, etc..), sized here
 */

void SpectraModule::spectra_cl_at_l(double l, ClAtL& cl) const {
  const int l_int = static_cast<int>(l);

  cl.total.assign(ct_size_, 0.);
  cl.by_mode.resize(md_size_);
  cl.by_ic.resize(md_size_);

  for (int index_md = 0; index_md < md_size_; index_md++) {
    std::vector<double>& cl_mode = cl.by_mode[index_md];
    std::vector<double>& cl_ic   = cl.by_ic[index_md];
    const int row_size           = ic_ic_size_[index_md] * ct_size_;
    cl_mode.assign(ct_size_, 0.);
    cl_ic.assign(row_size, 0.);

    /** - interpolate all pairs of initial conditions and types at l; zero beyond the table */
    if (l_int <= l_[l_size_[index_md] - 1]) {
      int last_index;
      array_interpolate_spline(l_.data(),
                               l_size_[index_md],
                               cl_[index_md].data(),
                               ddcl_[index_md].data(),
                               row_size,
                               l,
                               &last_index,
                               cl_ic.data(),
                               row_size);
      spectra_acoustic_at_l(index_md, l, cl_ic.data());
    }

    for (int index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
      for (int index_ic2 = index_ic1; index_ic2 < ic_size_[index_md]; index_ic2++) {
        const int index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);
        const double weight     = (index_ic1 == index_ic2) ? 1. : 2.;
        for (int index_ct = 0; index_ct < ct_size_; index_ct++) {
          double& cl_pair = cl_ic[index_ic1_ic2 * ct_size_ + index_ct];
          /** - set to zero the types not computed up to l, and the uncorrelated pairs */
          if ((l_int > l_max_ct_[index_md][index_ct]) || !is_non_zero_[index_md][index_ic1_ic2]) {
            cl_pair = 0.;
          }
          /** - sum over the pairs of initial conditions */
          cl_mode[index_ct] += weight * cl_pair;
        }
      }
    }

    /** - sum over the modes */
    for (int index_ct = 0; index_ct < ct_size_; index_ct++) {
      cl.total[index_ct] += cl_mode[index_ct];
    }
  }
}

/**
 * This routine initializes the spectra structure (in particular,
 * computes table of anisotropy and Fourier spectra \f$ C_l^{X}, P(k), ... \f$)
 */

void SpectraModule::spectra_init() {
  /** Summary: */

  /** - check that we really want to compute at least one spectrum */

  if (!ppt->has_cls) {
    md_size_ = 0;
    if (psp->spectra_verbose > 0) {
      printf("No spectra requested. Spectra module skipped.\n");
    }
    return;
  }
  if (psp->spectra_verbose > 0) {
    printf("Computing unlensed harmonic spectra\n");
  }

  /** - initialize indices and allocate some of the arrays in the
      spectra structure */

  spectra_indices();

  spectra_cls();
}

/**
 * This routine defines indices and allocates tables in the spectra structure
 */

void SpectraModule::spectra_indices() {
  md_size_     = perturbations_module_->md_size_;
  ic_size_     = primordial_module_->ic_size_;
  ic_ic_size_  = primordial_module_->ic_ic_size_;
  is_non_zero_ = primordial_module_->is_non_zero_;

  const bool temperature      = ppt->has_cl_cmb_temperature;
  const bool polarization     = ppt->has_cl_cmb_polarization;
  const bool scalar_lcmb      = ppt->has_scalars && ppt->has_cl_cmb_lensing_potential;
  const bool scalar_density   = ppt->has_scalars && ppt->has_cl_number_count;
  const bool scalar_potential = ppt->has_scalars && ppt->has_cl_lensing_potential;

  if (scalar_density || scalar_potential) {
    d_size_ = ppt->selection_num;
  }
  /* pairs of bins at most non_diag apart: unordered (dd, ll) and ordered (dl) */
  const int num_far_pairs     = (d_size_ - psp->non_diag) * (d_size_ - 1 - psp->non_diag);
  const int num_pairs         = (d_size_ * (d_size_ + 1) - num_far_pairs) / 2;
  const int num_ordered_pairs = d_size_ * d_size_ - num_far_pairs;

  int index_ct = 0;

  /* types of C_l's relevant for scalars, vectors and tensors */
  has_tt_ = temperature;
  class_define_index(index_ct_tt_, has_tt_, index_ct, 1);
  has_ee_ = polarization;
  class_define_index(index_ct_ee_, has_ee_, index_ct, 1);
  has_te_ = temperature && polarization;
  class_define_index(index_ct_te_, has_te_, index_ct, 1);
  has_bb_ = polarization;
  class_define_index(index_ct_bb_, has_bb_, index_ct, 1);

  /* types of C_l's relevant only for scalars. There is no C_l^Td and no C_l^Tl (temperature with
     density or galaxy lensing): they would need a very good sampling of the transfer functions
     over a wide range of k. */
  has_pp_ = scalar_lcmb;
  class_define_index(index_ct_pp_, has_pp_, index_ct, 1);
  has_tp_ = temperature && scalar_lcmb;
  class_define_index(index_ct_tp_, has_tp_, index_ct, 1);
  has_ep_ = polarization && scalar_lcmb;
  class_define_index(index_ct_ep_, has_ep_, index_ct, 1);
  has_sd_ = perturbations_module_->has_source_sd_;
  class_define_index(index_ct_tmu_, has_sd_, index_ct, 1);
  class_define_index(index_ct_ty_, has_sd_, index_ct, 1);
  class_define_index(index_ct_emu_, has_sd_ && polarization, index_ct, 1);
  class_define_index(index_ct_ey_, has_sd_ && polarization, index_ct, 1);
  class_define_index(index_ct_mumu_, has_sd_, index_ct, 1);
  class_define_index(index_ct_muy_, has_sd_, index_ct, 1);
  class_define_index(index_ct_yy_, has_sd_, index_ct, 1);
  has_dd_ = scalar_density;
  class_define_index(index_ct_dd_, has_dd_, index_ct, num_pairs);
  has_pd_ = scalar_lcmb && scalar_density;
  class_define_index(index_ct_pd_, has_pd_, index_ct, d_size_);
  has_ll_ = scalar_potential;
  class_define_index(index_ct_ll_, has_ll_, index_ct, num_pairs);
  has_dl_ = scalar_density && scalar_potential;
  class_define_index(index_ct_dl_, has_dl_, index_ct, num_ordered_pairs);

  ct_size_ = index_ct;
  class_test(ct_size_ == 0,
             "you asked for C_l's, but none of them exists for the modes you asked for: number "
             "count and galaxy lensing C_l's need scalar modes");

  /* infer from input quantities the l_max for each mode and type,
     l_max_ct[index_md][index_type].  Maximize it over index_ct, and
     then over index_md. */

  l_max_.resize(md_size_);
  l_max_ct_.resize(md_size_);
  for (int index_md = 0; index_md < md_size_; index_md++) {
    l_max_ct_[index_md].assign(ct_size_, 0);
  }

  /* `number` types from index_ct on; an absent type has index -1 */
  auto set_l_max = [this](int index_md, int index_ct, int number, int l_max) {
    if (index_ct >= 0) {
      std::ranges::fill_n(l_max_ct_[index_md].begin() + index_ct, number, l_max);
    }
  };
  if (ppt->has_scalars) {
    const int index_md = perturbations_module_->index_md_scalars_;
    for (const int index_cmb : {index_ct_tt_,
                                index_ct_ee_,
                                index_ct_te_,
                                index_ct_pp_,
                                index_ct_tp_,
                                index_ct_ep_,
                                index_ct_tmu_,
                                index_ct_ty_,
                                index_ct_emu_,
                                index_ct_ey_,
                                index_ct_mumu_,
                                index_ct_muy_,
                                index_ct_yy_}) {
      set_l_max(index_md, index_cmb, 1, ppt->l_scalar_max);
    }
    set_l_max(index_md, index_ct_dd_, num_pairs, ppt->l_lss_max);
    set_l_max(index_md, index_ct_pd_, d_size_, std::min(ppt->l_scalar_max, ppt->l_lss_max));
    set_l_max(index_md, index_ct_ll_, num_pairs, ppt->l_lss_max);
    set_l_max(index_md, index_ct_dl_, num_ordered_pairs, ppt->l_lss_max);
  }
  for (const int index_cmb : {index_ct_tt_, index_ct_ee_, index_ct_te_, index_ct_bb_}) {
    if (ppt->has_vectors) {
      set_l_max(perturbations_module_->index_md_vectors_, index_cmb, 1, ppt->l_vector_max);
    }
    if (ppt->has_tensors) {
      set_l_max(perturbations_module_->index_md_tensors_, index_cmb, 1, ppt->l_tensor_max);
    }
  }

  /* maximizations */
  for (auto [l_max, l_max_ct] : std::views::zip(l_max_, l_max_ct_)) {
    l_max = std::ranges::max(l_max_ct);
  }
  l_max_tot_ = std::ranges::max(l_max_);
}

/**
 * This routine computes a table of values for all harmonic spectra \f$ C_l \f$'s,
 * given the transfer functions and primordial spectra.
 */

void SpectraModule::spectra_cls() {
  /** Summary: */

  /** - allocate pointers to arrays where results will be stored */

  l_size_.resize(md_size_);
  cl_.resize(md_size_);
  ddcl_.resize(md_size_);
  acoustic_.resize(md_size_);
  const ThermodynamicsModulePtr& thermodynamics = perturbations_module_->GetThermodynamicsModule();
  acoustic_omega_ = 2. * thermodynamics->rs_rec_ / thermodynamics->ra_rec_;

  l_size_max_ = transfer_module_->l_size_max_;

  /** - store values of l */
  l_.assign(transfer_module_->l_.begin(), transfer_module_->l_.end());

  Tools::TaskSystem task_system(pba->number_of_threads);
  std::vector<std::future<void>> future_output;

  /** - loop over modes (scalar, tensors, etc). For each mode: */

  for (int index_md = 0; index_md < md_size_; index_md++) {
    /** - --> (a) store number of l values for this mode */

    l_size_[index_md] = transfer_module_->l_size_[index_md];

    /** - --> (b) allocate arrays where results will be stored, zero for uncorrelated pairs of
        initial conditions */

    cl_[index_md].resize(l_size_[index_md] * ct_size_ * ic_ic_size_[index_md]);
    ddcl_[index_md].resize(l_size_[index_md] * ct_size_ * ic_ic_size_[index_md]);

    /* The spline integral over k is linear in the integrand, with weights that depend on the k
       grid only: built once here, each C_l is a dot product. In the closed case, the integral
       stays trapezoidal below the flat approximation, where the steps in k jump: the discrete
       values of nu make a spline less accurate there than the trapezoidal rule. */
    std::vector<double> integration_weights(transfer_module_->q_size_);
    array_spline_integration_weights(transfer_module_->k_[index_md].data(),
                                     transfer_module_->q_size_,
                                     (pba->sgnK == 1)
                                         ? std::min(transfer_module_->index_q_flat_approximation_,
                                                    transfer_module_->q_size_ - 1)
                                         : 0,
                                     _SPLINE_EST_DERIV_,
                                     integration_weights.data());
    std::vector<double> limber_integration_weights;
    if (transfer_module_->do_lcmb_full_limber_ && _scalarsEXT_ && has_pp_) {
      limber_integration_weights.resize(transfer_module_->q_size_limber_);
      array_spline_integration_weights(transfer_module_->k_limber_[index_md].data(),
                                       transfer_module_->q_size_limber_,
                                       0,
                                       _SPLINE_EST_DERIV_,
                                       limber_integration_weights.data());
    }

    /* Precompute primordial spectrum for all q and store it in a cached buffer */
    std::vector<double> primordial_pk_cached(transfer_module_->q_size_ * ic_ic_size_[index_md]);
    for (int index_q = 0; index_q < transfer_module_->q_size_; index_q++) {
      primordial_module_
          ->primordial_spectrum_at_k(index_md,
                                     linear,
                                     transfer_module_->k_[index_md][index_q],
                                     &primordial_pk_cached[index_q * ic_ic_size_[index_md]]);
    }

    /** - --> (c) loop over initial conditions */

    for (int index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
      for (int index_ic2 = index_ic1; index_ic2 < ic_size_[index_md]; index_ic2++) {
        /* non-diagonal coefficients should be computed only if non-zero correlation */
        if (!is_non_zero_[index_md]
                         [index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md])]) {
          continue;
        }

        for (int index_l = 0; index_l < l_size_[index_md]; index_l++) {
          future_output.push_back(task_system.AsyncTask([this,
                                                         index_md,
                                                         index_ic1,
                                                         index_ic2,
                                                         index_l,
                                                         &primordial_pk_cached,
                                                         &integration_weights,
                                                         &limber_integration_weights]() {
            spectra_compute_cl(index_md,
                               index_ic1,
                               index_ic2,
                               index_l,
                               primordial_pk_cached,
                               integration_weights,
                               limber_integration_weights);
          }));
        }
      }
    }

    for (std::future<void>& future : future_output) {
      future.get();
    }
    future_output.clear();

    /** - --> (d) now that for a given mode, all possible \f$ C_l\f$'s have been computed,
        compute second derivative of the array in which they are stored,
        in view of spline interpolation. */

    array_spline_table_lines(l_.data(),
                             l_size_[index_md],
                             cl_[index_md].data(),
                             ic_ic_size_[index_md] * ct_size_,
                             ddcl_[index_md].data(),
                             _SPLINE_EST_DERIV_);

    /** - --> (e) the scalar CMB spectra oscillate with the acoustic peaks: interpolate them with
        an AcousticSpline, exact for a sinusoid of the peaks' frequency, where it applies
        (docs/superpowers/specs/2026-10-27-acoustic-l-interpolation-design.md). The vector
        spectra too, BB included: against l_linstep = 2 it takes the 'oct' troughs at l ~ 400-500
        from 13% to 7% (BB) and 4.7% to 1.3% (TT) at the default step, and keeps 'iso' within
        2e-4 (2026-11-27). l_linstep = 10 takes 'oct' to 4e-4. */
    const bool scalars = ppt->has_scalars && (index_md == perturbations_module_->index_md_scalars_);
    const bool vectors = ppt->has_vectors && (index_md == perturbations_module_->index_md_vectors_);
    if (scalars || vectors) {
      const std::vector<int> types =
          vectors ? std::vector<int>{index_ct_tt_, index_ct_ee_, index_ct_te_, index_ct_bb_}
                  : std::vector<int>{index_ct_tt_,
                                     index_ct_ee_,
                                     index_ct_te_,
                                     index_ct_tmu_,
                                     index_ct_ty_,
                                     index_ct_emu_,
                                     index_ct_ey_,
                                     index_ct_mumu_,
                                     index_ct_muy_,
                                     index_ct_yy_};
      for (int index_ic1_ic2 = 0; index_ic1_ic2 < ic_ic_size_[index_md]; index_ic1_ic2++) {
        for (const int index_ct : types) {
          if ((index_ct < 0) || !is_non_zero_[index_md][index_ic1_ic2]) {
            continue;
          }
          const int column     = index_ic1_ic2 * ct_size_ + index_ct;
          const int stride     = ic_ic_size_[index_md] * ct_size_;
          const double* values = cl_[index_md].data() + column;
          if (AcousticSpline::Applies(l_.data(),
                                      l_size_[index_md],
                                      values,
                                      stride,
                                      acoustic_omega_)) {
            acoustic_[index_md].emplace_back(column,
                                             AcousticSpline(l_.data(),
                                                            l_size_[index_md],
                                                            values,
                                                            stride,
                                                            acoustic_omega_));
          }
        }
      }
    }
  }
}

void SpectraModule::spectra_acoustic_at_l(int index_md, double l, double* row) const {
  for (const auto& [column, spline] : acoustic_[index_md]) {
    row[column] = spline(l);
  }
}

/**
 * This routine computes the \f$ C_l\f$'s for a given mode, pair of initial conditions
 * and multipole, but for all types (TT, TE...), by convolving the
 * transfer functions with the primordial spectra.
 *
 * @param index_md      Input: index of mode under consideration
 * @param index_ic1     Input: index of first initial condition in the correlator
 * @param index_ic2     Input: index of second initial condition in the correlator
 * @param index_l       Input: index of multipole under consideration
 * @param primordial_pk_cached Input: table of primordial spectrum values
 * @param integration_weights  Input: weights of the integral over k
 * @param limber_integration_weights Input: the same on the grid of the full Limber scheme
 */

void SpectraModule::spectra_compute_cl(int index_md,
                                       int index_ic1,
                                       int index_ic2,
                                       int index_l,
                                       const std::vector<double>& primordial_pk_cached,
                                       const std::vector<double>& integration_weights,
                                       const std::vector<double>& limber_integration_weights) {
  const TransferModule& ptra = *transfer_module_;
  const int tt_size          = ptra.tt_size_[index_md];
  const int l_size           = ptra.l_size_[index_md];
  const int q_size           = ptra.q_size_;
  const double l             = l_[index_l];
  const int index_ic1_ic2    = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);

  /* the integrand of each type, zero for null spectra (C_l^BB of scalars, C_l^pp of tensors, etc.:
     vector and tensor modes contribute nothing to lensing or number counts here) */
  std::vector<double> cl_integrand(q_size * ct_size_);
  std::vector<double> transfer_ic1(tt_size);
  std::vector<double> transfer_ic2(tt_size);
  std::vector<double> transfer_ic1_nc(d_size_);
  std::vector<double> transfer_ic2_nc(d_size_);

  /* the transfer function of the number count in a bin */
  auto number_count = [&](const std::vector<double>& transfer, int index_d) {
    double nc = 0.;
    if (ppt->has_nc_density) {
      nc += transfer[ptra.index_tt_density_ + index_d];
    }
    if (ppt->has_nc_rsd) {
      nc += transfer[ptra.index_tt_rsd_ + index_d] + transfer[ptra.index_tt_d0_ + index_d] +
            transfer[ptra.index_tt_d1_ + index_d];
    }
    if (ppt->has_nc_lens) {
      nc += l * (l + 1.) * transfer[ptra.index_tt_nc_lens_ + index_d];
    }
    if (ppt->has_nc_gr) {
      nc += transfer[ptra.index_tt_nc_g1_ + index_d] + transfer[ptra.index_tt_nc_g2_ + index_d] +
            transfer[ptra.index_tt_nc_g3_ + index_d] + transfer[ptra.index_tt_nc_g4_ + index_d] +
            transfer[ptra.index_tt_nc_g5_ + index_d];
    }
    return nc;
  };

  for (int index_q = 0; index_q < q_size; index_q++) {
    for (int index_tt = 0; index_tt < tt_size; index_tt++) {
      transfer_ic1[index_tt] =
          ptra.transfer_[index_md]
                        [((index_ic1 * tt_size + index_tt) * l_size + index_l) * q_size + index_q];
      transfer_ic2[index_tt] =
          ptra.transfer_[index_md]
                        [((index_ic2 * tt_size + index_tt) * l_size + index_l) * q_size + index_q];
    }

    if ((_scalarsEXT_) && (ppt->has_cl_number_count)) {
      for (int index_d = 0; index_d < d_size_; index_d++) {
        transfer_ic1_nc[index_d] = number_count(transfer_ic1, index_d);
        transfer_ic2_nc[index_d] = number_count(transfer_ic2, index_d);
      }
    }

    /* integrand of Cl's */

    /* note: we must integrate

       C_l = int [4 pi dk/k calP(k) Delta1_l(q) Delta2_l(q)]

       where calP(k) is the dimensionless
       power spectrum equal to a constant in the scale-invariant case,
       and to P(k) = A_s k^(ns-1) otherwise and q=sqrt(k2+K) (scalars)
       or sqrt(k2+2K) (vectors) or sqrt(k2+3K) (tensors)

       In the literature, people often rewrite the integral in terms
       of q and absorb the Jacobian of the change of variables in a redefinition of the primodial
       spectrum. Let us illustrate this for scalars:

       dk/k = kdk/k2 = qdq/k2 = dq/q * (q/k)^2 = dq/q * [q2/(q2-K)] = q2dq * 1/[q(q2-K)]

       This factor 1/[q(q2-K)] is commonly absorbed in the definition of calP. Then one would have

       C_l = int [4 pi q2 dq {A_s k^(ns-1)/[q(q2-K)]} Delta1_l(q) Delta2_l(q)]

       Sometimes in the literature, the factor (k2-3K)=(q2-4K) present
       in the initial conditions of scalar transfer functions (if
       normalized to curvature R=1) is also absorbed in the definition
       of the power spectrum. Then the curvature power spectrum reads

       calP = (q2-4K)/[q(q2-K)] * (k/k)^ns

       In CLASS we prefer to define calP = (k/k)^ns like in the flat
       case, to have the factor (q2-4K) in the initialk conditions,
       and the factor 1/[q(q2-K)] doesn't need to be there since we
       integrate over dk/k.

       For tensors, the change of variable described above gives a slightly different result:

       dk/k = kdk/k2 = qdq/k2 = dq/q * (q/k)^2 = dq/q * [q2/(q2-3K)] = q2dq * 1/[q(q2-3K)]

       But for tensors there are extra curvature-related correction factors to
       take into account. See the comments in the perturbation module,
       related to initial conditions for tensors.

    */

    /* the primordial module checks that k>0: no possible division by zero */
    const double factor = 4. * _PI_ / ptra.k_[index_md][index_q];
    const double primordial_pk =
        primordial_pk_cached[index_q * ic_ic_size_[index_md] + index_ic1_ic2];

    /* integrand of the correlation of a quantity a of the first initial condition and a quantity
       b of the second one, and the same symmetrized in the initial conditions */
    auto correlation = [&](double a_ic1, double b_ic2) {
      return primordial_pk * a_ic1 * b_ic2 * factor;
    };
    auto symmetrized = [&](double a_ic1, double a_ic2, double b_ic1, double b_ic2) {
      return primordial_pk * 0.5 * (a_ic1 * b_ic2 + b_ic1 * a_ic2) * factor;
    };

    double* integrand = &cl_integrand[index_q * ct_size_];
    const int t       = ptra.index_tt_t_;
    const int e       = ptra.index_tt_e_;

    if (has_tt_) {
      integrand[index_ct_tt_] = correlation(transfer_ic1[t], transfer_ic2[t]);
    }

    if (has_ee_) {
      integrand[index_ct_ee_] = correlation(transfer_ic1[e], transfer_ic2[e]);
    }

    if (has_te_) {
      integrand[index_ct_te_] =
          symmetrized(transfer_ic1[t], transfer_ic2[t], transfer_ic1[e], transfer_ic2[e]);
    }

    if (!_scalarsEXT_) {
      if (has_bb_) {
        const int b             = _vectorsEXT_ ? ptra.index_tt_vector_b_ : ptra.index_tt_b_;
        integrand[index_ct_bb_] = correlation(transfer_ic1[b], transfer_ic2[b]);
      }
      continue;
    }

    /* types that only scalars have */
    const int p    = ptra.index_tt_lcmb_;
    const int lens = ptra.index_tt_lensing_;

    if (has_sd_) {
      auto cross = [&](int a, int b) {
        return symmetrized(transfer_ic1[a], transfer_ic2[a], transfer_ic1[b], transfer_ic2[b]);
      };
      const int mu              = ptra.index_tt_sd_mu_;
      const int y               = ptra.index_tt_sd_y_;
      integrand[index_ct_tmu_]  = cross(t, mu);
      integrand[index_ct_ty_]   = cross(t, y);
      integrand[index_ct_mumu_] = cross(mu, mu);
      integrand[index_ct_muy_]  = cross(mu, y);
      integrand[index_ct_yy_]   = cross(y, y);
      if (has_ee_) {
        integrand[index_ct_emu_] = cross(e, mu);
        integrand[index_ct_ey_]  = cross(e, y);
      }
    }

    if (has_pp_) {
      integrand[index_ct_pp_] = correlation(transfer_ic1[p], transfer_ic2[p]);
    }

    if (has_tp_) {
      integrand[index_ct_tp_] =
          symmetrized(transfer_ic1[t], transfer_ic2[t], transfer_ic1[p], transfer_ic2[p]);
    }

    if (has_ep_) {
      integrand[index_ct_ep_] =
          symmetrized(transfer_ic1[e], transfer_ic2[e], transfer_ic1[p], transfer_ic2[p]);
    }

    if (has_dd_) {
      int index_ct = index_ct_dd_;
      for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
        for (int index_d2 = index_d1; index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
             index_d2++) {
          integrand[index_ct++] = correlation(transfer_ic1_nc[index_d1], transfer_ic2_nc[index_d2]);
        }
      }
    }

    if (has_pd_) {
      for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
        integrand[index_ct_pd_ + index_d1] = symmetrized(transfer_ic1[p],
                                                         transfer_ic2[p],
                                                         transfer_ic1_nc[index_d1],
                                                         transfer_ic2_nc[index_d1]);
      }
    }

    if (has_ll_) {
      int index_ct = index_ct_ll_;
      for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
        for (int index_d2 = index_d1; index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
             index_d2++) {
          integrand[index_ct++] = correlation(transfer_ic1[lens + index_d1],
                                              transfer_ic2[lens + index_d2]);
        }
      }
    }

    if (has_dl_) {
      int index_ct = index_ct_dl_;
      for (int index_d1 = 0; index_d1 < d_size_; index_d1++) {
        for (int index_d2 = std::max(index_d1 - psp->non_diag, 0);
             index_d2 <= std::min(index_d1 + psp->non_diag, d_size_ - 1);
             index_d2++) {
          integrand[index_ct++] = correlation(transfer_ic1_nc[index_d1],
                                              transfer_ic2[lens + index_d2]);
        }
      }
    }
  }

  double* cl = &cl_[index_md][(index_l * ic_ic_size_[index_md] + index_ic1_ic2) * ct_size_];

  for (int index_ct = 0; index_ct < ct_size_; index_ct++) {
    /* the spline integral over the whole range of k's (trapezoidal below the flat approximation
       in the closed case), with the weights of spectra_cls */
    double clvalue = 0.;
    for (int index_q = 0; index_q < q_size; index_q++) {
      clvalue += integration_weights[index_q] * cl_integrand[index_q * ct_size_ + index_ct];
    }

    /* in the closed case, instead of an integral, we have a
       discrete sum. In practice, this does not matter: the previous
       routine does give a correct approximation of the discrete
       sum, both in the trapezoidal and spline regions. The only
       error comes from the first point: the previous routine
       assumes a weight for the first point which is too small
       compared to what it would be in the an actual discrete
       sum. The line below correct this problem in an exact way.
    */

    if (pba->sgnK == 1) {
      clvalue += cl_integrand[index_ct] * ptra.q_[0] / ptra.k_[index_md][0] * sqrt(pba->K) / 2.;
    }

    cl[index_ct] = clvalue;
  }

  /* the lensing potential in the full Limber scheme, on its own grid */

  if (ptra.do_lcmb_full_limber_ && _scalarsEXT_ && has_pp_ && (l > ppr->l_switch_limber)) {
    const int q_size_limber = ptra.q_size_limber_;
    std::vector<double> integrand(q_size_limber);
    std::vector<double> primordial_pk(ic_ic_size_[index_md]);

    for (int index_q = 0; index_q < q_size_limber; index_q++) {
      const double k = ptra.k_limber_[index_md][index_q];
      primordial_module_->primordial_spectrum_at_k(index_md, linear, k, primordial_pk.data());

      auto transfer = [&](int index_ic) {
        return ptra
            .transfer_limber_[index_md]
                             [((index_ic * tt_size + ptra.index_tt_lcmb_) * l_size + index_l) *
                                  q_size_limber +
                              index_q];
      };
      integrand[index_q] = primordial_pk[index_ic1_ic2] * transfer(index_ic1) *
                           transfer(index_ic2) * 4. * _PI_ / k;
    }

    double clvalue = 0.;
    for (int index_q = 0; index_q < q_size_limber; index_q++) {
      clvalue += limber_integration_weights[index_q] * integrand[index_q];
    }

    if (pba->sgnK == 1) {
      clvalue += integrand[0] * ptra.q_limber_[0] / ptra.k_limber_[index_md][0] * sqrt(pba->K) / 2.;
    }

    cl[index_ct_pp_] = clvalue;
  }
}
