/** @file transfer_module.cpp
 * Computes harmonic-space transfer functions for the lifetime of a
 * TransferModule instance.
 */

#include "transfer_module.h"

#include <algorithm>
#include <atomic>
#include <functional>
#include <limits>
#include <ranges>

#include "background_module.h"
#include "bisection.h"
#include "curvature.h"
#include "nonlinear_module.h"
#include "perturbations_module.h"
#include "thermodynamics_module.h"
#include "thread_pool.h"
#include "two_column_file.h"

TransferModule::TransferModule(InputModulePtr input_module,
                               BackgroundModulePtr background_module,
                               ThermodynamicsModulePtr thermodynamics_module,
                               PerturbationsModulePtr perturbations_module,
                               NonlinearModulePtr nonlinear_module,
                               std::shared_ptr<BesselTableCache> bessel_cache)
    : BaseModule(std::move(input_module)), background_module_(std::move(background_module)),
      thermodynamics_module_(std::move(thermodynamics_module)),
      perturbations_module_(std::move(perturbations_module)),
      nonlinear_module_(std::move(nonlinear_module)), bessel_cache_(std::move(bessel_cache)) {
  transfer_init();
}

TransferModule::~TransferModule() = default;

/**
 * This routine initializes the transfers structure, (in particular,
 * computes table of transfer functions \f$ \Delta_l^{X} (q) \f$)
 *
 * Main steps:
 *
 * - initialize all indices in the transfers structure
 *   and allocate all its arrays using transfer_indices_of_transfers().
 *
 * - for each thread (in case of parallel run), initialize the fields of a memory zone called the transfer_workspace with transfer_workspace_init()
 *
 * - loop over q values. For each q, compute the Bessel functions if needed with transfer_update_HIS(), and defer the calculation of all transfer functions to transfer_compute_for_each_q()
 * - for each thread, the workspace is destroyed automatically at scope exit
 */

void TransferModule::transfer_init() {
  /** Summary: */

  /** - check whether any spectrum in harmonic space (i.e., any \f$C_l\f$'s) is actually requested */

  if (!ppt->has_cls) {
    do_lcmb_full_limber_ = false;
    if (ptr->transfer_verbose > 0) {
      printf("No harmonic space transfer functions to compute. Transfer module skipped.\n");
    }
    return;
  }

  if (ptr->transfer_verbose > 0) {
    fprintf(stdout, "Computing transfers\n");
  }

  do_lcmb_full_limber_ = ppt->has_cl_cmb_lensing_potential && ppt->want_lcmb_full_limber;

  /** - get number of modes (scalars, tensors...) */

  md_size_ = perturbations_module_->md_size_;

  /** - get conformal age / recombination time */

  const double tau0    = background_module_->conformal_age_;
  const double tau_rec = thermodynamics_module_->tau_rec_;

  /** - order of magnitude of the oscillation period of transfer functions */

  const double q_period = 2. * _PI_ / (tau0 - tau_rec) * thermodynamics_module_->angular_rescaling_;

  /** - initialize all indices in the transfers structure and
      allocate all its arrays using transfer_indices_of_transfers() */

  transfer_indices_of_transfers(q_period, pba->K, pba->sgnK);

  /** - warn if the closed-space Limber delta is incomplete: past the equator
      the far turning point at pi R - chi_L falls inside the sources and is not
      accounted for (issue #423). */

  /* The CMB lensing source is tabulated from recombination to today, so the
     largest distance it reaches is tau0 - tau_rec, not tau0. */
  if (ppt->has_cl_cmb_lensing_potential &&
      LimberSourceCrossesEquator(tau0 - tau_rec, pba->sgnK, pba->K) && ptr->transfer_verbose > 0) {
    fprintf(stdout,
            " -> [WARNING:] the CMB lensing sources reach past the equator of this closed "
            "universe (tau0-tau_rec=%.4g exceeds (pi/2)/sqrt(K)=%.4g).\n    The Limber "
            "approximation used for the CMB lensing potential above l_switch_limber=%g places "
            "its delta at the near turning point only,\n    and the second turning point at "
            "pi/sqrt(K) - chi now falls inside the sources, so C_l^phiphi is systematically "
            "incomplete there.\n    This needs |Omega_k| greater than about 0.25; reduce the "
            "curvature or raise l_switch_limber to integrate exactly instead.\n",
            tau0 - tau_rec,
            0.5 * _PI_ / sqrt(pba->K),
            ppr->l_switch_limber);
  }

  /** - copy sources to a local array sources (in fact, only the pointers are copied, not the data), and eventually apply non-linear corrections to the sources */

  std::vector<std::vector<const double*>> sources(md_size_);
  std::vector<std::vector<std::vector<double>>> owned_sources(md_size_);
  transfer_perturbation_copy_sources_and_nl_corrections(sources, owned_sources);

  /** - spline all the sources passed by the perturbation module with respect to k (in order to interpolate later at a given value of k) */

  std::vector<std::vector<std::vector<double>>> sources_spline(md_size_);
  transfer_perturbation_source_spline(sources, sources_spline);

  /** - fit the high-k form of the linear CMB lensing source at each time, to continue it past
      the last perturbation mode in the full-Limber scheme */

  transfer_lensing_source_extrapolation();

  /** - eventually read the selection and evolution functions */

  transfer_global_selection_read();

  /** - define once for all the time sampling of each type, and its
      window function W(tau) on this sampling */

  transfer_selection_times();
  transfer_time_samplings(tau_rec);
  transfer_precompute_windows(tau_rec);

  /** - compute flat spherical bessel functions */

  double xmax = q_[q_size_ - 1] * tau0;
  if (pba->sgnK == -1 && index_q_flat_approximation_ < q_size_) {
    xmax *= sqrt(pba->sgnK * pba->K) / q_[q_size_ - 1] * (l_[l_size_max_ - 1] + 1) /
            asinh((l_[l_size_max_ - 1] + 1) / q_[q_size_ - 1] * sqrt(pba->sgnK * pba->K)) * 1.01;
  }

  /* possibly a table kept from an earlier cosmology: see include/bessel_table_cache.h */
  bessel_x_max_ = xmax;
  const std::shared_ptr<const HyperInterpStruct> BIS =
      bessel_cache_->Get(std::vector<int>(l_.begin(), l_.begin() + l_size_max_),
                         ppr->hyper_x_min,
                         xmax,
                         ppr->hyper_sampling_flat,
                         l_[l_size_max_ - 1] + 1,
                         ppr->hyper_phi_min_abs,
                         static_cast<int>(pba->number_of_threads));

  /** - loop over all wavenumbers (parallelized), in the normal scheme and,
      if needed, in the full Limber scheme */

  /* one task per thread, which keeps its workspace and takes the next wavenumber when it is done
     with one: first the q_size_ of the normal scheme, then the q_size_limber_ of the other */
  const int q_size_all = q_size_ + (do_lcmb_full_limber_ ? q_size_limber_ : 0);
  std::atomic<int> next_q{0};
  auto compute_transfers = [&]() {
    struct transfer_workspace ptw = {};
    transfer_workspace_init(&ptw,
                            pba->K,
                            pba->sgnK,
                            tau0 - thermodynamics_module_->tau_cut_,
                            BIS.get());
    for (int index = next_q++; index < q_size_all; index = next_q++) {
      const bool use_full_limber = (index >= q_size_);
      const int index_q          = use_full_limber ? index - q_size_ : index;

      if (ptr->transfer_verbose > 2) {
        printf("Compute %stransfer for wavenumber [%d/%d]\n",
               use_full_limber ? "full-Limber " : "",
               index_q,
               (use_full_limber ? q_size_limber_ : q_size_) - 1);
      }

      /* Update interpolation structure (not needed in the full Limber scheme): */
      if (!use_full_limber) {
        transfer_update_HIS(&ptw, index_q, tau0);
      }

      transfer_compute_for_each_q(index_q, tau_rec, sources, sources_spline, &ptw, use_full_limber);
    }
  };

  const int num_tasks = std::max(1, std::min(static_cast<int>(pba->number_of_threads), q_size_all));
  Tools::TaskSystem task_system(num_tasks);
  std::vector<std::future<void>> future_output;
  for (int index_task = 0; index_task < num_tasks; index_task++) {
    future_output.push_back(task_system.AsyncTask(compute_transfers));
  }
  for (std::future<void>& future : future_output) {
    future.get();
  }
  /** - finally, temporary source tables are cleaned up by RAII */
}

/**
 * This routine defines all indices and allocates all tables
 * in the transfers structure
 *
 * Compute list of (k, l) values, allocate and fill corresponding
 * arrays in the transfers structure. Allocate the array of transfer
 * function tables.
 *
 * @param q_period Input: order of magnitude of the oscillation period of transfer functions
 * @param K        Input: spatial curvature (in absolute value)
 * @param sgnK     Input: spatial curvature sign (open/closed/flat)
 */

void TransferModule::transfer_indices_of_transfers(double q_period, double K, int sgnK) {
  /** Summary: */

  /** - define indices for transfer types */

  tt_size_.resize(md_size_);

  /** - type indices common to scalars and tensors */

  int index_tt_common = 0;

  class_define_index(index_tt_t_, ppt->has_cl_cmb_temperature, index_tt_common, 1);
  class_define_index(index_tt_e_, ppt->has_cl_cmb_polarization, index_tt_common, 1);

  /** - type indices for scalars */

  if (ppt->has_scalars) {
    int index_tt = index_tt_common;

    class_define_index(index_tt_sd_mu_, perturbations_module_->has_source_sd_, index_tt, 1);
    class_define_index(index_tt_sd_y_, perturbations_module_->has_source_sd_, index_tt, 1);
    class_define_index(index_tt_lcmb_, ppt->has_cl_cmb_lensing_potential, index_tt, 1);
    class_define_index(index_tt_density_, ppt->has_nc_density, index_tt, ppt->selection_num);
    class_define_index(index_tt_rsd_, ppt->has_nc_rsd, index_tt, ppt->selection_num);
    class_define_index(index_tt_d0_, ppt->has_nc_rsd, index_tt, ppt->selection_num);
    class_define_index(index_tt_d1_, ppt->has_nc_rsd, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_lens_, ppt->has_nc_lens, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_g1_, ppt->has_nc_gr, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_g2_, ppt->has_nc_gr, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_g3_, ppt->has_nc_gr, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_g4_, ppt->has_nc_gr, index_tt, ppt->selection_num);
    class_define_index(index_tt_nc_g5_, ppt->has_nc_gr, index_tt, ppt->selection_num);
    class_define_index(index_tt_lensing_,
                       ppt->has_cl_lensing_potential,
                       index_tt,
                       ppt->selection_num);

    tt_size_[perturbations_module_->index_md_scalars_] = index_tt;
  }

  /** - type indices for vectors */

  if (ppt->has_vectors) {
    int index_tt = index_tt_common;

    class_define_index(index_tt_vector_b_, ppt->has_cl_cmb_polarization, index_tt, 1);

    tt_size_[perturbations_module_->index_md_vectors_] = index_tt;
  }

  /** - type indices for tensors */

  if (ppt->has_tensors) {
    int index_tt = index_tt_common;

    class_define_index(index_tt_b_, ppt->has_cl_cmb_polarization, index_tt, 1);

    tt_size_[perturbations_module_->index_md_tensors_] = index_tt;
  }

  /** - allocate arrays of (k, l) values and transfer functions */

  /* number of l values for each mode and type,
     l_size_tt[index_md][index_tt], and maximized for each mode,
     l_size[index_md] */

  l_size_.resize(md_size_);

  l_size_tt_.resize(md_size_);

  for (int index_md = 0; index_md < md_size_; index_md++) {
    l_size_tt_[index_md].resize(tt_size_[index_md]);
  }

  /* array (of array) of transfer functions for each mode, transfer[index_md] */

  transfer_.resize(md_size_);

  /** - get q values using transfer_get_q_list() */

  transfer_get_q_list(q_period, K, sgnK);

  if (do_lcmb_full_limber_) {
    transfer_get_q_limber_list(K, sgnK);
  }

  /** - get k values using transfer_get_k_list() */
  transfer_get_k_list(K);

  /** - define once for all the properties of each transfer type */
  transfer_type_properties();

  /** - get l values using transfer_get_l_list() */
  transfer_get_l_list();

  /** - loop over modes (scalar, etc). For each mode: */

  for (int index_md = 0; index_md < md_size_; index_md++) {
    /** - allocate arrays of transfer functions, (transfer_[index_md])[index_ic][index_tt][index_l][index_k] */
    transfer_[index_md].resize(perturbations_module_->ic_size_[index_md] * tt_size_[index_md] *
                               l_size_[index_md] * q_size_);
  }

  if (do_lcmb_full_limber_) {
    transfer_limber_.resize(md_size_);
    const int index_md = perturbations_module_->index_md_scalars_;
    transfer_limber_[index_md].resize(perturbations_module_->ic_size_[index_md] *
                                      tt_size_[index_md] * l_size_[index_md] * q_size_limber_);
  }
}

void TransferModule::transfer_perturbation_copy_sources_and_nl_corrections(
    std::vector<std::vector<const double*>>& sources,
    std::vector<std::vector<std::vector<double>>>& owned_sources) {
  const PerturbationsModule& perturbations = *perturbations_module_;

  for (int index_md = 0; index_md < md_size_; index_md++) {
    sources[index_md].resize(perturbations.ic_size_[index_md] * perturbations.tp_size_[index_md]);
    owned_sources[index_md].resize(perturbations.ic_size_[index_md] *
                                   perturbations.tp_size_[index_md]);

    for (int index_ic = 0; index_ic < perturbations.ic_size_[index_md]; index_ic++) {
      for (int index_tp = 0; index_tp < perturbations.tp_size_[index_md]; index_tp++) {
        const int index = index_ic * perturbations.tp_size_[index_md] + index_tp;
        const std::vector<double>& linear_sources = perturbations.sources_[index_md][index];

        /* the sources with non-linear corrections (the index of an absent one is -1) */
        const bool corrected_as_cb = (index_tp == perturbations.index_tp_delta_cb_) ||
                                     (index_tp == perturbations.index_tp_theta_cb_);
        const bool corrected_as_m  = (index_tp == perturbations.index_tp_delta_m_) ||
                                     (index_tp == perturbations.index_tp_theta_m_) ||
                                     (index_tp == perturbations.index_tp_phi_) ||
                                     (index_tp == perturbations.index_tp_phi_prime_) ||
                                     (index_tp == perturbations.index_tp_phi_plus_psi_) ||
                                     (index_tp == perturbations.index_tp_psi_);

        if ((pnl->method != nl_none) && (_scalarsEXT_) && (corrected_as_cb || corrected_as_m)) {
          const std::vector<double>& correction =
              nonlinear_module_->nl_corr_density_[corrected_as_cb ? nonlinear_module_->index_pk_cb_
                                                                  : nonlinear_module_->index_pk_m_];
          std::vector<double>& corrected = owned_sources[index_md][index];
          corrected.resize(linear_sources.size());
          for (size_t i = 0; i < corrected.size(); i++) {
            corrected[i] = linear_sources[i] * correction[i];
          }
          sources[index_md][index] = corrected.data();
        }
        else {
          sources[index_md][index] = linear_sources.data();
        }
      }
    }
  }
}

void TransferModule::transfer_perturbation_source_spline(
    const std::vector<std::vector<const double*>>& sources,
    std::vector<std::vector<std::vector<double>>>& sources_spline) {
  const PerturbationsModule& perturbations = *perturbations_module_;

  for (int index_md = 0; index_md < md_size_; index_md++) {
    for (const double* source : sources[index_md]) {
      std::vector<double>& spline = sources_spline[index_md].emplace_back(
          perturbations.k_size_[index_md] * perturbations.tau_size_);
      array_spline_table_columns(perturbations.k_[index_md].data(),
                                 perturbations.k_size_[index_md],
                                 source,
                                 perturbations.tau_size_,
                                 spline.data(),
                                 _SPLINE_EST_DERIV_);
    }
  }
}

/**
 * This routine defines the number and values of multipoles l for all modes.
 */

void TransferModule::transfer_get_l_list() {
  /** Summary: */

  int l_max = 0;

  /* check that largests need value of l_max */

  if (ppt->has_cls) {
    if (ppt->has_scalars) {
      if ((ppt->has_cl_cmb_temperature) || (ppt->has_cl_cmb_polarization) ||
          (ppt->has_cl_cmb_lensing_potential)) {
        l_max = std::max(ppt->l_scalar_max, l_max);
      }

      if ((ppt->has_cl_lensing_potential) || (ppt->has_cl_number_count)) {
        l_max = std::max(ppt->l_lss_max, l_max);
      }
    }

    if (ppt->has_vectors) {
      l_max = std::max(ppt->l_vector_max, l_max);
    }

    if (ppt->has_tensors) {
      l_max = std::max(ppt->l_tensor_max, l_max);
    }
  }

  /** - allocate and fill l array */

  /** - start from l = 2 and increase with logarithmic step */

  l_.clear();
  l_.push_back(2);
  auto logarithmic_step = [&]() {
    return std::max(static_cast<int>(
                        l_.back() *
                        (pow(ppr->l_logstep, thermodynamics_module_->angular_rescaling_) - 1.)),
                    1);
  };
  int increment = logarithmic_step();

  while (((l_.back() + increment) < l_max) &&
         (increment < ppr->l_linstep * thermodynamics_module_->angular_rescaling_)) {
    l_.push_back(l_.back() + increment);
    increment = logarithmic_step();
  }

  /** - when the logarithmic step becomes larger than some linear step,
      stick to this linear step till l_max */

  /* angular_rescaling_ < 1 in a closed universe: the product may truncate to 0 */
  increment =
      std::max(static_cast<int>(ppr->l_linstep * thermodynamics_module_->angular_rescaling_), 1);

  while ((l_.back() + increment) <= l_max) {
    l_.push_back(l_.back() + increment);
  }

  /** - last value set to exactly l_max */

  if (l_.back() != l_max) {
    l_.push_back(l_max);
  }

  l_size_max_ = static_cast<int>(l_.size());

  /* for each mode and type, find relevant size of l array,
     l_size_tt[index_md][index_tt] (since for some modes and types
     l_max can be smaller). Also, maximize this size for each mode to
     find l_size[index_md]. */

  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    l_size_[index_md] = 0;

    for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
      TransferType& type = types_[index_md][index_tt];
      l_max              = type.l_max;

      class_test(l_max > l_[l_size_max_ - 1],
                 "For mode %d, type %d, asked for l_max=%d greater than in Bessel table where "
                 "l_max=%d",
                 index_md,
                 index_tt,
                 l_max,
                 l_[l_size_max_ - 1]);

      /* up to l_max, and two more points where there are any */
      const int index_l = static_cast<int>(std::ranges::lower_bound(l_, l_max) - l_.begin());
      l_size_tt_[index_md][index_tt] = std::min(index_l + 3, l_size_max_);

      l_size_[index_md] = std::max(l_size_[index_md], l_size_tt_[index_md][index_tt]);

      /* the margin of each part of the type at each multipole */
      type.delta_k_neglect.assign(type.parts.size(), std::vector<double>(l_size_max_));
      type.late_source_cut = true;
      for (auto [part, delta_k_neglect] : std::views::zip(type.parts, type.delta_k_neglect)) {
        for (int index_l = 0; index_l < l_size_max_; index_l++) {
          const double l           = static_cast<double>(l_[index_l]);
          delta_k_neglect[index_l] = (part.l_half_neglect > 0.)
                                         ? part.delta_k_neglect *
                                               sqrt(l / (l + part.l_half_neglect))
                                         : part.delta_k_neglect;
        }
        type.late_source_cut = type.late_source_cut && part.late_source_cut;
      }
    }
  }
}

/**
 * Largest q at which any mode has perturbation sources, q = sqrt(k^2 + (1+m)K) with m = 0, 1, 2
 * for scalars, vectors and tensors.
 *
 * @param k_size Input: for each mode, the number of k values to consider
 * @param K      Input: spatial curvature
 * @param sgnK   Input: spatial curvature sign (open/closed/flat)
 */
double TransferModule::transfer_get_q_max(const std::vector<int>& k_size,
                                          double K,
                                          int sgnK) const {
  double k_max = 0.;
  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    k_max = std::max(k_max, perturbations_module_->k_[index_md][k_size[index_md] - 1]);
  }
  if (sgnK >= 0) {
    return k_max;
  }
  const double m = ppt->has_tensors ? 2. : (ppt->has_vectors ? 1. : 0.);
  return sqrt(k_max * k_max + (1. + m) * K);
}

/**
 * This routine defines the number and values of wavenumbers q for
 * each mode (goes smoothly from logarithmic step for small q's to
 * linear step for large q's).
 *
 * @param q_period Input: order of magnitude of the oscillation period of transfer functions
 * @param K        Input: spatial curvature (in absolute value)
 * @param sgnK     Input: spatial curvature sign (open/closed/flat)
 */

void TransferModule::transfer_get_q_list(double q_period, double K, int sgnK) {
  double q_min = 0.;

  /* first value in flat case*/

  if (sgnK == 0) {
    q_min = perturbations_module_->k_min_;
  }

  /* first value in open case*/

  else if (sgnK == -1) {
    q_min = sqrt(perturbations_module_->k_min_ * perturbations_module_->k_min_ + K);
  }

  /* first value in closed case*/

  else if (sgnK == 1) {
    q_min = 3 * sqrt(K);
  }

  const double q_max = transfer_get_q_max(perturbations_module_->k_size_cl_, K, sgnK);

  /* adjust the parameter governing the log step size to curvature */

  const double q_logstep_spline =
      ppr->q_logstep_spline / pow(thermodynamics_module_->angular_rescaling_, ppr->q_logstep_open);

  /* assign the first value before starting the loop */

  q_.clear();
  q_.push_back(q_min);
  int nu           = 3;
  double last_step = 0.;
  int last_index   = 0;

  /* loop over the values */

  while (q_.back() < q_max) {
    const int index_q   = static_cast<int>(q_.size());
    const double q_last = q_.back();
    double q;

    /* cap at 2^25 (~3*10^7) values so that pathological precision
       parameters fail cleanly instead of sampling forever */
    class_test(index_q >= (1 << 25), "buggy q-list definition (q_size=%d)", index_q);

    /* step size formula in flat/open case. Step goes gradually from
       logarithmic to linear:

       - in the small q limit, it is logarithmic with: (delta q / q) =
       q_period * q_logstep_spline

       - in the large q limit, it is linear with: (delta q) = q_period
       * ppr->q_linstep
       */

    if (sgnK <= 0) {
      q = q_last +
          q_period * ppr->q_linstep * q_last / (q_last + ppr->q_linstep / q_logstep_spline);
    }

    /* step size formula in closed case. Same thing excepted that:

       - in the small q limit, the logarithmic step is reduced, being
       given by q_logstep_trapzd, and values are rounded to integer
       values of nu=q/sqrt(K). This happens as long as
       nu<nu_flat_approximation

       - for nu>nu_flat_approximation, the step gradually catches up
       the same expression as in the flat/open case, and there is no
       need to round up to integer nu's.
    */

    else {
      if (nu < static_cast<int>(ppr->hyper_flat_approximation_nu)) {
        q = q_last +
            q_period * ppr->q_linstep * q_last / (q_last + ppr->q_linstep / ppr->q_logstep_trapzd);

        nu         = std::max(nu + 1, static_cast<int>(q / sqrt(K)));
        q          = nu * sqrt(K);
        last_step  = q - q_last;
        last_index = index_q + 1;
      }
      else {
        const double q_step = q_period * ppr->q_linstep * q_last /
                              (q_last + ppr->q_linstep / q_logstep_spline);

        if (index_q - last_index < static_cast<int>(ppr->q_numstep_transition)) {
          q = q_last +
              (1 - static_cast<double>(index_q - last_index) / ppr->q_numstep_transition) *
                  last_step +
              static_cast<double>(index_q - last_index) / ppr->q_numstep_transition * q_step;
        }
        else {
          q = q_last + q_step;
        }
      }
    }

    q_.push_back(q);
  }

  /* drop the last point if we overshot q_max, then infer total number of values */

  if (q_.back() > q_max) {
    q_.pop_back();
  }

  q_size_ = static_cast<int>(q_.size());

  class_test(q_size_ < 2, "buggy q-list definition");

  /* in curved universe, check at which index the flat rescaling
     approximation will start being used */

  if (sgnK != 0) {
    const double q_approximation = ppr->hyper_flat_approximation_nu * sqrt(sgnK * K);
    if (q_approximation < q_[q_size_ - 1]) {
      index_q_flat_approximation_ = static_cast<int>(std::ranges::upper_bound(q_, q_approximation) -
                                                     q_.begin());
      if (ptr->transfer_verbose > 1) {
        printf(
            "Flat bessel approximation spares hyperspherical bessel computations for %d "
            "wavenumbers over a total of %d\n",
            q_size_ - index_q_flat_approximation_,
            q_size_);
      }
    }
    else {
      /* All q values are below the flat approximation threshold, so
         no flat Bessel approximation is used for any q point. Set
         index past the end of the q grid so no valid q index enters
         the flat-approximation branch. Note: consumers that use this
         as an array index (e.g. spectra_compute_cl) must clamp to
         < q_size_. */
      index_q_flat_approximation_ = q_size_;
      if (ptr->transfer_verbose > 1) {
        printf(
            "Cannot use flat bessel approximation, since q_max = %.5e < q_start_approximation = "
            "%.5e\n",
            q_[q_size_ - 1],
            q_approximation);
      }
    }
  }
}

/**
 * Lower anchor of the full-Limber CMB lensing grid.
 *
 * @param k_min      Input: smallest wavenumber solved by the perturbation module
 * @param k_min_flat Input: the flat truncation scale, k_min_tau0/tau0
 * @param sgnK       Input: sign of the spatial curvature
 * @param K          Input: spatial curvature
 * @return the q value at which the geometric grid starts
 */
double TransferModule::LimberGridQMin(double k_min, double k_min_flat, int sgnK, double K) {
  if (sgnK == 0) {
    return k_min;
  }

  /* Closed: the lowest scalar mode is nu = 3. Never anchor below the scale at
     which the flat run truncates, or the grid slides with K instead of
     converging to the flat one. Written as a pure clamp of the existing
     3 sqrt(K), so that every curvature above the crossover is untouched. */
  if (sgnK == 1) {
    return std::max(3. * sqrt(K), k_min_flat);
  }

  /* Open: sqrt(k_min^2 + K) with k_min = sqrt(-K + k_min_flat^2) already
     collapses to the flat anchor, so this converges on its own. */
  return sqrt(k_min * k_min + K);
}

/**
 * Define the coarse logarithmic q-grid used only by the full-Limber CMB
 * lensing calculation. Its upper limit follows the complete perturbation
 * source grid, not k_size_cl.
 */
void TransferModule::transfer_get_q_limber_list(double K, int sgnK) {
  class_test(ppr->q_logstep_limber <= 1.,
             "q_logstep_limber=%e should be strictly larger than one",
             ppr->q_logstep_limber);

  const double q_min = LimberGridQMin(perturbations_module_->k_min_,
                                      ppr->k_min_tau0 / background_module_->conformal_age_,
                                      sgnK,
                                      K);

  double q_max = transfer_get_q_max(perturbations_module_->k_size_, K, sgnK);

  /* the CMB lensing source is continued past the last mode, up to k_max_lensing_extrapolated */
  if (ppt->k_max_lensing_extrapolated > 0.) {
    q_max = std::max(q_max,
                     sqrt(ppt->k_max_lensing_extrapolated * ppt->k_max_lensing_extrapolated + K));
  }

  class_test(q_max <= q_min, "full-Limber q range is invalid: q_min=%e, q_max=%e", q_min, q_max);

  q_size_limber_ = static_cast<int>(log(q_max / q_min) / log(ppr->q_logstep_limber)) + 1;
  class_test(q_size_limber_ < 2,
             "full-Limber q grid contains fewer than two points: q_min=%e, q_max=%e",
             q_min,
             q_max);

  q_limber_.resize(q_size_limber_);
  q_limber_[0] = q_min;
  for (int index_q = 1; index_q < q_size_limber_; index_q++) {
    q_limber_[index_q] = ppr->q_logstep_limber * q_limber_[index_q - 1];
  }
}

/**
 * This routine infers from the q values a list of corresponding k
 * values for each mode.
 *
 * @param K       Input: spatial curvature
 */

void TransferModule::transfer_get_k_list(double K) {
  /* If the first k is below that of the perturbation module at the level of rounding, adjust it to
     avoid interpolation errors */
  auto adjust_first_k = [&](std::vector<double>& k, int index_md, const char* list) {
    const double k_min = perturbations_module_->k_[index_md][0];
    class_test(k_min - k[0] >= 10. * DBL_EPSILON,
               "bug in %s calculation: in perturbation module k_min=%e, in transfer module "
               "k_min[mode=%d]=%e, interpolation impossible",
               list,
               k_min,
               index_md,
               k[0]);
    k[0] = std::max(k[0], k_min);
  };

  k_.resize(md_size_);
  if (do_lcmb_full_limber_) {
    k_limber_.resize(md_size_);
  }

  /* all modes share the q list; beyond the last k of its own, the sources of a mode are zero */
  double k_last_cl = 0.;
  for (int index_md = 0; index_md < md_size_; index_md++) {
    k_last_cl = std::max(k_last_cl,
                         perturbations_module_
                             ->k_[index_md][perturbations_module_->k_size_cl_[index_md] - 1]);
  }

  for (int index_md = 0; index_md < md_size_; index_md++) {
    k_[index_md].resize(q_size_);
    if (do_lcmb_full_limber_) {
      k_limber_[index_md].resize(q_size_limber_);
    }

    const double m = _tensorsEXT_ ? 2. : (_vectorsEXT_ ? 1. : 0.);

    for (int index_q = 0; index_q < q_size_; index_q++) {
      k_[index_md][index_q] = sqrt(q_[index_q] * q_[index_q] - K * (m + 1.));
    }
    if (do_lcmb_full_limber_) {
      for (int index_q = 0; index_q < q_size_limber_; index_q++) {
        k_limber_[index_md][index_q] = sqrt(q_limber_[index_q] * q_limber_[index_q] - K * (m + 1.));
      }
    }

    adjust_first_k(k_[index_md], index_md, "k_list");
    if (do_lcmb_full_limber_) {
      adjust_first_k(k_limber_[index_md], index_md, "full-Limber k-list");
    }

    class_test(k_[index_md][q_size_ - 1] > k_last_cl,
               "bug in k_list calculation: in perturbation module k_max=%e, in transfer module "
               "k_max[mode=%d]=%e, interpolation impossible",
               k_last_cl,
               index_md,
               k_[index_md][q_size_ - 1]);

    if (do_lcmb_full_limber_) {
      /* beyond the last mode, up to k_max_lensing_extrapolated, the source is continued */
      const double k_last = perturbations_module_->k_[0][perturbations_module_->k_size_[0] - 1];
      class_test(k_limber_[index_md][q_size_limber_ - 1] >
                     std::max(k_last, ppt->k_max_lensing_extrapolated) * (1. + 1e-10),
                 "bug in full-Limber k-list calculation: in perturbation module k_max=%e, in "
                 "transfer module k_max[mode=%d]=%e, beyond the continued lensing source (%e)",
                 k_last,
                 index_md,
                 k_limber_[index_md][q_size_limber_ - 1],
                 ppt->k_max_lensing_extrapolated);
    }
  }
}

/**
 * Define once for all the properties of each transfer type: perturbation
 * source, redshift bin, largest multipole, radial function, window, power
 * of k, Limber threshold and neglect rules. Every per-type decision in
 * this module reads these properties.
 */

void TransferModule::transfer_type_properties() {
  constexpr double kNeglectNothing = 1e5; /* 1/Mpc */
  const int nbin                   = ppt->selection_num;

  types_.assign(md_size_, {});
  parts_max_ = 0;

  for (int index_md = 0; index_md < md_size_; index_md++) {
    types_[index_md].resize(tt_size_[index_md]);

    for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
      TransferType& type = types_[index_md][index_tt];

      /* is index_tt one of the nbin types starting at index_first (-1 if there are none)? Then set
         its term and bin. */
      auto in_bins = [&](int index_first, TransferTerm term) {
        if ((index_first >= 0) && (index_tt >= index_first) && (index_tt < index_first + nbin)) {
          type.term = term;
          type.bin  = index_tt - index_first;
        }
      };

      if (index_tt == index_tt_t_) {
        type.term = TransferTerm::cmb_t;
      }
      if (index_tt == index_tt_e_) {
        type.term = TransferTerm::cmb_e;
      }
      if ((_vectorsEXT_ && (index_tt == index_tt_vector_b_)) ||
          (_tensorsEXT_ && (index_tt == index_tt_b_))) {
        type.term = TransferTerm::cmb_b;
      }
      if (_scalarsEXT_) {
        if (index_tt == index_tt_lcmb_) {
          type.term = TransferTerm::cmb_lensing;
        }
        if (index_tt == index_tt_sd_mu_) {
          type.term = TransferTerm::sd_mu;
        }
        if (index_tt == index_tt_sd_y_) {
          type.term = TransferTerm::sd_y;
        }
        in_bins(index_tt_density_, TransferTerm::nc_density);
        in_bins(index_tt_rsd_, TransferTerm::nc_rsd);
        in_bins(index_tt_d0_, TransferTerm::nc_d0);
        in_bins(index_tt_d1_, TransferTerm::nc_d1);
        in_bins(index_tt_nc_g1_, TransferTerm::nc_g1);
        in_bins(index_tt_nc_g2_, TransferTerm::nc_g2);
        in_bins(index_tt_nc_g3_, TransferTerm::nc_g3);
        in_bins(index_tt_nc_lens_, TransferTerm::nc_lens);
        in_bins(index_tt_nc_g4_, TransferTerm::nc_g4);
        in_bins(index_tt_nc_g5_, TransferTerm::nc_g5);
        in_bins(index_tt_lensing_, TransferTerm::galaxy_lensing);
      }

      /* the transfer function can be neglected for l < (q-delta_k_neglect(l)) r_a(tau_rec) */
      auto cmb = [&](int index_tp,
                     radial_function_type radial,
                     double delta_k,
                     bool late_cut,
                     double l_half = 0.) {
        /* mu and y have sources as long as there is heat, far from the last scattering: their cross
           spectra need the temperature and the polarization at the wavenumbers that are neglected
           otherwise, where the signal of decaying dark matter is */
        if (_scalarsEXT_ && perturbations_module_->has_source_sd_) {
          type.parts.push_back({index_tp, radial, kNeglectNothing, 0., late_cut});
          return;
        }
        type.parts.push_back({index_tp, radial, delta_k, l_half, late_cut});
      };
      /* number counts and galaxy lensing: the Limber threshold scales with the mean redshift of the bin */
      auto lss = [&](int index_tp,
                     radial_function_type radial,
                     TransferWindow window,
                     double k_power,
                     double l_limber_over_z) {
        type.parts.push_back({index_tp, radial});
        type.window_type = window;
        type.k_power     = k_power;
        type.l_limber    = l_limber_over_z * ppt->selection_mean[type.bin];
        type.l_max       = ppt->l_lss_max;
      };
      const auto* pt        = perturbations_module_.get();
      const double nc_local = ppr->l_switch_limber_for_nc_local_over_z;
      const double nc_los   = ppr->l_switch_limber_for_nc_los_over_z;
      const auto selection  = TransferWindow::selection;
      const auto integrated = TransferWindow::integrated;

      if (_scalarsEXT_) {
        type.l_max = ppt->l_scalar_max;
        switch (type.term) {
          /* The late sources of temperature are never neglected: T0 holds the late ISW effect, and
             the three parts are integrated together. T1 is e^-kappa k (psi - phi) after
             recombination, the gravitational slip, which a modified gravity keeps at late times. */
          case TransferTerm::cmb_t:
          case TransferTerm::sd_mu:
          case TransferTerm::sd_y: {
            /* mu and y have the same three sources, one after the other */
            const int first = (type.term == TransferTerm::sd_mu)  ? pt->index_tp_sd_mu_
                              : (type.term == TransferTerm::sd_y) ? pt->index_tp_sd_y_
                                                                  : -1;
            cmb((first < 0) ? pt->index_tp_t0_ : first,
                SCALAR_TEMPERATURE_0,
                ppr->transfer_neglect_delta_k_S_t0,
                false,
                ppr->transfer_neglect_l_half_S_t0);
            cmb((first < 0) ? pt->index_tp_t1_ : first + 1,
                SCALAR_TEMPERATURE_1,
                ppr->transfer_neglect_delta_k_S_t1,
                false,
                ppr->transfer_neglect_l_half_S_t1);
            cmb((first < 0) ? pt->index_tp_t2_ : first + 2,
                SCALAR_TEMPERATURE_2,
                ppr->transfer_neglect_delta_k_S_t2,
                false,
                ppr->transfer_neglect_l_half_S_t2);
            break;
          }
          case TransferTerm::cmb_e:
            cmb(pt->index_tp_p_,
                SCALAR_POLARISATION_E,
                ppr->transfer_neglect_delta_k_S_e,
                true,
                ppr->transfer_neglect_l_half_S_e);
            break;
          case TransferTerm::cmb_b:
            break;
          /* CMB lensing potential: an integrated type with support [tau_rec, tau0] */
          case TransferTerm::cmb_lensing:
            type.parts.push_back({pt->index_tp_phi_plus_psi_, SCALAR_TEMPERATURE_0});
            type.window_type = TransferWindow::cmb_lensing;
            type.k_power     = ptr->lcmb_tilt;
            type.k_pivot     = ptr->lcmb_pivot;
            type.l_limber    = floor(ppr->l_switch_limber) + 1.;
            type.full_limber = do_lcmb_full_limber_;
            break;
          /* use here delta_cb rather than delta_m if density number counts calculated only for cold dark matter + baryon */
          /* (this important comment is referenced in a WARNING message in perturbations_module.cpp) */
          case TransferTerm::nc_density:
            lss(pt->index_tp_delta_m_, SCALAR_TEMPERATURE_0, selection, 0., nc_local);
            break;
          case TransferTerm::nc_rsd:
            lss(pt->index_tp_theta_m_, NC_RSD, selection, 0., nc_local);
            break;
          /* factors 1/k^2 and 1/k from the original CLASSgal paper (arXiv:1307.1459) */
          case TransferTerm::nc_d0:
            lss(pt->index_tp_theta_m_, SCALAR_TEMPERATURE_0, selection, -2., nc_local);
            break;
          case TransferTerm::nc_d1:
            lss(pt->index_tp_theta_m_, SCALAR_TEMPERATURE_1, selection, -1., nc_local);
            break;
          case TransferTerm::nc_g1:
            lss(pt->index_tp_psi_, SCALAR_TEMPERATURE_0, selection, 0., nc_local);
            break;
          case TransferTerm::nc_g2:
            lss(pt->index_tp_phi_, SCALAR_TEMPERATURE_0, selection, 0., nc_local);
            break;
          case TransferTerm::nc_g3:
            lss(pt->index_tp_phi_prime_, SCALAR_TEMPERATURE_0, selection, 0., nc_local);
            break;
          /* lensing and g4 share their source, phi + psi; their windows differ */
          case TransferTerm::nc_lens:
          case TransferTerm::nc_g4:
            lss(pt->index_tp_phi_plus_psi_, SCALAR_TEMPERATURE_0, integrated, 0., nc_los);
            break;
          /* factor k from the chi derivative d/dchi j_l(k chi) = k j_l'(k chi). Even if G5 is
             integrated along the line-of-sight, it has the Limber threshold of local terms,
             because it involves the derivative of the Bessel function */
          case TransferTerm::nc_g5:
            lss(pt->index_tp_phi_plus_psi_, SCALAR_TEMPERATURE_1, integrated, 1., nc_local);
            break;
          case TransferTerm::galaxy_lensing:
            lss(pt->index_tp_phi_plus_psi_, SCALAR_TEMPERATURE_0, integrated, 0., nc_los);
            break;
        }

        /* number counts with Dirac selection functions never use the Limber approximation */
        if ((type.bin >= 0) && (ppt->selection == dirac) &&
            (type.term != TransferTerm::galaxy_lensing)) {
          type.l_limber = _HUGE_;
        }
      }

      if (_vectorsEXT_) {
        type.l_max = ppt->l_vector_max;
        /* The late time sources of vector temperature cannot be neglected either: V decays only
           as a^-2 after recombination, and it enters as V' e^-kappa on the j = 1 term in the
           Newtonian gauge but as V e^-kappa on the j = 2 term in the synchronous one, so cutting
           them makes the spectra depend on the gauge (class_public v3.4.0 cuts them). */
        switch (type.term) {
          case TransferTerm::cmb_t:
            cmb(pt->index_tp_vector_t1_,
                VECTOR_TEMPERATURE_1,
                ppr->transfer_neglect_delta_k_V_t1,
                false);
            cmb(pt->index_tp_t2_, VECTOR_TEMPERATURE_2, ppr->transfer_neglect_delta_k_V_t2, false);
            break;
          case TransferTerm::cmb_e:
            cmb(pt->index_tp_p_, VECTOR_POLARISATION_E, ppr->transfer_neglect_delta_k_V_e, true);
            break;
          case TransferTerm::cmb_b:
            cmb(pt->index_tp_p_, VECTOR_POLARISATION_B, ppr->transfer_neglect_delta_k_V_b, true);
            break;
          default:
            break;
        }
      }

      /* the late time sources of tensor temperature can never be neglected */
      if (_tensorsEXT_) {
        type.l_max = ppt->l_tensor_max;
        switch (type.term) {
          case TransferTerm::cmb_t:
            cmb(pt->index_tp_t2_, TENSOR_TEMPERATURE_2, ppr->transfer_neglect_delta_k_T_t2, false);
            break;
          case TransferTerm::cmb_e:
            cmb(pt->index_tp_p_, TENSOR_POLARISATION_E, ppr->transfer_neglect_delta_k_T_e, true);
            break;
          case TransferTerm::cmb_b:
            cmb(pt->index_tp_p_, TENSOR_POLARISATION_B, ppr->transfer_neglect_delta_k_T_b, true);
            break;
          default:
            break;
        }
      }

      class_test(type.parts.empty() || std::ranges::any_of(type.parts,
                                                           [](const TransferPart& part) {
                                                             return part.index_tp < 0;
                                                           }),
                 "no perturbation source associated to transfer type %d of mode %d",
                 index_tt,
                 index_md);
      parts_max_ = std::max(parts_max_, static_cast<int>(type.parts.size()));
    }
  }
}

/**
 * For each selection function, compute once for all the min, mean and
 * max values of conformal time (associated to the min, mean and max
 * values of redshift specified by the user)
 */

void TransferModule::transfer_selection_times() {
  const int nbin = ppt->selection_num;
  selection_tau_min_.assign(nbin, 0.);
  selection_tau_mean_.assign(nbin, 0.);
  selection_tau_max_.assign(nbin, 0.);

  for (int bin = 0; bin < nbin; bin++) {
    /* redshift interval of the bin; the few lines below should be consistent with their
       counterpart in the input module */
    double half_width = 0.;
    if (ppt->selection == gaussian) {
      half_width = ppt->selection_width[bin] * ppr->selection_cut_at_sigma;
    }
    if (ppt->selection == tophat) {
      half_width = (1. + ppr->selection_cut_at_sigma * ppr->selection_tophat_edge) *
                   ppt->selection_width[bin];
    }
    double z_high = ppt->selection_mean[bin] + half_width;
    double z_low  = std::max(ppt->selection_mean[bin] - half_width, 0.);
    if (ppt->selection == tabulated) {
      z_high = ptr->selection_z_max[bin];
      z_low  = ptr->selection_z_min[bin];
    }

    /* lower edge of time interval, higher edge, and central value */
    selection_tau_min_[bin]  = background_module_->background_tau_of_z(z_high);
    selection_tau_max_[bin]  = background_module_->background_tau_of_z(z_low);
    selection_tau_mean_[bin] = background_module_->background_tau_of_z(
        std::max(ppt->selection_mean[bin], 0.));
  }
}

namespace {

/** The values of (tau0-tau) at tau_size >= 2 evenly spaced times from tau_min to tau_max. */
std::vector<double> EvenlySpacedTimes(double tau0, double tau_min, double tau_max, int tau_size) {
  std::vector<double> tau0_minus_tau(tau_size);
  for (int index_tau = 0; index_tau < tau_size - 1; index_tau++) {
    tau0_minus_tau[index_tau] = tau0 - tau_min -
                                (static_cast<double>(index_tau)) /
                                    (static_cast<double>(tau_size) - 1.) * (tau_max - tau_min);
  }
  tau0_minus_tau.back() = tau0 - tau_max;
  return tau0_minus_tau;
}

}  // namespace

/**
 * Define once for all the time sampling of the line-of-sight integral of
 * each transfer type. Types with an identical sampling share it. For each
 * sampling, store the values of (tau0-tau), the weights of the integral
 * over tau, and the indices and weights for resampling the perturbation
 * sources by linear interpolation.
 *
 * The sampling must catch both the time dependence of the transfer source
 * W(tau) S(k, tau) and the oscillations of the Bessel functions. CMB
 * types use the times of the perturbation module. Number count and galaxy
 * lensing types use evenly spaced times: at least ppr->selection_sampling,
 * and enough to sample the oscillations of \f$ j_l(k (\tau_0-\tau)) \f$
 * (period \f$ \Delta \tau = 2\pi/k \f$) for the largest relevant wavenumber,
 * k_max = l_limber/(tau0-tau_mean) for local types and
 * l_limber/((tau0-tau_mean)/2) for integrated ones.
 *
 * @param tau_rec Input: recombination time
 */

void TransferModule::transfer_time_samplings(double tau_rec) {
  const double tau0                 = background_module_->conformal_age_;
  const std::vector<double>& tau_pt = perturbations_module_->tau_sampling_;
  const int tau_size_pt             = perturbations_module_->tau_size_;

  /* description of a time sampling: two types share a sampling if these are equal */
  struct Spec {
    TransferSampling kind;
    double tau_min;
    double tau_max;
    int tau_size;
    double log_step;
    bool operator==(const Spec&) const = default;
  };

  class_test(ppr->selection_sampling_bessel_min <= 0.,
             "selection_sampling_bessel_min=%e should be strictly positive (it is a minimum number "
             "of "
             "sampled points per radian of the Bessel functions)",
             ppr->selection_sampling_bessel_min);

  samplings_.assign(md_size_, {});
  tau_size_max_  = 0;
  tt_per_ts_max_ = 0;

  for (int index_md = 0; index_md < md_size_; index_md++) {
    std::vector<Spec> specs;

    for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
      TransferType& type = types_[index_md][index_tt];
      const int bin      = type.bin;
      Spec spec{TransferSampling::from_perturbations, 0., tau0, 0, 0.};

      switch (type.window_type) {
        /* CMB temperature and polarisation: all times of the perturbation module */
        case TransferWindow::none:
          break;

        /* CMB lensing potential: logarithmic late-time sampling after recombination (class_public #267) */
        case TransferWindow::cmb_lensing:
          spec = {TransferSampling::logarithmic,
                  tau_rec,
                  (1. - ppr->cmb_lensing_sampling_fraction) * tau0,
                  0,
                  ppr->cmb_lensing_sampling_factor /
                      std::min(ppr->l_switch_limber, static_cast<double>(ppt->l_scalar_max))};
          class_test(ppr->cmb_lensing_sampling_factor <= 0.,
                     "cmb_lensing_sampling_factor=%e should be strictly positive",
                     ppr->cmb_lensing_sampling_factor);
          class_test((ppr->cmb_lensing_sampling_fraction <= 0.) ||
                         (ppr->cmb_lensing_sampling_fraction >= 1.),
                     "cmb_lensing_sampling_fraction=%e should be strictly between 0 and 1",
                     ppr->cmb_lensing_sampling_fraction);
          class_test(
              ppr->cmb_lensing_sampling_fraction * spec.log_step <
                  10. * ppr->smallest_allowed_variation,
              "cmb_lensing_sampling_fraction=%e and/or cmb_lensing_sampling_factor=%e are too "
              "small, and/or l_switch_limber=%g and/or l_scalar_max=%d too big: the logarithmic "
              "step sampling the CMB lensing source would reach machine precision",
              ppr->cmb_lensing_sampling_fraction,
              ppr->cmb_lensing_sampling_factor,
              ppr->l_switch_limber,
              ppt->l_scalar_max);
          break;

        /* local number count contributions: the support of the selection function of the bin,
           with one point for a Dirac selection function */
        case TransferWindow::selection: {
          spec = {TransferSampling::uniform,
                  selection_tau_min_[bin],
                  selection_tau_max_[bin],
                  1,
                  0.};
          if (spec.tau_min != spec.tau_max) {
            const int l_limber = ppr->l_switch_limber_for_nc_local_over_z *
                                 ppt->selection_mean[bin];
            spec.tau_size =
                std::max(static_cast<int>(ppr->selection_sampling),
                         static_cast<int>(static_cast<int>((spec.tau_max - spec.tau_min) /
                                                           ((tau0 - selection_tau_mean_[bin]) /
                                                            std::min(l_limber, ppt->l_lss_max))) *
                                          ppr->selection_sampling_bessel));
          }
          break;
        }

        /* number count contributions integrated along the line of sight, and galaxy
           lensing: from the beginning of the selection function of the bin till today */
        case TransferWindow::integrated: {
          spec               = {TransferSampling::uniform, selection_tau_min_[bin], tau0, 0, 0.};
          const bool g5      = (type.term == TransferTerm::nc_g5);
          const int l_limber = (g5 ? ppr->l_switch_limber_for_nc_local_over_z
                                   : ppr->l_switch_limber_for_nc_los_over_z) *
                               ppt->selection_mean[bin];
          spec.tau_size =
              std::max(static_cast<int>(ppr->selection_sampling),
                       static_cast<int>(static_cast<int>((tau0 - spec.tau_min) /
                                                         ((tau0 - selection_tau_mean_[bin]) / 2. /
                                                          std::min(l_limber, ppt->l_lss_max))) *
                                        (g5 ? ppr->selection_sampling_bessel
                                            : ppr->selection_sampling_bessel_los)));
          break;
        }
      }

      if (spec.kind == TransferSampling::from_perturbations) {
        spec.tau_size = static_cast<int>(tau_pt.end() -
                                         std::ranges::upper_bound(tau_pt, spec.tau_min));
      }

      /* reuse the sampling of a previous type if identical */
      auto found    = std::ranges::find(specs, spec);
      type.index_ts = static_cast<int>(found - specs.begin());
      if (found == specs.end()) {
        specs.push_back(spec);
      }
    }

    /* fill each sampling */
    samplings_[index_md].resize(specs.size());

    for (auto [spec, sampling] : std::views::zip(specs, samplings_[index_md])) {
      std::vector<double>& t0mt = sampling.tau0_minus_tau;

      switch (spec.kind) {
        /* a subset of the perturbation times: no interpolation needed */
        case TransferSampling::from_perturbations:
          for (int index_tau_pt = tau_size_pt - spec.tau_size; index_tau_pt < tau_size_pt;
               index_tau_pt++) {
            t0mt.push_back(tau0 - tau_pt[index_tau_pt]);
            sampling.index_tau_pt.push_back(std::min(index_tau_pt, tau_size_pt - 2));
            sampling.weight_tau_pt.push_back((index_tau_pt == tau_size_pt - 1) ? 1. : 0.);
          }
          break;

        /* evenly spaced times */
        case TransferSampling::uniform:
          if (spec.tau_size == 1) {
            t0mt.push_back(tau0 - spec.tau_min);
          }
          else {
            t0mt = EvenlySpacedTimes(tau0, spec.tau_min, spec.tau_max, spec.tau_size);
          }
          break;

        case TransferSampling::logarithmic:
          t0mt = transfer_logarithmic_sampling(spec.tau_min, spec.tau_max, spec.log_step);
          break;
      }

      /* bracketing perturbation times by bisection */
      const int tau_size = static_cast<int>(t0mt.size());
      if (spec.kind != TransferSampling::from_perturbations) {
        for (const double tau0_minus_tau : t0mt) {
          const double tau = tau0 - tau0_minus_tau;
          const int inf    = array_search_bisect(tau_size_pt, tau_pt.data(), tau);
          sampling.index_tau_pt.push_back(inf);
          sampling.weight_tau_pt.push_back((tau - tau_pt[inf]) / (tau_pt[inf + 1] - tau_pt[inf]));
        }
      }

      /* for evenly spaced times: largest q at which the Bessel functions j_l(q(tau0-tau))
         are sampled with at least selection_sampling_bessel_min points per radian. (The
         logarithmic sampling is built to resolve them down to tau0.) */
      if ((spec.kind == TransferSampling::uniform) && (tau_size > 1)) {
        sampling.q_max_sampled = (tau_size - 1.) / (spec.tau_max - spec.tau_min) /
                                 ppr->selection_sampling_bessel_min;
      }

      /* Weights of the integral over tau. On the graded times of the perturbation module the
         trapezoidal rule is of second order only (1.1e-3 in C_l at the defaults), so there we
         integrate the natural cubic spline through the samples, on increasing times:
         docs/superpowers/specs/2026-12-26-line-of-sight-spline-weights-design.md

         The last interval ends today, so its length is arbitrary. When it is short, a spline through
         the last sample has large weights of opposite sign in the last two, which do not cancel
         because the Bessel cut drops the sample of today. The last interval stays trapezoidal. */
      sampling.w_tau.resize(tau_size);
      if (spec.kind == TransferSampling::from_perturbations) {
        std::vector<double> minus_t0mt(tau_size);
        std::ranges::transform(t0mt, minus_t0mt.begin(), std::negate<>());
        array_spline_integration_weights(minus_t0mt.data(),
                                         tau_size - 1,
                                         0,
                                         _SPLINE_NATURAL_,
                                         sampling.w_tau.data());
        const double half_last_step   = (t0mt[tau_size - 2] - t0mt[tau_size - 1]) / 2.;
        sampling.w_tau[tau_size - 2] += half_last_step;
        sampling.w_tau[tau_size - 1]  = half_last_step;
      }
      else {
        array_trapezoidal_mweights(t0mt.data(), tau_size, sampling.w_tau.data());
      }
      tau_size_max_ = std::max(tau_size_max_, tau_size);
    }

    for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
      std::vector<int>& types = samplings_[index_md][types_[index_md][index_tt].index_ts].types;
      types.push_back(index_tt);
      tt_per_ts_max_ = std::max(tt_per_ts_max_, static_cast<int>(types.size()));
    }
  }
}

/**
 * Time sampling of the CMB lensing source (class_public #267): keep the
 * perturbation times after tau_min as long as their step is smaller than
 * (tau0-tau)*log_step; then continue with the logarithmic step
 * Delta tau = (tau0-tau)*log_step until tau_max; then end at tau0. The
 * logarithmic steps resolve the 1/chi lensing kernel and the Bessel
 * functions down to small distances, which the perturbation sampling,
 * designed for the time dependence of the sources, does not.
 *
 * @param tau_min  Input: sampled times are larger than tau_min
 * @param tau_max  Input: largest time sampled with logarithmic steps
 * @param log_step Input: logarithmic step Delta tau/(tau0-tau)
 * @return values of (tau0-tau) in decreasing order
 */

std::vector<double> TransferModule::transfer_logarithmic_sampling(double tau_min,
                                                                  double tau_max,
                                                                  double log_step) {
  const double tau0                 = background_module_->conformal_age_;
  const std::vector<double>& tau_pt = perturbations_module_->tau_sampling_;
  const int tau_size_pt             = perturbations_module_->tau_size_;
  std::vector<double> tau0_minus_tau;

  /* throw away times before tau_min */
  int index_tau_pt = static_cast<int>(std::ranges::upper_bound(tau_pt, tau_min) - tau_pt.begin());
  class_test((index_tau_pt < 1) || (index_tau_pt >= tau_size_pt),
             "the perturbation sources should be sampled on both sides of tau=%e (index %d of %d)",
             tau_min,
             index_tau_pt,
             tau_size_pt);

  /* use the time steps of the perturbation module as long as they are smaller than (tau0-tau)*log_step */
  while ((index_tau_pt < tau_size_pt) && (tau_pt[index_tau_pt] - tau_pt[index_tau_pt - 1] <
                                          (tau0 - tau_pt[index_tau_pt - 1]) * log_step)) {
    tau0_minus_tau.push_back(tau0 - tau_pt[index_tau_pt]);
    index_tau_pt++;
  }

  /* if we have not reached tau0 already, use the logarithmic step until tau = tau_max, then tau0
     (replacing the last value if it overshoots tau0) */
  if (index_tau_pt < tau_size_pt) {
    double tau = tau_pt[index_tau_pt - 1];
    while (tau < tau_max) {
      tau += (tau0 - tau) * log_step;
      tau0_minus_tau.push_back(tau0 - tau);
    }
    if (tau0_minus_tau.back() > 0.) {
      tau0_minus_tau.push_back(0.);
    }
    else {
      tau0_minus_tau.back() = 0.;
    }
  }

  return tau0_minus_tau;
}

/**
 * Compute the transfer functions \f$ \Delta_l^{X} (q) \f$ for a given
 * wavenumber q, for all modes, initial conditions, types and multipoles.
 *
 * For each mode, interpolate all the needed perturbation sources at k(q).
 * Then, for each time sampling, build the transfer sources of all the types
 * sharing it with transfer_sources(). For each l, choose the method for each
 * of these types and initial conditions with transfer_select_method(), and
 * compute the transfer functions with transfer_limber() or a line-of-sight
 * integral: transfer_project() in flat space, transfer_integrate() in curved
 * space, after interpolating the needed Bessel functions once for all of them
 * with transfer_bessel_interpolate().
 *
 * @param index_q             Input: index of wavenumber in q_ or q_limber_
 * @param tau_rec             Input: recombination time
 * @param pert_sources        Input: perturbation sources
 * @param pert_sources_spline Input: second derivatives of the perturbation sources with respect to k
 * @param ptw                 Input: workspace
 * @param use_full_limber     Input: whether index_q refers to the full-Limber grid q_limber_
 */

void TransferModule::transfer_compute_for_each_q(
    int index_q,
    double tau_rec,
    const std::vector<std::vector<const double*>>& pert_sources,
    const std::vector<std::vector<std::vector<double>>>& pert_sources_spline,
    struct transfer_workspace* ptw,
    bool use_full_limber) {
  const double ra_rec = (background_module_->conformal_age_ - tau_rec) *
                        thermodynamics_module_->angular_rescaling_;

  for (int index_md = 0; index_md < md_size_; index_md++) {
    const std::vector<TransferType>& types = types_[index_md];
    const int ic_size                      = perturbations_module_->ic_size_[index_md];
    const int tp_size                      = perturbations_module_->tp_size_[index_md];

    /* in the full Limber scheme, only the types with the full_limber flag are computed */
    auto computed = [&](int index_tt) { return !use_full_limber || types[index_tt].full_limber; };

    const double q = use_full_limber ? q_limber_[index_q] : q_[index_q];
    const double k = use_full_limber ? k_limber_[index_md][index_q] : k_[index_md][index_q];
    const double k_last =
        perturbations_module_->k_[index_md][perturbations_module_->k_size_[index_md] - 1];
    const bool extrapolate = use_full_limber && !lensing_source_extrapolation_.empty() &&
                             (k > k_last);
    const double k_max =
        use_full_limber
            ? (lensing_source_extrapolation_.empty()
                   ? k_last
                   : std::max(k_last, ppt->k_max_lensing_extrapolated))
            : perturbations_module_->k_[index_md][perturbations_module_->k_size_cl_[index_md] - 1];
    std::vector<double>& transfer = use_full_limber ? transfer_limber_[index_md]
                                                    : transfer_[index_md];
    const int q_size              = use_full_limber ? q_size_limber_ : q_size_;

    /* if we reached q_max for this mode, there is nothing to be done */
    if (k > k_max) {
      continue;
    }

    /** - interpolate at k all the perturbation sources needed by this mode */

    std::ranges::fill(ptw->is_interpolated, 0);
    for (int index_ic = 0; index_ic < ic_size; index_ic++) {
      for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
        if (!computed(index_tt)) {
          continue;
        }
        for (const TransferPart& part : types[index_tt].parts) {
          const int index_source = index_ic * tp_size + part.index_tp;
          if (ptw->is_interpolated[index_source]) {
            continue;
          }
          ptw->interpolated_sources[index_source].resize(perturbations_module_->tau_size_);
          if (extrapolate) {
            /* only the CMB lensing type is computed in the full-Limber scheme */
            class_test(part.index_tp != perturbations_module_->index_tp_phi_plus_psi_,
                       "only the CMB lensing source can be continued past the last mode");
            transfer_extrapolate_lensing_source(k,
                                                index_ic,
                                                ptw->interpolated_sources[index_source].data());
          }
          else {
            transfer_interpolate_sources(k,
                                         index_md,
                                         pert_sources[index_md][index_source],
                                         pert_sources_spline[index_md][index_source].data(),
                                         ptw->interpolated_sources[index_source].data());
          }
          ptw->is_interpolated[index_source] = 1;
        }
      }
    }

    /** - loop over time samplings */

    for (const TransferTimeSampling& sampling : samplings_[index_md]) {
      const int tt_size_ts = static_cast<int>(sampling.types.size());
      if (std::ranges::none_of(sampling.types, computed)) {
        continue;
      }

      const std::vector<double>& tau0_minus_tau = sampling.tau0_minus_tau;
      const int tau_size                        = static_cast<int>(tau0_minus_tau.size());

      /* in flat space, the line-of-sight integrals are projected onto the Bessel table */
      const bool project = !use_full_limber && (ptw->sgnK == 0);

      /* radial coordinates r(tau0-tau) and a few related trigonometric functions,
         and the largest q at which the Bessel functions are tabulated */
      double q_max_bessel = 0.;
      if (!use_full_limber) {
        transfer_radial_coordinates(ptw, tau0_minus_tau.data(), tau_size, k);
        /* tau0_minus_tau decreases with the index */
        const auto after_cut = std::ranges::partition_point(tau0_minus_tau, [ptw](double v) {
          return v >= ptw->tau0_minus_tau_cut;
        });
        ptw->index_tau_cut   = static_cast<int>(after_cut - tau0_minus_tau.begin()) - 1;
        if (project) {
          const int early_size = ptw->index_tau_cut + 1;
          ptw->bessel_nodes[0].Locate(*ptw->pBIS, ptw->chi.data(), early_size);
          ptw->bessel_nodes[1].Locate(*ptw->pBIS,
                                      ptw->chi.data() + early_size,
                                      tau_size - early_size);
          std::ranges::fill(ptw->is_projected, 0);
        }
        q_max_bessel = (ptw->sgnK == 0) ? bessel_x_max_ / tau0_minus_tau[0] : q_[q_size_ - 1];
      }

      /* transfer sources W(tau) S(k,tau) (k/k_pivot)^k_power of the types using this sampling */
      for (int index_ic = 0; index_ic < ic_size; index_ic++) {
        for (int n = 0; n < tt_size_ts; n++) {
          const int index_tt = sampling.types[n];
          if (!computed(index_tt)) {
            continue;
          }
          const int index_n   = index_ic * tt_per_ts_max_ + n;
          const auto& parts   = types[index_tt].parts;
          const int part_size = static_cast<int>(parts.size());
          for (int index_part = 0; index_part < part_size; index_part++) {
            transfer_sources(ptw->interpolated_sources[index_ic * tp_size +
                                                       parts[index_part].index_tp]
                                 .data(),
                             k,
                             index_md,
                             index_tt,
                             transfer_source_of_part(ptw, index_n, index_part));
          }
          /* where the source last differs from zero, at or before each time: the same for
             every multipole, so found here once rather than by a scan per multipole */
          int* last_nonzero = ptw->last_nonzero_source.data() +
                              static_cast<size_t>(index_n) * tau_size_max_;
          int last          = -1;
          for (int index_tau = 0; index_tau < tau_size; index_tau++) {
            for (int index_part = 0; index_part < part_size; index_part++) {
              if (transfer_source_of_part(ptw, index_n, index_part)[index_tau] != 0.) {
                last = index_tau;
              }
            }
            last_nonzero[index_tau] = last;
          }
        }
      }

      /* the last time at which the Bessel function is not negligible: it moves little from one
         multipole to the next, so it is followed rather than searched for */
      int index_tau_max_bessel = tau_size - 1;

      for (int index_l = 0; index_l < l_size_[index_md]; index_l++) {
        const double l = static_cast<double>(l_[index_l]);

        /* choose the method for each (initial condition, type) using this sampling, and find
           which Bessel functions are needed, and at how many times */
        /* above 0 in any case: at today itself, which can be a sampled time, some radial functions
           have 1/sin(chi) = 1/0 */
        const double tau0_minus_tau_min_bessel =
            use_full_limber ? 0.
                            : std::max(transfer_bessel_cut(ptw, index_q, index_l, k),
                                       std::numeric_limits<double>::min());
        while (index_tau_max_bessel >= 0 &&
               tau0_minus_tau[index_tau_max_bessel] < tau0_minus_tau_min_bessel) {
          index_tau_max_bessel--;
        }
        while (index_tau_max_bessel + 1 < tau_size &&
               tau0_minus_tau[index_tau_max_bessel + 1] >= tau0_minus_tau_min_bessel) {
          index_tau_max_bessel++;
        }
        int bessel_size = 0;
        BesselNeeds needs{false, false, false};

        for (int index_ic = 0; index_ic < ic_size; index_ic++) {
          for (int n = 0; n < tt_size_ts; n++) {
            const int index_tt   = sampling.types[n];
            const int index_n    = index_ic * tt_per_ts_max_ + n;
            ptw->method[index_n] = transfer_select_method(ptw,
                                                          index_q,
                                                          index_md,
                                                          index_tt,
                                                          index_l,
                                                          q,
                                                          ra_rec,
                                                          q_max_bessel,
                                                          sampling,
                                                          ptw->last_nonzero_source.data() +
                                                              index_n * tau_size_max_,
                                                          use_full_limber,
                                                          index_tau_max_bessel,
                                                          &ptw->index_tau_max[index_n],
                                                          &ptw->active_parts[index_n]);
            if (ptw->method[index_n] == TransferMethod::line_of_sight) {
              bessel_size                  = std::max(bessel_size, ptw->index_tau_max[index_n] + 1);
              const BesselNeeds type_needs = transfer_radial_function_needs(types[index_tt]);
              needs.Phi                    = needs.Phi || type_needs.Phi;
              needs.dPhi                   = needs.dPhi || type_needs.dPhi;
              needs.d2Phi                  = needs.d2Phi || type_needs.d2Phi;
            }
          }
        }

        /* interpolate these Bessel functions once for all types and initial conditions */
        if (bessel_size > 0 && !project) {
          transfer_bessel_interpolate(ptw, index_q, index_l, bessel_size, needs);
        }

        /* compute and store the transfer functions */
        for (int index_ic = 0; index_ic < ic_size; index_ic++) {
          for (int n = 0; n < tt_size_ts; n++) {
            const int index_tt       = sampling.types[n];
            const int index_n        = index_ic * tt_per_ts_max_ + n;
            const TransferType& type = types[index_tt];

            double transfer_function = 0.;
            if (project && ptw->method[index_n] == TransferMethod::line_of_sight) {
              transfer_function = transfer_project(ptw,
                                                   index_l,
                                                   type,
                                                   sampling,
                                                   index_n,
                                                   k * tau0_minus_tau_min_bessel);
            }
            else if (ptw->method[index_n] != TransferMethod::zero) {
              for (int index_part = 0; index_part < static_cast<int>(type.parts.size());
                   index_part++) {
                if ((ptw->active_parts[index_n] & (1U << index_part)) == 0) {
                  continue;
                }
                const radial_function_type radial_type = type.parts[index_part].radial_type;
                const double* source = transfer_source_of_part(ptw, index_n, index_part);
                transfer_function +=
                    (ptw->method[index_n] == TransferMethod::limber)
                        ? transfer_limber(ptw, l, q, radial_type, tau0_minus_tau, source)
                        : transfer_integrate(ptw,
                                             index_l,
                                             k,
                                             radial_type,
                                             sampling,
                                             source,
                                             ptw->index_tau_max[index_n]);
              }
            }

            if (computed(index_tt)) {
              transfer[((index_ic * tt_size_[index_md] + index_tt) * l_size_[index_md] + index_l) *
                           q_size +
                       index_q] = transfer_function;
            }
          }
        }
      } /* end of loop over l */
    } /* end of loop over time samplings */
  } /* end of loop over modes */
}

/**
 * Compute the radial coordinates (argument of the Bessel functions) of a
 * time sampling, and some trigonometric functions of them.
 *
 * @param ptw            Input/Output: workspace (results stored there)
 * @param tau0_minus_tau Input: sampled values of (tau0-tau)
 * @param tau_size       Input: number of sampled values
 * @param k              Input: wavenumber
 */

void TransferModule::transfer_radial_coordinates(struct transfer_workspace* ptw,
                                                 const double* tau0_minus_tau,
                                                 int tau_size,
                                                 double k) {
  const double sqrt_absK = sqrt(ptw->sgnK * ptw->K);

  switch (ptw->sgnK) {
    case 1:
      for (int index_tau = 0; index_tau < tau_size; index_tau++) {
        ptw->chi[index_tau]          = sqrt_absK * tau0_minus_tau[index_tau];
        const double csc             = 1. / sin(ptw->chi[index_tau]);
        ptw->chi_over_sin[index_tau] = ptw->chi[index_tau] * csc;
        ptw->cscKgen[index_tau]      = sqrt_absK / k * csc;
        ptw->cotKgen[index_tau]      = ptw->cscKgen[index_tau] * cos(ptw->chi[index_tau]);
      }
      break;
    case 0:
      for (int index_tau = 0; index_tau < tau_size; index_tau++) {
        ptw->chi[index_tau]     = k * tau0_minus_tau[index_tau];
        ptw->cscKgen[index_tau] = 1.0 / ptw->chi[index_tau];
        ptw->cotKgen[index_tau] = 1.0 / ptw->chi[index_tau];
      }
      break;
    case -1:
      for (int index_tau = 0; index_tau < tau_size; index_tau++) {
        ptw->chi[index_tau]          = sqrt_absK * tau0_minus_tau[index_tau];
        const double csc             = 1. / sinh(ptw->chi[index_tau]);
        ptw->chi_over_sin[index_tau] = ptw->chi[index_tau] * csc;
        ptw->cscKgen[index_tau]      = sqrt_absK / k * csc;
        ptw->cotKgen[index_tau]      = ptw->cscKgen[index_tau] * cosh(ptw->chi[index_tau]);
      }
      break;
  }
}

/**
 * Fit, at each time, the form the linear CMB lensing source takes at high k,
 * (phi+psi) k^2 = A ln k + B + C/k, over the last factor of three of the perturbation
 * modes (AsymptoticExtrapolation). Only when the full-Limber grid reaches beyond the last
 * mode (perturbs::k_max_lensing_extrapolated).
 */
void TransferModule::transfer_lensing_source_extrapolation() {
  lensing_source_extrapolation_.clear();
  if (!do_lcmb_full_limber_ || !ppt->has_scalars) {
    return;
  }
  const int index_md = perturbations_module_->index_md_scalars_;
  const int k_size   = perturbations_module_->k_size_[index_md];
  if (ppt->k_max_lensing_extrapolated <= perturbations_module_->k_[index_md][k_size - 1]) {
    return;
  }
  const int ic_size  = perturbations_module_->ic_size_[index_md];
  const int tp_size  = perturbations_module_->tp_size_[index_md];
  const int tau_size = perturbations_module_->tau_size_;
  lensing_source_extrapolation_.reserve(static_cast<std::size_t>(ic_size) * tau_size);
  for (int index_ic = 0; index_ic < ic_size; index_ic++) {
    const std::vector<double>& source =
        perturbations_module_->sources_[index_md][index_ic * tp_size +
                                                  perturbations_module_->index_tp_phi_plus_psi_];
    for (int index_tau = 0; index_tau < tau_size; index_tau++) {
      lensing_source_extrapolation_.emplace_back(perturbations_module_->k_[index_md].data(),
                                                 source.data() +
                                                     static_cast<std::size_t>(index_tau) * k_size,
                                                 k_size,
                                                 1,
                                                 2);
    }
  }
}

/**
 * The CMB lensing source at a k beyond the last perturbation mode: the continued linear
 * source times the non-linear correction there (NonlinearModule::NlCorrDensityBeyondKMax).
 *
 * @param k                    Input: wavenumber beyond the last mode
 * @param index_ic             Input: index of initial condition
 * @param interpolated_sources Output: the source at k on the times of the perturbation module
 */
void TransferModule::transfer_extrapolate_lensing_source(double k,
                                                         int index_ic,
                                                         double* interpolated_sources) const {
  const int tau_size = perturbations_module_->tau_size_;
  for (int index_tau = 0; index_tau < tau_size; index_tau++) {
    double source =
        lensing_source_extrapolation_[static_cast<std::size_t>(index_ic) * tau_size + index_tau](k);
    if (pnl->method != nl_none) {
      source *=
          nonlinear_module_->NlCorrDensityBeyondKMax(nonlinear_module_->index_pk_m_, index_tau, k);
    }
    interpolated_sources[index_tau] = source;
  }
}

/**
 * This routine interpolates sources \f$ S(k, \tau) \f$ for each mode,
 * initial condition and type (of perturbation module), to get them at
 * the right values of k, using the spline interpolation method.
 *
 * @param k                     Input: wavenumber
 * @param index_md              Input: index of mode
 * @param pert_source           Input: array of sources
 * @param pert_source_spline    Input: array of second derivative of sources
 * @param interpolated_sources  Output: array of interpolated sources (filled here but allocated in transfer_init() to avoid numerous reallocation)
 */

void TransferModule::transfer_interpolate_sources(
    double k,
    int index_md,
    const double*
        pert_source, /* array with argument pert_source[index_tau*perturbations_module_->k_size_[index_md]+index_k] (must be allocated) */
    const double*
        pert_source_spline, /* array with argument pert_source_spline[index_tau*perturbations_module_->k_size_[index_md]+index_k] (must be allocated) */
    double*
        interpolated_sources /* array with argument interpolated_sources[index_tau] (must be allocated) */
) {
  const std::vector<double>& k_pt = perturbations_module_->k_[index_md];
  const int k_size                = perturbations_module_->k_size_[index_md];

  /** - interpolate at each k value using the usual
      spline interpolation algorithm. */

  int index_k = 0;
  while (((index_k + 2) < k_size) && (k_pt[index_k + 1] < k)) {
    index_k++;
  }

  const double h = k_pt[index_k + 1] - k_pt[index_k];
  class_test(h == 0., "stop to avoid division by zero");

  const double b = (k - k_pt[index_k]) / h;
  const double a = 1. - b;

  for (int index_tau = 0; index_tau < perturbations_module_->tau_size_; index_tau++) {
    const double* source            = pert_source + index_tau * k_size + index_k;
    const double* spline            = pert_source_spline + index_tau * k_size + index_k;
    interpolated_sources[index_tau] = a * source[0] + b * source[1] +
                                      ((a * a * a - a) * spline[0] + (b * b * b - b) * spline[1]) *
                                          h * h / 6.0;
  }
}

/**
 * The code makes a distinction between "perturbation sources"
 * (e.g. gravitational potential) and "transfer sources" (e.g. total
 * density fluctuations, obtained through the Poisson equation, and
 * observed with a given selection function).
 *
 * This routine computes the transfer source of a type on its time
 * sampling, \f$ S(k,\tau) W(\tau) (k/k_{pivot})^{k_{power}} \f$, by
 * resampling the interpolated perturbation source with the precomputed
 * linear-interpolation weights of the sampling.
 *
 * @param interpolated_sources  Input: perturbation source at k, on the times of the perturbation module
 * @param k                     Input: wavenumber
 * @param index_md              Input: index of mode
 * @param index_tt              Input: index of type
 * @param sources               Output: transfer source
 */

void TransferModule::transfer_sources(const double* interpolated_sources,
                                      double k,
                                      int index_md,
                                      int index_tt,
                                      double* sources) const {
  const TransferType& type             = types_[index_md][index_tt];
  const TransferTimeSampling& sampling = samplings_[index_md][type.index_ts];
  const int tau_size                   = static_cast<int>(sampling.tau0_minus_tau.size());
  const int* index_tau_pt              = sampling.index_tau_pt.data();
  const double* weight_tau_pt          = sampling.weight_tau_pt.data();
  const double* window                 = type.window.data();

  const double k_factor = (type.k_power != 0.) ? pow(k / type.k_pivot, type.k_power) : 1.;

  for (int index_tau = 0; index_tau < tau_size; index_tau++) {
    const int i        = index_tau_pt[index_tau];
    const double w     = weight_tau_pt[index_tau];
    sources[index_tau] = (interpolated_sources[i] * (1. - w) + w * interpolated_sources[i + 1]) *
                         window[index_tau] * k_factor;
  }
}

/**
 * Arbitrarily normalized selection function dN/dz(z,bin)
 *
 * @param bin                   Input: redshift bin number
 * @param z                     Input: one value of redshift
 * @return the selection function
 */

double TransferModule::transfer_selection_function(int bin, double z) const {
  double selection;
  int last_index;

  /* trivial dirac case */
  if (ppt->selection == dirac) {
    return 1.;
  }

  /* tabulated case: spline interpolation of the selection function of the bin, set to zero
     outside of the tabulated range (and wherever the spline would become negative) */
  if (ppt->selection == tabulated) {
    const std::vector<double>& z_file = ptr->selection_file_z;
    if ((z < z_file.front()) || (z > z_file.back())) {
      return 0.;
    }
    array_interpolate_spline(z_file.data(),
                             static_cast<int>(z_file.size()),
                             ptr->selection_file_dNdz[bin].data(),
                             selection_file_ddNdz_[bin].data(),
                             1,
                             z,
                             &last_index,
                             &selection,
                             1);
    return std::max(selection, 0.);
  }

  /* difference between z and the bin center (we can take the absolute
     value as long as all selection functions are symmetric around
     x=0) */
  const double x = fabs(z - ppt->selection_mean[bin]);

  /* gaussian case (the function is anyway normalized later
     automatically, but could not resist to normalize it already
     here) */
  if (ppt->selection == gaussian) {
    selection = exp(-0.5 * pow(x / ppt->selection_width[bin], 2)) / ppt->selection_width[bin] /
                sqrt(2. * _PI_);
  }

  /* top-hat case, with smoothed edges. The problem with sharp edges
     is that the final result will be affected by random
     noise. Indeed, the values of k at which the transfer functions
     Delta_l(k) are sampled will never coincide with the actual edges
     of the true transfer function (computed with or even without the
     Limber approximation). Hence the integral Cl=\int dk
     Delta_l(k)**2 (...) will be imprecise and will fluctuate randomly
     with the resolution along k. With smooth edges, the problem is
     solved, and the final Cls become mildly dependent on the
     resolution along k. */

  else if (ppt->selection == tophat) {
    /* selection function, centered on z=mean (i.e. on x=0), equal to
       one around x=0, with tanh step centered on x=width, of width
       delta x = 0.1*width
    */
    selection = (1. - tanh((x - ppt->selection_width[bin]) /
                           (ppr->selection_tophat_edge * ppt->selection_width[bin]))) /
                2.;
  }

  else {
    class_stop("invalid choice of selection function");
  }

  /* the global selection function, multiplying that of each bin */
  if (ptr->has_nz_file) {
    const double z_min = std::min(nz_z_.front(), nz_z_.back());
    const double z_max = std::max(nz_z_.front(), nz_z_.back());
    class_test((z < z_min) || (z > z_max),
               "Your input file for the selection function only covers the redshift range [%f "
               ": %f]. However, your input for the selection function requires z=%f",
               z_min,
               z_max,
               z);

    double dNdz;
    array_interpolate_spline(nz_z_.data(),
                             static_cast<int>(nz_z_.size()),
                             nz_nz_.data(),
                             nz_ddnz_.data(),
                             1,
                             z,
                             &last_index,
                             &dNdz,
                             1);
    selection *= dNdz;
  }
  else if (ptr->has_nz_analytic) {
    selection *= transfer_dNdz_analytic(z).dNdz;
  }

  return selection;
}

/**
 * Analytic form for dNdz distribution, from arXiv:1004.4640
 *
 * @param z            Input: redshift
 * @return the density per redshift dN/dz, and dln(dN/dz)/dz, used optionally for the source evolution
 */

TransferModule::RedshiftDistribution TransferModule::transfer_dNdz_analytic(double z) {
  /* Implement here your favorite analytic ansatz for the selection
     function. Typical function for photometric sample: dN/dz =
     (z/z0)^alpha exp[-(z/z0)^beta]. Then: dln(dN/dz)/dz = (alpha -
     beta*(z/z0)^beta)/z. In principle, one is free to use different
     ansatz for the selection function and the evolution
     function. Since the selection function uses only dN/dz, while the
     evolution uses only dln(dN/dz)/dz, it is possible to use
     different functions for dN/dz and dln(dN/dz)/dz */

  //Euclid IST dNdz, do not change this!
  const double z0    = 0.9 / pow(2., 1. / 2.);
  const double alpha = 2.0;
  const double beta  = 1.5;

  return {pow(z / z0, alpha) * exp(-pow(z / z0, beta)), (alpha - pow(z / z0, beta) * beta) / z};
}

/**
 * Compute and normalize selection function for a set of time values
 *
 * @param selection             Output: normalized selection function
 * @param tau0_minus_tau        Input: values of (tau0-tau) at which source are sample
 * @param w_trapz               Input: trapezoidal weights for integration over tau
 * @param tau_size              Input: size of previous two arrays
 * @param pvecback              Input: allocated array of background values
 * @param tau0                  Input: time today
 * @param bin                   Input: redshift bin number
 */

void TransferModule::transfer_selection_compute(double* selection,
                                                const double* tau0_minus_tau,
                                                const double* w_trapz,
                                                int tau_size,
                                                double* pvecback,
                                                double tau0,
                                                int bin) {
  if (tau_size > 1) {
    /* loop over time */
    int last_index;
    for (int index_tau = 0; index_tau < tau_size; index_tau++) {
      /* running value of time */
      const double tau = tau0 - tau0_minus_tau[index_tau];

      /* get background quantities at this time */
      background_module_->background_at_tau(tau,
                                            pba->long_info,
                                            pba->inter_normal,
                                            &last_index,
                                            pvecback);

      /* infer redshift */
      const double z = 1. / pvecback[background_module_->index_bg_a_] - 1.;

      /* dN/dtau = dN/dz(z,bin) * dz/dtau = dN/dz * H */
      selection[index_tau] = transfer_selection_function(bin, z) *
                             pvecback[background_module_->index_bg_H_];
    }

    /* compute norm = \int W(tau) dtau */
    const double norm = array_trapezoidal_integral(selection, tau_size, w_trapz);

    /* divide W by norm so that \int W(tau) dtau = 1 */
    for (int index_tau = 0; index_tau < tau_size; index_tau++) {
      selection[index_tau] /= norm;
    }
  }

  /* trivial case: dirac distribution */
  else {
    selection[0] = 1.;
  }
}

/**
 * Choose how to compute the transfer function of a type at a given (q, l):
 * zero (above l_max, neglected, or no overlap between the source and the
 * Bessel function), Limber approximation, or line-of-sight integral. For
 * the latter, also find the last sampled time contributing to the integral.
 *
 * @param ptw                       Input: workspace
 * @param index_q                   Input: index of wavenumber
 * @param index_md                  Input: index of mode
 * @param index_tt                  Input: index of type
 * @param index_l                   Input: index of multipole
 * @param q                         Input: wavenumber
 * @param ra_rec                    Input: angular diameter distance to recombination
 * @param q_max_bessel              Input: largest q at which the Bessel functions are tabulated
 * @param sampling                  Input: time sampling of the type
 * @param last_nonzero_source       Input: for each time, the last time at or before it with a nonzero source, or -1
 * @param use_full_limber           Input: whether we are on the full-Limber grid
 * @param index_tau_max_bessel      Input: last sampled time at which the Bessel function is not negligible, or -1 (see transfer_bessel_cut())
 * @param index_tau_max             Output: for line_of_sight, last contributing sampled time
 * @param active_parts              Output: the parts of the type that are not neglected, one bit each
 * @return the method
 */

TransferMethod TransferModule::transfer_select_method(struct transfer_workspace* ptw,
                                                      int index_q,
                                                      int index_md,
                                                      int index_tt,
                                                      int index_l,
                                                      double q,
                                                      double ra_rec,
                                                      double q_max_bessel,
                                                      const TransferTimeSampling& sampling,
                                                      const int* last_nonzero_source,
                                                      bool use_full_limber,
                                                      int index_tau_max_bessel,
                                                      int* index_tau_max,
                                                      unsigned* active_parts) {
  const TransferType& type = types_[index_md][index_tt];
  const double l           = static_cast<double>(l_[index_l]);

  *index_tau_max = -1;

  /** - zero above the l_max of the type, and in the full Limber scheme for types not computed there */
  if ((index_l >= l_size_tt_[index_md][index_tt]) || (use_full_limber && !type.full_limber)) {
    return TransferMethod::zero;
  }

  /** - neglect the transfer function when l is much smaller than k*tau0: beyond
      q = l/r_a(tau_rec) + delta_k(l) the source only meets the oscillating tail of the Bessel
      function. The margin grows with l (docs/superpowers/specs/2026-10-21-transfer-neglect-per-l-design.md) */
  *active_parts = 0;
  for (size_t index_part = 0; index_part < type.parts.size(); index_part++) {
    if (l >= (q - type.delta_k_neglect[index_part][index_l]) * ra_rec) {
      *active_parts |= 1U << index_part;
    }
  }
  if (*active_parts == 0) {
    return TransferMethod::zero;
  }

  /** - for K>0 (closed), transfer functions only defined for l<nu */
  if ((ptw->sgnK == 1) && (l_[index_l] >= static_cast<int>(q / sqrt(ptw->K) + 0.2))) {
    return TransferMethod::zero;
  }

  /** - in the full Limber scheme, always use the Limber approximation */
  if (use_full_limber) {
    return TransferMethod::limber;
  }

  /** - in curved space, hyperspherical Bessel functions are not computed above some l */
  if ((ptw->sgnK != 0) && (index_q < index_q_flat_approximation_) && (index_l >= ptw->HIS.l_size)) {
    return TransferMethod::zero;
  }

  if (ptr->transfer_verbose > 3) {
    printf("Compute transfer for l=%d type=%d\n", static_cast<int>(l), index_tt);
  }

  /** - Limber approximation above the largest q at which the Bessel functions are tabulated,
      above the largest q at which the time sampling resolves their oscillations (otherwise
      the line-of-sight integral aliases), and above the l threshold of the type */
  //TBC: in principle the Limber condition should be adapted to account for curvature effects
  if ((q > q_max_bessel) || (q > sampling.q_max_sampled) || (l >= type.l_limber)) {
    return TransferMethod::limber;
  }

  /** - otherwise, line-of-sight integral. If there is no overlap between the region in which
      bessels and sources are non-zero, return zero */
  if (index_tau_max_bessel < 0) {
    return TransferMethod::zero;
  }

  /** - the source function can vanish at large \f$ \tau \f$. Check if further points can be eliminated. */
  int index = last_nonzero_source[index_tau_max_bessel];

  /** - neglect late time CMB sources when l is above threshold */
  if (type.late_source_cut &&
      (l > ppr->transfer_neglect_late_source * thermodynamics_module_->angular_rescaling_)) {
    index = std::min(index, ptw->index_tau_cut);
  }
  if (index < 0) {
    return TransferMethod::zero;
  }

  *index_tau_max = index;
  return TransferMethod::line_of_sight;
}

/**
 * This routine computes the transfer functions \f$ \Delta_l^{X} (k) \f$
 * for a given type, multipole l and wavenumber k, by convolving the
 * transfer source with the radial function (Bessel function or a
 * combination of its derivatives) of the type.
 *
 * @param ptw                       Input: workspace, with the Bessel functions interpolated by transfer_bessel_interpolate()
 * @param index_l                   Input: index of multipole
 * @param k                         Input: wavenumber
 * @param radial_type               Input: type of radial function
 * @param sampling                  Input: time sampling of the transfer source
 * @param sources                   Input: transfer source
 * @param index_tau_max             Input: last sampled time contributing to the integral
 * @return the transfer function \f$ \Delta_l(k) \f$
 */

double TransferModule::transfer_integrate(struct transfer_workspace* ptw,
                                          int index_l,
                                          double k,
                                          radial_function_type radial_type,
                                          const TransferTimeSampling& sampling,
                                          const double* sources,
                                          int index_tau_max) {
  double* radial_function = ptw->radial_function.data();

  /** - Compute the radial function from the Bessel functions interpolated before: */
  transfer_radial_function(ptw, k, index_l, index_tau_max + 1, radial_function, radial_type);

  /** - Now we do most of the convolution integral.

      Past index_tau_max the integrand is zero, or so small that the weight of the last interval
      stands for it: half the interval times the last value. A triangle that ends at the Bessel cut
      rather than at the next time is not better, because the Bessel function is not linear there. */
  return array_weighted_convolution(sources,
                                    radial_function,
                                    index_tau_max + 1,
                                    sampling.w_tau.data());
}

/**
 * The line-of-sight integral of transfer_integrate() in flat space, summed over the parts of a
 * type, from their projection onto the Bessel table (BesselProjection). The projection is done at
 * the first multipole that needs it and serves all the others.
 *
 * @param ptw         Input/Output: workspace
 * @param index_l     Input: index of multipole
 * @param type        Input: transfer type
 * @param sampling    Input: time sampling of the transfer source
 * @param index_n     Input: index of the (initial condition, type) pair
 * @param x_min       Input: argument below which the Bessel function is negligible
 * @return the transfer function \f$ \Delta_l(k) \f$
 */

double TransferModule::transfer_project(struct transfer_workspace* ptw,
                                        int index_l,
                                        const TransferType& type,
                                        const TransferTimeSampling& sampling,
                                        int index_n,
                                        double x_min) {
  const HyperInterpStruct& table = *ptw->pBIS;
  const int early_size           = ptw->index_tau_cut + 1;
  const unsigned active_parts    = ptw->active_parts[index_n];
  /* project the parts that count here, each once per wavenumber */
  const int tau_size = static_cast<int>(sampling.tau0_minus_tau.size());
  const size_t first = static_cast<size_t>(index_n) << parts_max_;
  for (int index_part = 0; index_part < static_cast<int>(type.parts.size()); index_part++) {
    const unsigned part_bit = 1U << index_part;
    if ((active_parts & part_bit) == 0 || ptw->is_projected[first + part_bit]) {
      continue;
    }
    /* the source times the radial function, without the l-dependent factor that all parts of a
       type have in common, is a Phi + b Phi' + c Phi'' */
    const double* s         = transfer_source_of_part(ptw, index_n, index_part);
    const double* u         = ptw->cotKgen.data();
    std::vector<double>& a  = ptw->Phi;
    std::vector<double>& b  = ptw->dPhi;
    std::vector<double>& c  = ptw->d2Phi;
    const BesselNeeds needs = transfer_radial_function_needs(type.parts[index_part].radial_type);
    switch (type.parts[index_part].radial_type) {
      case SCALAR_TEMPERATURE_0:
        for (int i = 0; i < tau_size; i++) {
          a[i] = s[i];
        }
        break;
      case SCALAR_TEMPERATURE_1:
        for (int i = 0; i < tau_size; i++) {
          b[i] = s[i];
        }
        break;
      case SCALAR_TEMPERATURE_2:
        for (int i = 0; i < tau_size; i++) {
          a[i] = 0.5 * s[i];
          c[i] = 1.5 * s[i];
        }
        break;
      case SCALAR_POLARISATION_E:
      case TENSOR_TEMPERATURE_2:
        for (int i = 0; i < tau_size; i++) {
          a[i] = u[i] * u[i] * s[i];
        }
        break;
      case VECTOR_TEMPERATURE_1:
        for (int i = 0; i < tau_size; i++) {
          a[i] = sqrt(0.5) * u[i] * s[i];
        }
        break;
      case VECTOR_POLARISATION_B:
        for (int i = 0; i < tau_size; i++) {
          a[i] = u[i] * s[i];
        }
        break;
      case VECTOR_TEMPERATURE_2:
        for (int i = 0; i < tau_size; i++) {
          a[i] = -sqrt(1.5) * u[i] * u[i] * s[i];
          b[i] = sqrt(1.5) * u[i] * s[i];
        }
        break;
      case VECTOR_POLARISATION_E:
        for (int i = 0; i < tau_size; i++) {
          a[i] = u[i] * u[i] * s[i];
          b[i] = u[i] * s[i];
        }
        break;
      case TENSOR_POLARISATION_E:
        for (int i = 0; i < tau_size; i++) {
          a[i] = (2. * u[i] * u[i] - 1.) * s[i];
          b[i] = 4. * u[i] * s[i];
          c[i] = s[i];
        }
        break;
      case TENSOR_POLARISATION_B:
        for (int i = 0; i < tau_size; i++) {
          a[i] = 2. * u[i] * s[i];
          b[i] = s[i];
        }
        break;
      case NC_RSD:
        for (int i = 0; i < tau_size; i++) {
          c[i] = s[i];
        }
        break;
    }
    for (int time = 0; time < 2; time++) {
      const int start = (time == 0) ? 0 : early_size;
      ptw->projections[first + part_bit][time].Project(table,
                                                       ptw->bessel_nodes[time],
                                                       sampling.w_tau.data() + start,
                                                       needs.Phi ? a.data() + start : nullptr,
                                                       needs.dPhi ? b.data() + start : nullptr,
                                                       needs.d2Phi ? c.data() + start : nullptr);
    }
    ptw->is_projected[first + part_bit] = 1;
  }
  /* and add them up */
  const size_t index_projection = first + active_parts;
  if (!ptw->is_projected[index_projection]) {
    for (int time = 0; time < 2; time++) {
      BesselProjection& total = ptw->projections[index_projection][time];
      total.Clear(ptw->bessel_nodes[time]);
      for (size_t index_part = 0; index_part < type.parts.size(); index_part++) {
        if ((active_parts & (1U << index_part)) != 0) {
          total.Add(ptw->projections[first + (1U << index_part)][time]);
        }
      }
    }
    ptw->is_projected[index_projection] = 1;
  }

  const int first_node = std::max(0, static_cast<int>((x_min - table.x[0]) / table.delta_x));
  double sum           = ptw->projections[index_projection][0].Integrate(table,
                                                                         ptw->bessel_nodes[0],
                                                                         index_l,
                                                                         first_node);
  if (ptw->index_tau_max[index_n] >= early_size) {
    sum += ptw->projections[index_projection][1].Integrate(table,
                                                           ptw->bessel_nodes[1],
                                                           index_l,
                                                           first_node);
  }

  const double l = static_cast<double>(l_[index_l]);
  switch (type.parts[0].radial_type) {
    case SCALAR_POLARISATION_E:
    case TENSOR_TEMPERATURE_2:
      return sqrt(3.0 / 8.0 * (l + 2.0) * (l + 1.0) * l * (l - 1.0)) * sum;
    case VECTOR_TEMPERATURE_1:
    case VECTOR_TEMPERATURE_2:
      return sqrt(l * (l + 1)) * sum;
    case VECTOR_POLARISATION_E:
    case VECTOR_POLARISATION_B:
      return 0.5 * sqrt((l - 1.0) * (l + 2.0)) * sum;
    case TENSOR_POLARISATION_E:
      return 0.25 * sum;
    case TENSOR_POLARISATION_B:
      return 0.5 * sum;
    default:
      return sum;
  }
}

/**
 * Locate the Limber delta and the curvature factor that belongs to it.
 *
 * @param l     Input: multipole
 * @param q     Input: wavenumber
 * @param sgnK  Input: sign of the spatial curvature
 * @param K     Input: spatial curvature
 * @return the evaluation distance tau0-tau and the amplitude at that distance
 */
TransferModule::LimberPoint TransferModule::LimberDeltaPoint(double l,
                                                             double q,
                                                             int sgnK,
                                                             double K) {
  /* The Langer-corrected multipole, in every geometry: the delta of the Limber
     prescription sits at sin_K(chi_L) = L/q, and its weight carries
     cos_K(chi_L)^(-1/2) evaluated at that same L. Using the classical turning
     point sqrt(l(l+1)) in one geometry and l+1/2 in another made the lensing
     output discontinuous across Omega_k = 0 (issue #423). */
  const double L = l + 0.5;

  LimberPoint point{0., 1.};

  if (sgnK == 0) {
    point.tau0_minus_tau = L / q;
  }
  else if (sgnK == 1) {
    /* nu = q/sqrt(K) is an integer >= l+1 in a closed universe, so L/nu < 1
       and the near turning point always exists. */
    point.tau0_minus_tau = asin(L / q * sqrt(K)) / sqrt(K);
    point.amplitude      = pow(1. - K * L * L / q / q, -1. / 4.);
  }
  else if (sgnK == -1) {
    point.tau0_minus_tau = asinh(L / q * sqrt(-K)) / sqrt(-K);
    point.amplitude      = pow(1. - K * L * L / q / q, -1. / 4.);
  }

  return point;
}

/**
 * Does the source support reach past the equator of a closed universe?
 *
 * @param tau0_minus_tau_max Input: largest distance at which sources are held
 * @param sgnK               Input: sign of the spatial curvature
 * @param K                  Input: spatial curvature
 * @return whether the far turning point can fall inside the sources
 */
bool TransferModule::LimberSourceCrossesEquator(double tau0_minus_tau_max, int sgnK, double K) {
  if (sgnK != 1) {
    return false;
  }
  return tau0_minus_tau_max > 0.5 * _PI_ / sqrt(K);
}

/**
 * This routine computes the transfer functions \f$ \Delta_l^{X} (k) \f$)
 * for a given type, multipole l and wavenumber k, by using the Limber
 * approximation, i.e by evaluating the transfer source at a single value
 * of tau (the Bessel function being approximated as a Dirac distribution).
 *
 * @param ptw            Input: pointer to transfer workspace structure
 * @param l              Input: multipole
 * @param q              Input: wavenumber
 * @param radial_type    Input: type of radial (Bessel) functions to convolve with
 * @param tau0_minus_tau Input: time sampling of the transfer source
 * @param sources        Input: transfer source
 * @return the transfer function \f$ \Delta_l(k) \f$
 */

double TransferModule::transfer_limber(struct transfer_workspace* ptw,
                                       double l,
                                       double q,
                                       radial_function_type radial_type,
                                       const std::vector<double>& tau0_minus_tau,
                                       const double* sources) {
  /** Summary: */

  /* are these distances in the range of the time sampling? */
  auto out_of_range = [&](double nearest, double farthest) {
    return (farthest > tau0_minus_tau.front()) || (nearest < tau0_minus_tau.back());
  };

  /* interpolated source at a distance tau0-tau */
  auto source_at = [&](double distance) {
    return transfer_limber_interpolate(tau0_minus_tau, sources, distance);
  };

  if (radial_type == SCALAR_TEMPERATURE_0) {
    /** - get k, l and infer tau such that k(tau0-tau)=l+1/2;
        check that tau is in appropriate range */

    const LimberPoint limber = LimberDeltaPoint(l, q, ptw->sgnK, ptw->K);

    if (out_of_range(limber.tau0_minus_tau, limber.tau0_minus_tau)) {
      return 0.;
    }

    /** - get transfer = source * \f$ \sqrt{\pi/(2l+1)}/q \f$
        = source*[tau0-tau] * \f$ \sqrt{\pi/(2l+1)}/(l+1/2)\f$
    */

    const double IPhiFlat = sqrt(_PI_ / (2. * l)) * (1. - 0.25 / l + 1. / 32. / (l * l));
    const double transfer = IPhiFlat * source_at(limber.tau0_minus_tau);

    /* The two expressions are identical in flat space (amplitude is 1 and
       tau0_minus_tau * q is l + 1/2), but the first is spelled without the
       round trip so flat space stays bit-identical. */
    return (ptw->sgnK == 0) ? transfer / (l + 0.5)
                            : transfer * (limber.amplitude / (limber.tau0_minus_tau * q));
  }

  if (radial_type == SCALAR_TEMPERATURE_1) {
    if (out_of_range((l - 0.5) / q, (l + 1.5) / q)) {
      return 0.;
    }

    const double Sp = source_at((l + 1.5) / q);
    const double Sm = source_at((l - 0.5) / q);

    return -sqrt(_PI_ / (2. * l + 3.)) * Sp / (l + 1.5) * (l + 1.) / (2. * l + 1) +
           sqrt(_PI_ / (2. * l - 1.)) * Sm / (l - 0.5) * l / (2. * l + 1.);
  }

  if (radial_type == NC_RSD) {
    if (out_of_range((l - 1.5) / q, (l + 2.5) / q)) {
      return 0.;
    }

    const double Sp = source_at((l + 2.5) / q);
    const double Sm = source_at((l - 1.5) / q);
    const double S  = source_at((l + 0.5) / q);

    return sqrt(_PI_ / (2. * l + 5.)) * Sp / (l + 2.5) * l * (l + 2.) / (2. * l + 1.) /
               (2. * l + 3.) -
           sqrt(_PI_ / (2. * l + 1.)) * S / (l + 0.5) * l / (2. * l + 1.) *
               (l / (2. * l - 1.) + (l + 1.) / (2. * l + 3.)) +
           sqrt(_PI_ / (2. * l - 3.)) * Sm / (l - 1.5) * l * (l - 1.) / (2. * l + 1.) /
               (2. * l - 1.);
  }

  class_stop("Limber approximation has not been coded for the radial_type of index %d\n",
             radial_type);
}

double TransferModule::transfer_limber_interpolate(const std::vector<double>& tau0_minus_tau,
                                                   const double* sources,
                                                   double tau0_minus_tau_limber) {
  const int tau_size = static_cast<int>(tau0_minus_tau.size());

  /** - find  bracketing indices by bisection: the first index_tau with
      tau0_minus_tau[index_tau] <= tau0_minus_tau_limber (the times are in decreasing
      order). index_tau must be at least 1 (so that index_tau-1 is at least 0)
      and at most tau_size-2 (so that index_tau+1 is at most tau_size-1).
  */
  const auto begin    = tau0_minus_tau.begin();
  const auto bracket  = std::partition_point(begin + 1,
                                             begin + std::max(tau_size - 2, 1),
                                             [tau0_minus_tau_limber](double t) {
                                              return t > tau0_minus_tau_limber;
                                             });
  const int index_tau = static_cast<int>(bracket - begin);

  /** - interpolate by fitting a polynomial of order two. Note that we are not
      interpolating S, but the product S*(tau0-tau). Indeed this
      product is regular in tau=tau0, while S alone diverges for
      lensing. */

  /* When the last of the three points is the edge (tau0=tau), we have stored a zero for its source.
     But we can use in very good approximation the fact that S*(tau0-tau) is constant near tau=tau0,
     and take the product at the point before */
  const int index_product = (index_tau < tau_size - 2) ? index_tau + 1 : index_tau;
  return array_interpolate_parabola(tau0_minus_tau[index_tau - 1],
                                    tau0_minus_tau[index_tau],
                                    tau0_minus_tau[index_tau + 1],
                                    tau0_minus_tau_limber,
                                    sources[index_tau - 1] * tau0_minus_tau[index_tau - 1],
                                    sources[index_tau] * tau0_minus_tau[index_tau],
                                    sources[index_product] * tau0_minus_tau[index_product]);
}

/**
 * Which of the Bessel function \f$ \Phi_l \f$ and its first two derivatives
 * enter the radial function of a given type.
 *
 * @param radial_type Input: type of radial function
 * @return the needed functions
 */

TransferModule::BesselNeeds TransferModule::transfer_radial_function_needs(
    const TransferType& type) {
  BesselNeeds needs{false, false, false};
  for (const TransferPart& part : type.parts) {
    const BesselNeeds part_needs = transfer_radial_function_needs(part.radial_type);
    needs.Phi                    = needs.Phi || part_needs.Phi;
    needs.dPhi                   = needs.dPhi || part_needs.dPhi;
    needs.d2Phi                  = needs.d2Phi || part_needs.d2Phi;
  }
  return needs;
}

TransferModule::BesselNeeds TransferModule::transfer_radial_function_needs(
    radial_function_type radial_type) {
  switch (radial_type) {
    case SCALAR_TEMPERATURE_1:
      return {false, true, false};
    case SCALAR_TEMPERATURE_2:
      return {true, false, true};
    case VECTOR_TEMPERATURE_2:
    case VECTOR_POLARISATION_E:
    case TENSOR_POLARISATION_B:
      return {true, true, false};
    case TENSOR_POLARISATION_E:
      return {true, true, true};
    case NC_RSD:
      return {false, false, true};
    default:
      return {true, false, false};
  }
}

/**
 * Minimum value of \f$ (\tau_0-\tau) \f$ at which \f$ j_l(k[\tau_0-\tau]) \f$ is
 * known, given that \f$ j_l(x) \f$ is sampled above some finite value
 * \f$ x_{\min} \f$ (below which it can be approximated by zero).
 *
 * @param ptw      Input: workspace
 * @param index_q  Input: index of wavenumber
 * @param index_l  Input: index of multipole
 * @param k        Input: wavenumber
 * @return the minimum value of (tau0-tau); _HUGE_ where the hyperspherical Bessel functions are not computed
 */

double TransferModule::transfer_bessel_cut(struct transfer_workspace* ptw,
                                           int index_q,
                                           int index_l,
                                           double k) {
  const double l = static_cast<double>(l_[index_l]);

  if (ptw->sgnK == 0) {
    return ptw->pBIS->chi_at_phimin[index_l] / k; /* checked before that k != 0 */
  }

  if (index_q < index_q_flat_approximation_) {
    /* above HIS.l_size, transfer_select_method() returns zero anyway */
    if (index_l >= ptw->HIS.l_size) {
      return _HUGE_;
    }
    return ptw->HIS.chi_at_phimin[index_l] / sqrt(ptw->sgnK * ptw->K);
  }

  const double x_turning_point =
      (ptw->sgnK == 1) ? asin(sqrt(l * (l + 1.)) / q_[index_q] * sqrt(ptw->sgnK * ptw->K))
                       : asinh(sqrt(l * (l + 1.)) / q_[index_q] * sqrt(ptw->sgnK * ptw->K));
  return ptw->pBIS->chi_at_phimin[index_l] / sqrt(ptw->sgnK * ptw->K) * x_turning_point /
         sqrt(l * (l + 1.));
}

namespace {

/** Hermite interpolation of the needed functions only (Phi comes for free with d2Phi) */
template <int Order>
void InterpolateNeeded(const TransferModule::BesselNeeds& needs,
                       const HyperInterpStruct* pHIS,
                       int x_size,
                       int index_l,
                       const double* x,
                       double* Phi,
                       double* dPhi,
                       double* d2Phi) {
  auto interpolate = hyperspherical_Hermite_interpolation<Order, false, true, false>;
  if (needs.d2Phi) {
    interpolate = needs.dPhi ? hyperspherical_Hermite_interpolation<Order, true, true, true>
                             : hyperspherical_Hermite_interpolation<Order, true, false, true>;
  }
  else if (needs.Phi) {
    interpolate = needs.dPhi ? hyperspherical_Hermite_interpolation<Order, true, true, false>
                             : hyperspherical_Hermite_interpolation<Order, true, false, false>;
  }
  interpolate(pHIS, x_size, index_l, x, Phi, dPhi, d2Phi);
}

}  // namespace

/**
 * Interpolate the Bessel functions (hyperspherical Bessel functions in
 * non-flat space) and the requested derivatives at the first x_size radial
 * coordinates of the current time sampling (stored in the workspace by
 * transfer_radial_coordinates()), once for all the types and initial
 * conditions using this sampling. They are stored in the workspace in
 * reverse order (order of increasing argument), and combined into the
 * radial function of each type by transfer_radial_function().
 *
 * @param ptw         Input/Output: workspace
 * @param index_q     Input: index of wavenumber
 * @param index_l     Input: index of multipole
 * @param x_size      Input: number of times at which the functions are needed
 * @param needs       Input: which functions are needed
 */

void TransferModule::transfer_bessel_interpolate(
    struct transfer_workspace* ptw, int index_q, int index_l, int x_size, BesselNeeds needs) {
  const double* chi        = ptw->chi.data();
  double* chireverse       = ptw->chireverse.data();
  double* rescale_function = ptw->rescale_function.data();
  const double K           = ptw->K;
  const double l           = static_cast<double>(l_[index_l]);

  /* above index_q_flat_approximation_, the flat functions are rescaled */
  const bool rescale_flat       = (index_q >= index_q_flat_approximation_);
  const HyperInterpStruct* pHIS = rescale_flat ? ptw->pBIS : &(ptw->HIS);
  double nu                     = 0.;
  double chi_tp                 = 0.;
  double rescale_argument       = 1.;
  double rescale_amplitude      = 1.;
  if (rescale_flat) {
    nu     = q_[index_q] / sqrt(ptw->sgnK * K);
    chi_tp = (ptw->sgnK == 1) ? asin(sqrt(l * (l + 1.)) / nu) : asinh(sqrt(l * (l + 1.)) / nu);
    rescale_argument  = sqrt(l * (l + 1.)) / chi_tp;
    rescale_amplitude = pow(1. - K * l * (l + 1.) / q_[index_q] / q_[index_q], -1. / 12.);
  }

  ptw->bessel_size      = x_size;
  ptw->rescale_argument = rescale_argument;

  //Reverse chi
  for (int j = 0; j < x_size; j++) {
    chireverse[j] = chi[x_size - 1 - j] * rescale_argument;
    if (rescale_amplitude == 1.) {
      rescale_function[j] = 1.;
    }
    else {
      const double x = chireverse[j] / rescale_argument;
      if (ptw->sgnK == 1) {
        rescale_function[j] = std::min(rescale_amplitude *
                                           (1 + 0.34 * atan(l / nu) * (x - chi_tp) +
                                            2.00 * pow(atan(l / nu) * (x - chi_tp), 2)),
                                       ptw->chi_over_sin[x_size - 1 - j]);
      }
      else {
        rescale_function[j] = std::max(rescale_amplitude *
                                           (1 - 0.38 * atan(l / nu) * (x - chi_tp) +
                                            0.40 * pow(atan(l / nu) * (x - chi_tp), 2)),
                                       ptw->chi_over_sin[x_size - 1 - j]);
      }
    }
  }

  class_test((pHIS->x[pHIS->x_size - 1] < chireverse[x_size - 1]) && (ptw->sgnK != 1),
             "Bessels need to be interpolated at %e, outside the range in which they have been "
             "computed (<%e). Increase their x_max.",
             chireverse[x_size - 1],
             pHIS->x[pHIS->x_size - 1]);

  auto interpolate = rescale_flat ? InterpolateNeeded<4> : InterpolateNeeded<6>;
  interpolate(needs,
              pHIS,
              x_size,
              index_l,
              chireverse,
              ptw->Phi.data(),
              ptw->dPhi.data(),
              ptw->d2Phi.data());
}

/**
 * Compute the radial function (Bessel function or combination of its
 * derivatives) of a given type at the first x_size times of the current
 * time sampling, from the Bessel functions interpolated by
 * transfer_bessel_interpolate() for at least x_size times.
 *
 * @param ptw             Input: workspace (radial coordinates and Bessel functions)
 * @param k               Input: wavenumber
 * @param index_l         Input: index of multipole
 * @param x_size          Input: number of values
 * @param radial_function Output: radial function, in the order of the time sampling
 * @param radial_type     Input: type of radial function
 */

void TransferModule::transfer_radial_function(struct transfer_workspace* ptw,
                                              double k,
                                              int index_l,
                                              int x_size,
                                              double* radial_function,
                                              radial_function_type radial_type) {
  const double* cscKgen = ptw->cscKgen.data();
  const double* cotKgen = ptw->cotKgen.data();
  /* the Bessel functions are stored in reverse order: the value at index i of the time sampling is at n-i */
  const double* Phi              = ptw->Phi.data();
  const double* dPhi             = ptw->dPhi.data();
  const double* d2Phi            = ptw->d2Phi.data();
  const double* rescale_function = ptw->rescale_function.data();
  const int n                    = ptw->bessel_size - 1;
  const double rescale_argument  = ptw->rescale_argument;
  const double K                 = ptw->K;
  const double k2                = k * k;
  const double l                 = static_cast<double>(l_[index_l]);
  double factor;

  class_test(x_size > ptw->bessel_size,
             "radial function needed at %d times, but Bessel functions interpolated at only %d "
             "times",
             x_size,
             ptw->bessel_size);

  const double sqrt_absK_over_k = sqrt(ptw->sgnK * K) / k;
  const double absK_over_k2     = sqrt_absK_over_k * sqrt_absK_over_k;

  switch (radial_type) {
    case SCALAR_TEMPERATURE_0:
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = Phi[n - i] * rescale_function[n - i];
      }
      break;
    case SCALAR_TEMPERATURE_1:
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = sqrt_absK_over_k * dPhi[n - i] * rescale_argument *
                             rescale_function[n - i];
      }
      break;
    case SCALAR_TEMPERATURE_2:
      factor = 1.0 / (2.0 * sqrt(1.0 - 3.0 * K / k2));
      for (int i = 0; i < x_size; i++) {
        radial_function[i] =
            factor *
            (3 * absK_over_k2 * d2Phi[n - i] * rescale_argument * rescale_argument + Phi[n - i]) *
            rescale_function[n - i];
      }
      break;
    case SCALAR_POLARISATION_E:
      factor = sqrt(3.0 / 8.0 * (l + 2.0) * (l + 1.0) * l * (l - 1.0)) / sqrt(1.0 - 3.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] * cscKgen[i] * Phi[n - i] *
                             rescale_function[n - i];
      }
      break;
    case VECTOR_TEMPERATURE_1:
      factor = sqrt(0.5 * l * (l + 1)) / sqrt(1.0 + K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] * Phi[n - i] * rescale_function[n - i];
      }
      break;
    case VECTOR_TEMPERATURE_2:
      factor = sqrt(1.5 * l * (l + 1)) / sqrt(1.0 + K / k2) / sqrt(1.0 - 2.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] *
                             (sqrt_absK_over_k * dPhi[n - i] * rescale_argument -
                              cotKgen[i] * Phi[n - i]) *
                             rescale_function[n - i];
      }
      break;
    case VECTOR_POLARISATION_E:
      factor = 0.5 * sqrt((l - 1.0) * (l + 2.0)) / sqrt(1.0 + K / k2) / sqrt(1.0 - 2.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] *
                             (cotKgen[i] * Phi[n - i] +
                              sqrt_absK_over_k * dPhi[n - i] * rescale_argument) *
                             rescale_function[n - i];
      }
      break;
    case VECTOR_POLARISATION_B:
      factor = 0.5 * sqrt((l - 1.0) * (l + 2.0)) * sqrt(1.0 + 2.0 * K / k2) / sqrt(1.0 + K / k2) /
               sqrt(1.0 - 2.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] * Phi[n - i] * rescale_function[n - i];
      }
      break;
    case TENSOR_TEMPERATURE_2:
      factor = sqrt(3.0 / 8.0 * (l + 2.0) * (l + 1.0) * l * (l - 1.0)) / sqrt(1.0 + 2.0 * K / k2) /
               sqrt(1.0 - 1.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor * cscKgen[i] * cscKgen[i] * Phi[n - i] *
                             rescale_function[n - i];
      }
      break;
    case TENSOR_POLARISATION_E:
      factor = 0.25 / sqrt(1.0 + 2.0 * K / k2) / sqrt(1.0 - 1.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor *
                             (absK_over_k2 * d2Phi[n - i] * rescale_argument * rescale_argument +
                              4.0 * cotKgen[i] * sqrt_absK_over_k * dPhi[n - i] * rescale_argument -
                              (1.0 + 4 * K / k2 - 2.0 * cotKgen[i] * cotKgen[i]) * Phi[n - i]) *
                             rescale_function[n - i];
      }
      break;
    case TENSOR_POLARISATION_B:
      factor = 0.5 * sqrt(1.0 + 3.0 * K / k2) / sqrt(1.0 - 1.0 * K / k2) / sqrt(1.0 + 2.0 * K / k2);
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = factor *
                             (sqrt_absK_over_k * dPhi[n - i] * rescale_argument +
                              2.0 * cotKgen[i] * Phi[n - i]) *
                             rescale_function[n - i];
      }
      break;
    case NC_RSD:
      for (int i = 0; i < x_size; i++) {
        radial_function[i] = absK_over_k2 * d2Phi[n - i] * rescale_argument * rescale_argument *
                             rescale_function[n - i];
      }
      // Note: in previous line there was a missing factor absK_over_k2 until version 2.4.3. Credits Francesco Montanari.
      break;
  }
}

/* for reading the global selection function (ie the one multiplying the selection function of each
   bin), the evolution function, and splining the selection functions of selection=tabulated */

void TransferModule::transfer_global_selection_read() {
  /* for selection=tabulated, spline the selection function of each bin (read in the input module) */
  if (ppt->selection == tabulated) {
    selection_file_ddNdz_.assign(ptr->selection_file_dNdz.size(), {});
    for (auto [dNdz, ddNdz] : std::views::zip(ptr->selection_file_dNdz, selection_file_ddNdz_)) {
      ddNdz.resize(ptr->selection_file_z.size());
      array_spline_table_lines(ptr->selection_file_z.data(),
                               static_cast<int>(ptr->selection_file_z.size()),
                               dNdz.data(),
                               1,
                               ddNdz.data(),
                               _SPLINE_EST_DERIV_);
    }
  }

  if (ptr->has_nz_file) {
    ReadTwoColumns(ptr->nz_file_name, nz_z_, nz_nz_);
    nz_ddnz_.resize(nz_z_.size());

    /* Call spline interpolation: */
    array_spline_table_lines(nz_z_.data(),
                             static_cast<int>(nz_z_.size()),
                             nz_nz_.data(),
                             1,
                             nz_ddnz_.data(),
                             _SPLINE_EST_DERIV_);
  }

  if (ptr->has_nz_evo_file) {
    ReadTwoColumns(ptr->nz_evo_file_name, nz_evo_z_, nz_evo_nz_);
    const int size = static_cast<int>(nz_evo_z_.size());
    nz_evo_dlog_nz_.resize(size);
    nz_evo_dd_dlog_nz_.resize(size);

    /* infer dlog(dN/dz)/dz from dN/dz: a centred difference, one-sided at the ends */
    for (int row = 0; row < size; row++) {
      const int before     = std::max(row - 1, 0);
      const int after      = std::min(row + 1, size - 1);
      nz_evo_dlog_nz_[row] = (log(nz_evo_nz_[after]) - log(nz_evo_nz_[before])) /
                             (nz_evo_z_[after] - nz_evo_z_[before]);
    }

    /* Call spline interpolation: */
    array_spline_table_lines(nz_evo_z_.data(),
                             size,
                             nz_evo_dlog_nz_.data(),
                             1,
                             nz_evo_dd_dlog_nz_.data(),
                             _SPLINE_EST_DERIV_);
  }
}

void TransferModule::transfer_workspace_init(struct transfer_workspace* ptw,
                                             double K,
                                             int sgnK,
                                             double tau0_minus_tau_cut,
                                             const HyperInterpStruct* pBIS) {
  ptw->pBIS               = pBIS;
  ptw->K                  = K;
  ptw->sgnK               = sgnK;
  ptw->tau0_minus_tau_cut = tau0_minus_tau_cut;

  int ic_tp_max = 0;
  int ic_max    = 0;
  for (int index_md = 0; index_md < md_size_; index_md++) {
    ic_tp_max = std::max(ic_tp_max,
                         perturbations_module_->ic_size_[index_md] *
                             perturbations_module_->tp_size_[index_md]);
    ic_max    = std::max(ic_max, perturbations_module_->ic_size_[index_md]);
  }
  const int n_max = ic_max * tt_per_ts_max_;

  ptw->interpolated_sources.resize(ic_tp_max);
  ptw->is_interpolated.resize(ic_tp_max);
  ptw->sources.resize(static_cast<size_t>(n_max) * parts_max_ * tau_size_max_);
  ptw->method.resize(n_max);
  ptw->index_tau_max.resize(n_max);
  ptw->chi.resize(tau_size_max_);
  ptw->cscKgen.resize(tau_size_max_);
  ptw->cotKgen.resize(tau_size_max_);
  ptw->chi_over_sin.resize(tau_size_max_);
  ptw->Phi.resize(tau_size_max_);
  ptw->dPhi.resize(tau_size_max_);
  ptw->d2Phi.resize(tau_size_max_);
  ptw->chireverse.resize(tau_size_max_);
  ptw->rescale_function.resize(tau_size_max_);
  ptw->radial_function.resize(tau_size_max_);
  ptw->last_nonzero_source.resize(static_cast<size_t>(n_max) * tau_size_max_);
  ptw->active_parts.resize(n_max);
  ptw->projections.resize(static_cast<size_t>(n_max) << parts_max_);
  ptw->is_projected.resize(ptw->projections.size());
}

void TransferModule::transfer_update_HIS(struct transfer_workspace* ptw, int index_q, double tau0) {
  if ((ptw->sgnK == 0) || (index_q >= index_q_flat_approximation_)) {
    return;
  }

  const double sqrt_absK = sqrt(ptw->sgnK * ptw->K);
  double xmax            = sqrt_absK * tau0;
  double nu              = q_[index_q] / sqrt_absK;

  if (ptw->sgnK == 1) {
    xmax = std::min(xmax, _PI_ / 2.0 - ppr->hyper_x_min);  //We only need solution on [0;pi/2]

    const double new_nu = static_cast<int>(nu + 0.2);
    class_test(nu - new_nu > 1.e-6,
               "problem in q list definition in closed case for index_q=%d, nu=%e, nu-int(nu)=%e",
               index_q,
               nu,
               nu - new_nu);
    nu = new_nu;
  }

  const double sampling = (nu > ppr->hyper_nu_sampling_step) ? ppr->hyper_sampling_curved_high_nu
                                                             : ppr->hyper_sampling_curved_low_nu;

  /* find the highest value of l such that x_nonzero < xmax = sqrt(|K|) tau0. That will be l_max. */
  int l_size_max = l_size_max_;
  if (ptw->sgnK == 1) {
    l_size_max = static_cast<int>(std::ranges::lower_bound(l_, nu) - l_.begin());
  }

  if (ptw->sgnK == -1) {
    /* First try to find lmax using fast approximation, then use WKB approximation to eventually
       modify borders: */
    int index_l_left  = 0;
    int index_l_right = l_size_max - 1;
    for (auto get_xmin : {hyperspherical_get_xmin_from_approx, hyperspherical_get_xmin_from_Airy}) {
      transfer_get_lmax(get_xmin,
                        ptw->sgnK,
                        nu,
                        l_.data(),
                        l_size_max,
                        ppr->hyper_phi_min_abs,
                        xmax,
                        ppr->hyper_x_tol,
                        &index_l_left,
                        &index_l_right);
    }
    l_size_max = index_l_right + 1;
  }

  class_test(nu <= 0.,
             "nu=%e when index_q=%d, q=%e, K=%e, sqrt(|K|)=%e; instead nu should always be "
             "strictly positive",
             nu,
             index_q,
             q_[index_q],
             ptw->K,
             sqrt_absK);

  ptw->HIS = HyperInterpStruct(ptw->sgnK,
                               nu,
                               l_size_max,
                               l_.data(),
                               ppr->hyper_x_min,
                               xmax,
                               sampling,
                               l_[l_size_max - 1] + 1,
                               ppr->hyper_phi_min_abs);
}

void TransferModule::transfer_get_lmax(
    double (*get_xmin)(int sgnK, int l, double nu, double xtol, double phiminabs),
    int sgnK,
    double nu,
    int* lvec,
    int lsize,
    double phiminabs,
    double xmax,
    double xtol,
    int* index_l_left,
    int* index_l_right) {
  auto x_nonzero = [&](int index_l) { return get_xmin(sgnK, lvec[index_l], nu, xtol, phiminabs); };

  bool right_boundary_checked = false;
  if (x_nonzero(0) >= xmax) {
    //x at left boundary is already larger than xmax.
    *index_l_right = std::max(lsize - 1, 1);
    return;
  }
  if (x_nonzero(lsize - 1) < xmax) {
    //All Bessels are relevant
    *index_l_left = std::max(0, (lsize - 2));
    return;
  }
  /* Hunt for left boundary: */
  for (int multiplier = 1;; multiplier *= 5) {
    if (x_nonzero(*index_l_left) <= xmax) {
      //Boundary found
      break;
    }
    //We can use current index_l_left as index_l_right:
    *index_l_right         = *index_l_left;
    right_boundary_checked = true;

    //Update index_l_left:
    *index_l_left -= multiplier;
    if (*index_l_left <= 0) {
      *index_l_left = 0;
      break;
    }
  }
  /* If not found, hunt for right boundary: */
  if (!right_boundary_checked) {
    for (int multiplier = 1;; multiplier *= 5) {
      if (x_nonzero(*index_l_right) >= xmax) {
        //Boundary found
        break;
      }
      //We can use current index_l_right as index_l_left:
      *index_l_left = *index_l_right;

      //Update index_l_right:
      *index_l_right += multiplier;
      if (*index_l_right >= (lsize - 1)) {
        *index_l_right = lsize - 1;
        break;
      }
    }
  }
  /* binary search */
  if (*index_l_right - *index_l_left > 1) {
    *index_l_right = bisect_index(*index_l_left, *index_l_right, [&](int index_l) {
      return x_nonzero(index_l) >= xmax;
    });
    *index_l_left  = *index_l_right - 1;
  }
}

/**
 * Compute once for all the window function W(tau) of each type on its
 * time sampling:
 *
 * - 1 for CMB temperature and polarisation;
 * - the lensing kernel for the CMB lensing potential;
 * - for number count contributions local in a bin, the selection
 *   function combined with the corresponding prefactor (e.g. 1/aH);
 * - for galaxy lensing and number count contributions integrated along
 *   the line of sight (labeled lens, g4, g5 in the original CLASSgal
 *   paper), the selection function convolved with the corresponding
 *   kernel.
 *
 * Factors of k are added later, through (k/k_pivot)^k_power.
 *
 * @param tau_rec               Input: recombination time
 */

void TransferModule::transfer_precompute_windows(double tau_rec) {
  /* conformal time today */
  const double tau0 = background_module_->conformal_age_;

  /* for calling background_at_tau */
  int last_index;
  std::vector<double> pvecback(background_module_->bg_size_);

  for (int index_md = 0; index_md < md_size_; index_md++) {
    for (int index_tt = 0; index_tt < tt_size_[index_md]; index_tt++) {
      TransferType& type                        = types_[index_md][index_tt];
      const TransferTimeSampling& sampling      = samplings_[index_md][type.index_ts];
      const std::vector<double>& tau0_minus_tau = sampling.tau0_minus_tau;
      const int tau_size                        = static_cast<int>(tau0_minus_tau.size());
      const int bin                             = type.bin;
      const double mag_bias       = (bin >= 0) ? ptr->selection_magnification_bias[bin] : 0.;
      std::vector<double>& window = type.window;

      window.assign(tau_size, 1.);

      class_test_severe(bin < 0 && (type.window_type == TransferWindow::selection ||
                                    type.window_type == TransferWindow::integrated),
                        "transfer type %d has a redshift-bin window but no bin",
                        index_tt);

      switch (type.window_type) {
        /* CMB temperature and polarisation: no window */
        case TransferWindow::none:
          break;

        /* lensing source =  - W(tau) (phi(k,tau) + psi(k,tau)) Heaviside(tau-tau_rec)
           with
           psi,phi = metric perturbation in newtonian gauge (phi+psi = Phi_A-Phi_H of Bardeen)
           W = (tau-tau_rec)/(tau_0-tau)/(tau_0-tau_rec)
           H(x) = Heaviside
           (in tau = tau_0, set source = 0 to avoid division by zero;
           regulated anyway by Bessel). Possibly rescaled by hand by lcmb_rescale. */
        case TransferWindow::cmb_lensing:
          for (int index_tau = 0; index_tau < tau_size; index_tau++) {
            const double tau = tau0 - tau0_minus_tau[index_tau];
            double rescaling = 0.;
            if (index_tau < tau_size - 1) {
              rescaling = SinK(tau_rec - tau, pba->K) / SinK(tau0 - tau, pba->K) /
                          SinK(tau0 - tau_rec, pba->K);
              // Note: until 2.4.3 there was a bug here: the curvature effects had been omitted.
            }
            window[index_tau] = rescaling * ptr->lcmb_rescale;
          }
          break;

        /* number count contributions local in the bin */
        case TransferWindow::selection: {
          /* values of selection function at sampled values of tau */
          std::vector<double> selection(tau_size);
          transfer_selection_compute(selection.data(),
                                     tau0_minus_tau.data(),
                                     sampling.w_tau.data(),
                                     tau_size,
                                     pvecback.data(),
                                     tau0,
                                     bin);

          for (int index_tau = 0; index_tau < tau_size; index_tau++) {
            /* conformal time */
            const double tau = tau0 - tau0_minus_tau[index_tau];

            /* geometrical quantity */
            const double cotKgen_source = CotK(tau0_minus_tau[index_tau], pba->K);

            /* corresponding background quantities */
            background_module_->background_at_tau(tau,
                                                  pba->long_info,
                                                  pba->inter_normal,
                                                  &last_index,
                                                  pvecback.data());
            const double a       = pvecback[background_module_->index_bg_a_];
            const double H       = pvecback[background_module_->index_bg_H_];
            const double H_prime = pvecback[background_module_->index_bg_H_prime_];

            /* Source evolution, used by nCl doppler and nCl gravity terms */
            const bool needs_f_evo = (type.term == TransferTerm::nc_d0) ||
                                     (type.term == TransferTerm::nc_d1) ||
                                     (type.term == TransferTerm::nc_g2);
            const double f_evo = needs_f_evo ? transfer_f_evo(pvecback.data(), cotKgen_source) : 0.;
            /* Error in old CLASS 2.6.3 : Number count evolution did not respect curvature */

            double rescaling = 0.;
            switch (type.term) {
              /* matter density source =  [- (dz/dtau) W(z)] * delta_m(k,tau)
                 = W(tau) delta_m(k,tau)
                 with
                 delta_m = total matter perturbation (defined in gauge-independent way, see arXiv 1307.1459)
                 W(z) = redshift space selection function = dN/dz
                 W(tau) = same wrt conformal time = dN/dtau
                 (in tau = tau_0, set source = 0 to avoid division by zero;
                 regulated anyway by Bessel). */
              case TransferTerm::nc_density:
                rescaling = ptr->selection_bias[bin] * selection[index_tau];
                break;
              /* redshift space distortion source = - [- (dz/dtau) W(z)] * (k/H) * theta(k,tau) */
              case TransferTerm::nc_rsd:
                rescaling = selection[index_tau] / H / a;
                break;
              case TransferTerm::nc_d0:
                rescaling = (f_evo - 3.) * selection[index_tau] * H * a;
                break;
              case TransferTerm::nc_d1:
                rescaling = selection[index_tau] *
                            (1. + H_prime / a / H / H +
                             (2. - 5. * mag_bias)
                                 // /tau0_minus_tau[index_tau] // in flat space
                                 * cotKgen_source  // in general case
                                 / a / H +
                             5. * mag_bias - f_evo);
                break;
              case TransferTerm::nc_g1:
                rescaling = selection[index_tau];
                break;
              case TransferTerm::nc_g2:
                rescaling = -selection[index_tau] *
                            (3. + H_prime / a / H / H +
                             (2. - 5. * mag_bias)
                                 // /tau0_minus_tau[index_tau]  // in flat space
                                 * cotKgen_source  // in general case
                                 / a / H -
                             f_evo);
                break;
              case TransferTerm::nc_g3:
                rescaling = selection[index_tau] / a / H;
                break;
              default:
                break;
            }

            window[index_tau] = rescaling;
          }
          break;
        }

        /* galaxy lensing and number count contributions integrated along the line of sight */
        case TransferWindow::integrated: {
          /* time sampling of the source selection function: evenly spaced over the bin
             (just its centre for a Dirac selection function) */
          const int tau_sources_size = (ppt->selection == dirac)
                                           ? 1
                                           : static_cast<int>(ppr->selection_sampling);
          const std::vector<double> tau0_minus_tau_lensing_sources =
              (tau_sources_size == 1) ? std::vector<double>{tau0 - selection_tau_mean_[bin]}
                                      : EvenlySpacedTimes(tau0,
                                                          selection_tau_min_[bin],
                                                          selection_tau_max_[bin],
                                                          tau_sources_size);
          std::vector<double> w_trapz_lensing_sources(tau_sources_size);
          std::vector<double> selection(tau_sources_size);

          /* Compute trapezoidal weights for integration over tau */
          array_trapezoidal_mweights(tau0_minus_tau_lensing_sources.data(),
                                     tau_sources_size,
                                     w_trapz_lensing_sources.data());

          /* compute values of selection function at sampled values of tau */
          transfer_selection_compute(selection.data(),
                                     tau0_minus_tau_lensing_sources.data(),
                                     w_trapz_lensing_sources.data(),
                                     tau_sources_size,
                                     pvecback.data(),
                                     tau0,
                                     bin);

          /* loop over time and rescale */
          for (int index_tau = 0; index_tau < tau_size; index_tau++) {
            /* lensing source =  - W(tau) (phi(k,tau) + psi(k,tau)) Heaviside(tau-tau_rec)
               with
               psi,phi = metric perturbation in newtonian gauge (phi+psi = Phi_A-Phi_H of Bardeen)
               W = (tau-tau_rec)/(tau_0-tau)/(tau_0-tau_rec)
               H(x) = Heaviside
               (in tau = tau_0, set source = 0 to avoid division by zero;
               regulated anyway by Bessel).
            */
            double rescaling = 0.;

            if (index_tau < tau_size - 1) {
              for (int index_tau_sources = 0; index_tau_sources < tau_sources_size;
                   index_tau_sources++) {
                const double t0mt_source = tau0_minus_tau_lensing_sources[index_tau_sources];

                /* condition for excluding from the sum the sources located in z=zero */
                if ((t0mt_source > 0.) && (t0mt_source - tau0_minus_tau[index_tau] > 0.)) {
                  const double sel = selection[index_tau_sources];
                  const double w   = w_trapz_lensing_sources[index_tau_sources];

                  /* geometrical quantities */
                  const double cotKgen_source = CotK(t0mt_source, pba->K);
                  const double lensing_kernel =
                      SinK(tau0_minus_tau[index_tau] - t0mt_source, pba->K) /
                      SinK(tau0_minus_tau[index_tau], pba->K) / SinK(t0mt_source, pba->K);

                  switch (type.term) {
                    case TransferTerm::galaxy_lensing:
                      rescaling += lensing_kernel * sel * w;
                      break;
                    case TransferTerm::nc_lens:
                      rescaling -= (2. - 5. * mag_bias) / 2. * lensing_kernel * sel * w;
                      break;
                    case TransferTerm::nc_g4:
                      rescaling += (2. - 5. * mag_bias) * cotKgen_source * sel * w;
                      break;
                    case TransferTerm::nc_g5: {
                      /* background quantities and source evolution at time tau_lensing_source */
                      background_module_->background_at_tau(tau0 - t0mt_source,
                                                            pba->long_info,
                                                            pba->inter_normal,
                                                            &last_index,
                                                            pvecback.data());
                      const double f_evo   = transfer_f_evo(pvecback.data(), cotKgen_source);
                      const double a       = pvecback[background_module_->index_bg_a_];
                      const double H       = pvecback[background_module_->index_bg_H_];
                      const double H_prime = pvecback[background_module_->index_bg_H_prime_];
                      rescaling += (1. + H_prime / a / H / H +
                                    (2. - 5. * mag_bias) * cotKgen_source / a / H + 5. * mag_bias -
                                    f_evo) *
                                   sel * w;
                      break;
                    }
                    default:
                      break;
                  }
                }
              }
            }

            /* Finally store integrated result for later use */
            window[index_tau] = rescaling;
          }
          break;
        }
      }
    }
  }
}

/**
 * Source evolution of the number counts
 *
 * @param pvecback Input: background quantities at the time of the source
 * @param cotKgen  Input: cot_K of the distance to the source
 * @return the evolution factor, zero unless the evolution of the number density is given
 */

double TransferModule::transfer_f_evo(const double* pvecback, double cotKgen) const {
  if (!ptr->has_nz_evo_file && !ptr->has_nz_evo_analytic) {
    return 0.;
  }

  const double a       = pvecback[background_module_->index_bg_a_];
  const double H       = pvecback[background_module_->index_bg_H_];
  const double H_prime = pvecback[background_module_->index_bg_H_prime_];
  const double z       = 1. / a - 1.;

  double dln_dNdz_dz;
  if (ptr->has_nz_evo_file) {
    class_test((z < nz_evo_z_.front()) || (z > nz_evo_z_.back()),
               "Your input file for the selection function only covers the redshift range [%f : "
               "%f]. However, your input for the selection function requires z=%f",
               nz_evo_z_.front(),
               nz_evo_z_.back(),
               z);

    int last_index;
    array_interpolate_spline(nz_evo_z_.data(),
                             static_cast<int>(nz_evo_z_.size()),
                             nz_evo_dlog_nz_.data(),
                             nz_evo_dd_dlog_nz_.data(),
                             1,
                             z,
                             &last_index,
                             &dln_dNdz_dz,
                             1);
  }
  else {
    dln_dNdz_dz = transfer_dNdz_analytic(z).dln_dNdz_dz;
  }

  return 2. / H / a * cotKgen + H_prime / H / H / a - dln_dNdz_dz / a;
}
