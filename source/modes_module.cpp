/** @file modes_module.cpp The modes, the initial conditions and the wavenumbers of a run. */

#include "modes_module.h"

#include <algorithm>
#include <cmath>

#include "../species/idm_dr_idr_species.h"
#include "asymptotic_extrapolation.h"
#include "background_module.h"
#include "thermodynamics_module.h"

ModesModule::ModesModule(InputModulePtr input_module,
                         BackgroundModulePtr background_module,
                         ThermodynamicsModulePtr thermodynamics_module)
    : BaseModule(std::move(input_module)), background_module_(std::move(background_module)),
      thermodynamics_module_(std::move(thermodynamics_module)) {
  if (!ppt->has_perturbations) {
    return;
  }
  DefineIndices();
  ListWavenumbers();
}

void ModesModule::DefineIndices() {
  md_size_ = 0;
  class_define_index(index_md_scalars_, ppt->has_scalars, md_size_, 1);
  class_define_index(index_md_vectors_, ppt->has_vectors, md_size_, 1);
  class_define_index(index_md_tensors_, ppt->has_tensors, md_size_, 1);
  class_test(md_size_ == 0, "you should have at least one out of {scalars, vectors, tensors} !!!");

  ic_size_.resize(md_size_);

  if (ppt->has_scalars) {
    int index_ic = 0;
    class_define_index(index_ic_ad_, ppt->has_ad, index_ic, 1);
    class_define_index(index_ic_bi_, ppt->has_bi, index_ic, 1);
    class_define_index(index_ic_cdi_, ppt->has_cdi, index_ic, 1);
    class_define_index(index_ic_nid_, ppt->has_nid, index_ic, 1);
    class_define_index(index_ic_niv_, ppt->has_niv, index_ic, 1);
    ic_size_[index_md_scalars_] = index_ic;
    class_test(index_ic == 0,
               "you should have at least one adiabatic or isocurvature initial condition...} !!!");
  }

  /* vectors: 2410.03612 section 3 */
  if (ppt->has_vectors) {
    int index_ic = 0;
    class_define_index(index_ic_iso_v_, ppt->has_iso_v, index_ic, 1);
    class_define_index(index_ic_oct_v_, ppt->has_oct_v, index_ic, 1);
    ic_size_[index_md_vectors_] = index_ic;
  }

  if (ppt->has_tensors) {
    index_ic_ten_               = 0;
    ic_size_[index_md_tensors_] = 1;
  }
}

/**
 * Define the number of comoving wavenumbers using the information
 * passed in the precision structure.
 */

void ModesModule::ListWavenumbers() {
  /** Summary: */

  class_test(ppr->k_step_transition == 0., "stop to avoid division by zero");

  class_test(thermodynamics_module_->rs_rec_ == 0., "stop to avoid division by zero");

  /** - allocate arrays related to k list for each mode */

  k_size_cmb_.resize(md_size_);
  k_size_cl_.resize(md_size_);
  k_size_.resize(md_size_);
  k_.resize(md_size_);

  std::vector<double> k_max_cmb(md_size_, 0.0);
  std::vector<double> k_max_cl(md_size_, 0.0);

  /* running value of k */
  double k = 0.;

  /* comoving wavenumber corresponding to the sound horizon at recombination */
  const double k_rec = 2. * _PI_ / thermodynamics_module_->rs_rec_;

  /* The first value of k, with m = 0, 1, 2 for scalars, vectors and tensors.

     For K>0 the transfer functions are calculated for the integer values nu=3,4,5,... of
     nu=sqrt(k2+(1+m)K), but this module is free to choose any k: the transfer module interpolates
     to the k of integer nu. So the sampling is the same for K=0, K<0 and K>0, apart from k_min and
     the step size in its vicinity. */
  auto first_k = [&](int m) {
    if (pba->sgnK > 0) {
      /* K>0 (closed): start from q=sqrt(k2+(1+m)K) equal to 3sqrt(K), i.e. k=sqrt((8-m)K) */
      return sqrt((8. - m - 1.e-4) * pba->K);
    }
    if (pba->sgnK < 0) {
      /* K<0 (open)  : start close to sqrt(-K)
         (in transfer modules, for scalars, this will correspond to q close to zero;
         for vectors and tensors, this value is even smaller than the minimum necessary value) */
      return sqrt(-pba->K + pow(ppr->k_min_tau0 / background_module_->conformal_age_ /
                                    thermodynamics_module_->angular_rescaling_,
                                2));
    }
    /* K=0 (flat)  : start close to zero */
    return ppr->k_min_tau0 / background_module_->conformal_age_;
  };

  /* a wavelength on the last scattering surface seen today under an angle smaller than pi/lmax,
     i.e. k_max*[comoving.ang.diameter.distance] > l_max, and at least l_max + margin */
  auto k_max_for_cmb = [&](double l_max, double margin) {
    return std::max(ppr->k_max_tau0_over_l_max * l_max, l_max + margin) /
           background_module_->conformal_age_ / thermodynamics_module_->angular_rescaling_;
  };

  auto append_linear_k_values = [&](int index_md) {
    while (k < k_max_cmb[index_md]) {
      /* the linear step is not constant, it has a step-like shape,
         centered around the characteristic scale set by the sound
         horizon at recombination (associated to the comoving wavenumber
         k_rec) */

      double step = (ppr->k_step_super +
                     0.5 * (tanh((k - k_rec) / k_rec / ppr->k_step_transition) + 1.) *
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

      const double scale2 = pow(pba->H0, 2) + fabs(pba->K);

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

  auto append_logarithmic_k_values = [&](int index_md, double k_per_decade, double k_end) {
    while (k < k_end) {
      k *= pow(10.,
               1. / (k_per_decade + (ppr->k_per_decade_for_bao - k_per_decade) *
                                        (1. - tanh(pow((log(k) - log(ppr->k_bao_center * k_rec)) /
                                                           log(ppr->k_bao_width),
                                                       4)))));
      k_[index_md].push_back(k);
    }
  };

  /** - scalar modes */

  if (ppt->has_scalars) {
    const double k_min = first_k(0);

    /** - --> find k_max (as well as k_max_cmb[index_md_scalars_], k_max_cl[index_md_scalars_]) */

    k_max_cmb[index_md_scalars_] = k_min;
    k_max_cl[index_md_scalars_]  = k_min;
    double k_max                 = k_min;

    if (ppt->has_cls) {
      /* k_max follows the multipoles asked for, not the lensing margin above them: those only
         reach the lensed C_l's through the lensing convolution, and resolving them in k cost 7% of
         a lensed run at l_max_scalars = 3000 for no change in the C_l's. Below l_max ~ 3000 the
         transfer functions still carry power above k tau_0 = 1.8 l_max, so k_max tau_0 is at least
         l_max + k_max_tau0_above_l_max. (docs/superpowers/specs/2026-10-27-cmb-k-range-design.md) */
      const double l_max_asked     = ppt->l_scalar_max - ppt->l_scalar_max_lensing_margin;
      k_max_cmb[index_md_scalars_] = k_max_for_cmb(l_max_asked, ppr->k_max_tau0_above_l_max);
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
        const double tau1 = background_module_->background_tau_of_z(ppt->selection_mean[0]);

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

    /* first value */

    k = k_min;
    k_[index_md_scalars_].push_back(k);

    /* values until k_max_cmb[index_md_scalars_] */

    append_linear_k_values(index_md_scalars_);

    k_size_cmb_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());

    /* values until k_max_cl[index_md_scalars_] */

    append_logarithmic_k_values(index_md_scalars_,
                                ppr->k_per_decade_for_pk,
                                k_max_cl[index_md_scalars_]);

    k_size_cl_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());

    /* values until k_max, with more of them for the interacting idm-idr cases (relevant for large k
       and a_idm_dr) */

    double k_per_decade = ppr->k_per_decade_for_pk;
    if (const auto* p = all_species_.find("IDM_DR_IDR")) {
      const double nindex =
          static_cast<const IDM_DR_IDR_Species*>(p->get())->idm_dr().nindex_idm_dr();
      if (nindex >= 2) {
        k_per_decade *= ppr->idmdr_boost_k_per_decade_for_pk * nindex;
      }
    }
    append_logarithmic_k_values(index_md_scalars_, k_per_decade, k_max);

    k_size_[index_md_scalars_] = static_cast<int>(k_[index_md_scalars_].size());
  }

  /** - vector and tensor modes: only the k needed for the CMB. As for the scalars, k_max tau_0 is at
      least l_max + a margin: the Bessel tail above l carries power, for tensors up to the cut of the
      B transfer function since the gravitational-wave source is not damped
      (docs/superpowers/specs/2026-11-27-tensor-vector-k-range-design.md) */

  auto add_cmb_only_mode = [&](int index_md, int m, double l_max, double margin) {
    k                   = first_k(m);
    k_max_cmb[index_md] = ppt->has_cls ? k_max_for_cmb(l_max, margin) : k;
    k_max_cl[index_md]  = k_max_cmb[index_md];

    class_test(k_max_cmb[index_md] < k, "buggy definition of k_min and/or k_max");

    k_[index_md].push_back(k);
    append_linear_k_values(index_md);

    k_size_[index_md]     = static_cast<int>(k_[index_md].size());
    k_size_cmb_[index_md] = k_size_[index_md];
    k_size_cl_[index_md]  = k_size_[index_md];
  };

  if (ppt->has_vectors) {
    add_cmb_only_mode(index_md_vectors_, 1, ppt->l_vector_max, ppr->k_max_tau0_above_l_max_vectors);
  }

  if (ppt->has_tensors) {
    add_cmb_only_mode(index_md_tensors_, 2, ppt->l_tensor_max, ppr->k_max_tau0_above_l_max_tensors);
  }

  /* The first index past k_max_cl and k_max_cmb, once modes have been added to a list. The two min
     statements are here because in a normal run, the cl and cmb arrays contain a single k value larger
     than their respective k_max. We are mimicking this behavior. */
  auto recount = [&](int index_md) {
    const auto& list = k_[index_md];
    const int k_size = static_cast<int>(list.size());
    auto size_up_to  = [&](double k_limit) {
      const auto end = std::ranges::upper_bound(list, k_limit);
      return std::min(static_cast<int>(std::distance(list.begin(), end)) + 1, k_size);
    };
    k_size_[index_md]     = k_size;
    k_size_cl_[index_md]  = size_up_to(k_max_cl[index_md]);
    k_size_cmb_[index_md] = size_up_to(k_max_cmb[index_md]);
  };

  /** - an oscillating field may have a resonance too narrow for this grid: one mode is placed on it,
      if it lies among the modes of the run. A mode closer to it than a quarter of their spacing moves
      there, unless it is the first or the last; otherwise one is added. So no two modes are close
      enough to turn the integrator's noise into a slope of the splines in k. */

  if (ppt->has_scalars) {
    std::vector<double>& list = k_[index_md_scalars_];
    for (const auto& sp : all_species_) {
      const double k_resonance = sp->ResonantWavenumber();
      if (k_resonance <= list.front() || k_resonance >= list.back()) {
        continue;
      }
      const auto above     = std::ranges::upper_bound(list, k_resonance);
      const auto below     = above - 1;
      const double quarter = 0.25 * (*above - *below);
      if (k_resonance - *below < quarter) {
        if (below != list.begin()) {
          *below = k_resonance;
        }
      }
      else if (*above - k_resonance < quarter) {
        if (above != list.end() - 1) {
          *above = k_resonance;
        }
      }
      else {
        list.insert(above, k_resonance);
      }
      recount(index_md_scalars_);
    }
  }

  /** - If user asked for k_output_values, add those to all k lists: */
  if (ppt->k_output_values_num > 0) {
    /* Allocate storage */
    index_k_output_values_.resize(md_size_ * ppt->k_output_values_num);

    /** - --> Insert k_output_values into each sorted k list and remember their indices. */
    for (int index_mode = 0; index_mode < md_size_; index_mode++) {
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
      recount(index_mode);
    }
  }

  /** - finally, find the global k_min and k_max for the ensemble of all modes (scalars, vectors, tensors) */

  k_min_ = _HUGE_;
  k_max_ = 0.;
  for (const auto& k_list : k_) {
    k_min_ = std::min(k_min_, k_list.front());
    k_max_ = std::max(k_max_, k_list.back());
  }
}
