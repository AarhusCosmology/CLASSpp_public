/** @file primordial_module.cpp
 * Computes primordial spectra for the lifetime of a PrimordialModule instance.
 */

#include "primordial_module.h"

#include <algorithm>
#include <cmath>
#include <utility>

#include "evolver_options.h"
#include "thread_pool.h"

#ifdef _WIN32
#define popen(a, b) _popen(a, b)
#define pclose(a) _pclose(a)
#endif

namespace {
/* Read one line (including any trailing '\n') from a FILE* into `line`.
 * Returns false only at end-of-stream with nothing read.
 *
 * The external-spectrum reader below consumes a popen() pipe, which yields a
 * FILE* that cannot be wrapped in a std::ifstream. POSIX getline() would do the
 * job but is unavailable in the MSVC runtime, so we read portably with fgetc. */
bool read_line(FILE* file, std::string& line) {
  line.clear();

  int ch;
  while ((ch = fgetc(file)) != EOF) {
    line.push_back(static_cast<char>(ch));
    if (ch == '\n') {
      return true;
    }
  }

  return !line.empty();
}
}  // namespace

PrimordialModule::PrimordialModule(InputModulePtr input_module,
                                   PerturbationsModulePtr perturbation_module)
    : BaseModule(std::move(input_module)), perturbations_module_(std::move(perturbation_module)) {
  primordial_init();
}

PrimordialModule::~PrimordialModule() = default;

/**
 * Primordial spectra for arbitrary argument and for all initial conditions.
 *
 * This routine evaluates the primordial spectrum at a given value of k by
 * interpolating in the pre-computed table.
 *
 * When k is not in the pre-computed range but the spectrum can be found
 * analytically, it finds it. Otherwise returns an error.
 *
 * Can be called in two modes; linear or logarithmic:
 *
 * - linear: takes k, returns P(k)
 *
 * - logarithmic: takes ln(k), return ln(P(k))
 *
 * One little subtlety: in case of several correlated initial conditions,
 * the cross-correlation spectrum can be negative. Then, in logarithmic mode,
 * the non-diagonal elements contain the cross-correlation angle \f$ P_{12}/\sqrt{P_{11} P_{22}}\f$
 * (from -1 to 1) instead of \f$\ln{P_{12}}\f$
 *
 * This function can be called from whatever module at whatever time,
 * valid for the lifetime of the module instance.
 *
 * @param index_md   Input: index of mode (scalar, tensor, ...)
 * @param mode       Input: linear or logarithmic
 * @param input      Input: wavenumber in 1/Mpc (linear mode) or its logarithm (logarithmic mode)
 * @param output     Output: for each pair of initial conditions, primordial spectra P(k) in \f$Mpc^3\f$ (linear mode), or their logarithms and cross-correlation angles (logarithmic mode)
 */

void PrimordialModule::primordial_spectrum_at_k(
    int index_md,
    enum linear_or_logarithmic mode,
    double input,
    double* output /* array with argument output[index_ic1_ic2] (must be already allocated) */
) const {
  /** Summary: */

  /** - define local variables */

  int index_ic1;
  int index_ic2;
  int index_ic1_ic2;
  double lnk;
  int last_index;

  /** - infer ln(k) from input. In linear mode, reject negative value of input k value. */

  if (mode == linear) {
    class_test(input <= 0., "k = %e", input);
    lnk = log(input);
  }
  else {
    lnk = input;
  }

  /** - if ln(k) is not in the interpolation range, return an error, unless
      we are in the case of a analytic spectrum, for which a direct computation is possible */

  if ((lnk > lnk_[lnk_size_ - 1]) || (lnk < lnk_[0])) {
    class_test(ppm->primordial_spec_type != analytic_Pk,
               "k=%e out of range [%e : %e]",
               exp(lnk),
               exp(lnk_[0]),
               exp(lnk_[lnk_size_ - 1]));

    /* direct computation */

    for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
      for (index_ic2 = index_ic1; index_ic2 < ic_size_[index_md]; index_ic2++) {
        index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);

        if (is_non_zero_[index_md][index_ic1_ic2]) {
          primordial_analytic_spectrum(index_md, index_ic1_ic2, exp(lnk), &(output[index_ic1_ic2]));
        }
        else {
          output[index_ic1_ic2] = 0.;
        }
      }
    }

    /* if mode==linear, output is already in the correct format. Otherwise, apply necessary transformation. */

    if (mode == logarithmic) {
      /* the correlations first: they need the auto-spectra, not their logarithms */
      for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
        for (index_ic2 = index_ic1 + 1; index_ic2 < ic_size_[index_md]; index_ic2++) {
          index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);
          if (is_non_zero_[index_md][index_ic1_ic2]) {
            output[index_ic1_ic2] /= sqrt(
                output[index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md])] *
                output[index_symmetric_matrix(index_ic2, index_ic2, ic_size_[index_md])]);
          }
        }
      }
      for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
        index_ic1_ic2         = index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md]);
        output[index_ic1_ic2] = log(output[index_ic1_ic2]);
      }
    }
  }

  /** - otherwise, interpolate in the pre-computed table */

  else {
    array_interpolate_spline(lnk_.data(),
                             lnk_size_,
                             lnpk_[index_md].data(),
                             ddlnpk_[index_md].data(),
                             ic_ic_size_[index_md],
                             lnk,
                             &last_index,
                             output,
                             ic_ic_size_[index_md]);

    /* if mode==logarithmic, output is already in the correct format. Otherwise, apply necessary transformation. */

    if (mode == linear) {
      for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
        index_ic1_ic2         = index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md]);
        output[index_ic1_ic2] = exp(output[index_ic1_ic2]);
      }
      for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
        for (index_ic2 = index_ic1 + 1; index_ic2 < ic_size_[index_md]; index_ic2++) {
          index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);
          if (is_non_zero_[index_md][index_ic1_ic2]) {
            output[index_ic1_ic2] *= sqrt(
                output[index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md])] *
                output[index_symmetric_matrix(index_ic2, index_ic2, ic_size_[index_md])]);
          }
          else {
            output[index_ic1_ic2] = 0.;
          }
        }
      }
    }
  }
}

/**
 * This routine initializes the primordial structure (in particular, it computes table of primordial spectrum values)
 */

void PrimordialModule::primordial_init() {
  /** Summary: */

  /** - define local variables */

  double k;
  double k_min;
  double k_max;
  int index_ic1_ic2;
  double pk;
  double pk1;
  double pk2;

  /** - check that we really need to compute the primordial spectra */

  if (!ppt->has_perturbations) {
    lnk_size_ = 0;
    if (ppm->primordial_verbose > 0) {
      printf("No perturbations requested. Primordial module skipped.\n");
    }
    return;
  }
  if (ppm->primordial_verbose > 0) {
    printf("Computing primordial spectra");
  }

  A_s_     = ppm->A_s;
  n_s_     = ppm->n_s;
  alpha_s_ = ppm->alpha_s;
  r_       = ppm->r;
  n_t_     = ppm->n_t;
  alpha_t_ = ppm->alpha_t;

  /** - get kmin and kmax from perturbation structure. Test that they make sense. */

  k_min = perturbations_module_->k_min_; /* first value, inferred from perturbations structure */
  k_max = perturbations_module_->k_max_; /* last value, inferred from perturbations structure */
  /* the CMB lensing source is continued past the last mode, and the spectra integrate it there */
  k_max = std::max(k_max, ppt->k_max_lensing_extrapolated);

  class_test(k_min <= 0., "k_min negative or null: stop to avoid segmentation fault");

  class_test(k_max <= 0., "k_max negative or null: stop to avoid segmentation fault");

  class_test(ppm->k_pivot <= 0., "k_pivot negative or null: stop to avoid segmentation fault");

  class_test(ppr->k_per_decade_primordial <= 1.,
             "k_per_decade_primordial = %e: you ask for such a sparse sampling of the primordial "
             "spectrum that this is probably a mistake",
             ppr->k_per_decade_primordial);

  /** - allocate and fill values of \f$ \ln{k}\f$'s */

  primordial_get_lnk_list(k_min, k_max, ppr->k_per_decade_primordial);

  /** - define indices and allocate tables in primordial structure */

  primordial_indices();

  /** - deal with case of analytic primordial spectra (with amplitudes, tilts, runnings, etc.) */

  if (ppm->primordial_spec_type == analytic_Pk) {
    if (ppm->primordial_verbose > 0) {
      printf(" (analytic spectrum)\n");
    }

    primordial_analytic_spectrum_init();

    for (int index_k = 0; index_k < lnk_size_; index_k++) {
      k = exp(lnk_[index_k]);

      for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
        for (int index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
          for (int index_ic2 = index_ic1; index_ic2 < ic_size_[index_md]; index_ic2++) {
            index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);

            if (is_non_zero_[index_md][index_ic1_ic2]) {
              primordial_analytic_spectrum(index_md, index_ic1_ic2, k, &pk);

              if (index_ic1 == index_ic2) {
                /* diagonal coefficients: ln[P(k)] */

                lnpk_[index_md][index_k * ic_ic_size_[index_md] + index_ic1_ic2] = log(pk);
              }
              else {
                /* non-diagonal coefficients: cosDelta(k) = P(k)_12/sqrt[P(k)_1 P(k)_2] */

                primordial_analytic_spectrum(index_md,
                                             index_symmetric_matrix(index_ic1,
                                                                    index_ic1,
                                                                    ic_size_[index_md]),
                                             k,
                                             &pk1);

                primordial_analytic_spectrum(index_md,
                                             index_symmetric_matrix(index_ic2,
                                                                    index_ic2,
                                                                    ic_size_[index_md]),
                                             k,
                                             &pk2);

                /* enforce a definite positive correlation matrix */

                if (pk > sqrt(pk1 * pk2)) {
                  lnpk_[index_md][index_k * ic_ic_size_[index_md] + index_ic1_ic2] = 1.;
                }
                else if (pk < -sqrt(pk1 * pk2)) {
                  lnpk_[index_md][index_k * ic_ic_size_[index_md] + index_ic1_ic2] = -1.;
                }
                else {
                  lnpk_[index_md][index_k * ic_ic_size_[index_md] + index_ic1_ic2] = pk / sqrt(pk1 *
                                                                                               pk2);
                }
              }
            }
            else {
              /* non-diagonal coefficients when ic's are uncorrelated */

              lnpk_[index_md][index_k * ic_ic_size_[index_md] + index_ic1_ic2] = 0.;
            }
          }
        }
      }
    }
  }

  /** - deal with case of inflation with given \f$V(\phi)\f$ or \f$H(\phi)\f$ */

  else if ((ppm->primordial_spec_type == inflation_V) ||
           (ppm->primordial_spec_type == inflation_H) ||
           (ppm->primordial_spec_type == inflation_V_end)) {
    if (ppm->primordial_verbose > 0) {
      printf(" (simulating inflation)\n");
    }

    primordial_inflation_solve_inflation();
  }

  /** - deal with the case of external calculation of \f$ P_k \f$*/

  else if (ppm->primordial_spec_type == external_Pk) {
    class_test(!ppt->has_scalars,
               "external Pk module cannot work if you do not ask for scalar modes");

    class_test(ppt->has_vectors, "external Pk module cannot work if you ask for vector modes");

    class_test(ppt->has_bi || ppt->has_cdi || ppt->has_nid || ppt->has_niv,
               "external Pk module cannot work if you ask for isocurvature modes (but that could "
               "be implemented easily in the future!)");

    if (ppm->primordial_verbose > 0) {
      printf(" (Pk calculated externally)\n");
    }

    primordial_external_spectrum_init();
  }

  else {
    class_test(0 == 0, "primordial spectrum type not recognized");
  }

  /** - compute second derivative of each \f$ \ln{P_k} \f$ versus lnk with spline, in view of interpolation */

  for (int index_md = 0; index_md < md_size_; index_md++) {
    array_spline_table_lines(lnk_.data(),
                             lnk_size_,
                             lnpk_[index_md].data(),
                             ic_ic_size_[index_md],
                             ddlnpk_[index_md].data(),
                             _SPLINE_EST_DERIV_);
  }

  /** - derive spectral parameters from numerically computed spectra
      (not used by the rest of the code, but useful to keep in memory for several types of investigation) */

  if (ppm->primordial_spec_type != analytic_Pk) {
    double dlnk = log(10.) / ppr->k_per_decade_primordial;
    /* ln P(k) of a mode, n steps dlnk away from the pivot scale */
    auto lnpk_at_step = [this, dlnk](int index_md, double n) {
      double lnpk;
      primordial_spectrum_at_k(index_md, logarithmic, log(ppm->k_pivot) + n * dlnk, &lnpk);
      return lnpk;
    };

    if (ppt->has_scalars) {
      const int index_md           = perturbations_module_->index_md_scalars_;
      const double lnpk_pivot      = lnpk_at_step(index_md, 0.);
      const double lnpk_plus       = lnpk_at_step(index_md, 1.);
      const double lnpk_minus      = lnpk_at_step(index_md, -1.);
      const double lnpk_plusplus   = lnpk_at_step(index_md, 2.);
      const double lnpk_minusminus = lnpk_at_step(index_md, -2.);

      A_s_     = exp(lnpk_pivot);
      n_s_     = (lnpk_plus - lnpk_minus) / (2. * dlnk) + 1.;
      alpha_s_ = (lnpk_plus - 2. * lnpk_pivot + lnpk_minus) / pow(dlnk, 2);

      /** - expression for alpha_s comes from:

          `ns_2 = (lnpk_plus-lnpk_pivot)/(dlnk)+1`

          `ns_1 = (lnpk_pivot-lnpk_minus)/(dlnk)+1`

          `alpha_s = dns/dlnk = (ns_2-ns_1)/dlnk = (lnpk_plus-lnpk_pivot-lnpk_pivot+lnpk_minus)/(dlnk)/(dlnk)`

      **/

      /** - expression for beta_s:

          `beta_s_ = (alpha_plus - alpha_minus)/dlnk = (lnpk_plusplus - 2.*lnpk_plus + lnpk_pivot -
          (lnpk_pivot-2.*lnpk_minus+lnpk_minusminus)/pow(dlnk,3)`
      **/

      /* Simplification of the beta_s expression: */

      beta_s_ = (lnpk_plusplus - 2. * lnpk_plus + 2. * lnpk_minus - lnpk_minusminus) / pow(dlnk, 3);

      if (ppm->primordial_verbose > 0) {
        printf(" -> A_s=%g  n_s=%g  alpha_s=%g\n", A_s_, n_s_, alpha_s_);
      }
    }

    if (ppt->has_tensors) {
      const int index_md      = perturbations_module_->index_md_tensors_;
      const double lnpk_pivot = lnpk_at_step(index_md, 0.);
      const double lnpk_plus  = lnpk_at_step(index_md, 1.);
      const double lnpk_minus = lnpk_at_step(index_md, -1.);

      r_       = exp(lnpk_pivot) / A_s_;
      n_t_     = (lnpk_plus - lnpk_minus) / (2. * dlnk);
      alpha_t_ = (lnpk_plus - 2. * lnpk_pivot + lnpk_minus) / pow(dlnk, 2);

      if (ppm->primordial_verbose > 0) {
        printf(" -> r=%g  n_t=%g  alpha_t=%g\n", r_, n_t_, alpha_t_);
      }
    }
  }
}

/**
 * This routine defines indices and allocates tables in the primordial structure
 */

void PrimordialModule::primordial_indices() {
  md_size_ = perturbations_module_->md_size_;

  lnpk_.resize(perturbations_module_->md_size_);

  ddlnpk_.resize(perturbations_module_->md_size_);

  ic_size_.resize(perturbations_module_->md_size_);

  ic_ic_size_.resize(perturbations_module_->md_size_);

  is_non_zero_.resize(md_size_);

  for (int index_md = 0; index_md < perturbations_module_->md_size_; index_md++) {
    ic_size_[index_md] = perturbations_module_->ic_size_[index_md];

    ic_ic_size_[index_md] = (ic_size_[index_md] * (ic_size_[index_md] + 1)) / 2;

    lnpk_[index_md].resize(lnk_size_ * ic_ic_size_[index_md]);

    ddlnpk_[index_md].resize(lnk_size_ * ic_ic_size_[index_md]);

    is_non_zero_[index_md].resize(ic_ic_size_[index_md]);
  }
}

/**
 * This routine allocates and fills the list of wavenumbers k
 *
 *
 * @param kmin Input: first value
 * @param kmax Input: last value that we should encompass
 * @param k_per_decade Input: number of k per decade
 */

void PrimordialModule::primordial_get_lnk_list(double kmin, double kmax, double k_per_decade) {
  class_test((kmin <= 0.) || (kmax <= kmin), "inconsistent values of kmin=%e, kmax=%e", kmin, kmax);

  lnk_size_ = static_cast<int>(log(kmax / kmin) / log(10.) * k_per_decade) + 2;

  lnk_.resize(lnk_size_);

  for (int i = 0; i < lnk_size_; i++) {
    lnk_[i] = log(kmin) + i * log(10.) / k_per_decade;
  }
}

/**
 * This routine interprets and stores in a condensed form the input parameters
 * in the case of a simple analytic spectra with amplitudes, tilts, runnings,
 * in such way that later on, the spectrum can be obtained by a quick call to
 * the routine primordial_analytic_spectrum(()
 */

void PrimordialModule::primordial_analytic_spectrum_init() {
  int index_md;
  int index_ic1;
  int index_ic2;
  int index_ic1_ic2;
  int index_ic1_ic1;
  int index_ic2_ic2;
  double one_amplitude   = 0.;
  double one_tilt        = 0.;
  double one_running     = 0.;
  double one_correlation = 0.;

  /* the correlated pairs of scalar initial conditions, always index_ic1 < index_ic2; absent ones
     have index -1 */
  struct IcPair {
    int index_ic1;
    int index_ic2;
    double correlation;
    double tilt;
    double running;
  };
  const PerturbationsModule& ppert = *perturbations_module_;
  const IcPair ic_pairs[] =
      {{ppert.index_ic_ad_, ppert.index_ic_bi_, ppm->c_ad_bi, ppm->n_ad_bi, ppm->alpha_ad_bi},
       {ppert.index_ic_ad_, ppert.index_ic_cdi_, ppm->c_ad_cdi, ppm->n_ad_cdi, ppm->alpha_ad_cdi},
       {ppert.index_ic_ad_, ppert.index_ic_nid_, ppm->c_ad_nid, ppm->n_ad_nid, ppm->alpha_ad_nid},
       {ppert.index_ic_ad_, ppert.index_ic_niv_, ppm->c_ad_niv, ppm->n_ad_niv, ppm->alpha_ad_niv},
       {ppert.index_ic_bi_, ppert.index_ic_cdi_, ppm->c_bi_cdi, ppm->n_bi_cdi, ppm->alpha_bi_cdi},
       {ppert.index_ic_bi_, ppert.index_ic_nid_, ppm->c_bi_nid, ppm->n_bi_nid, ppm->alpha_bi_nid},
       {ppert.index_ic_bi_, ppert.index_ic_niv_, ppm->c_bi_niv, ppm->n_bi_niv, ppm->alpha_bi_niv},
       {ppert.index_ic_cdi_,
        ppert.index_ic_nid_,
        ppm->c_cdi_nid,
        ppm->n_cdi_nid,
        ppm->alpha_cdi_nid},
       {ppert.index_ic_cdi_,
        ppert.index_ic_niv_,
        ppm->c_cdi_niv,
        ppm->n_cdi_niv,
        ppm->alpha_cdi_niv},
       {ppert.index_ic_nid_,
        ppert.index_ic_niv_,
        ppm->c_nid_niv,
        ppm->n_nid_niv,
        ppm->alpha_nid_niv}};

  amplitude_.resize(md_size_);

  tilt_.resize(md_size_);

  running_.resize(md_size_);

  for (index_md = 0; index_md < md_size_; index_md++) {
    amplitude_[index_md].resize(ic_ic_size_[index_md]);

    tilt_[index_md].resize(ic_ic_size_[index_md]);

    running_[index_md].resize(ic_ic_size_[index_md]);
  }

  for (index_md = 0; index_md < md_size_; index_md++) {
    /* diagonal coefficients */

    for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
      if (_scalarsEXT_) {
        if ((ppt->has_ad) && (index_ic1 == perturbations_module_->index_ic_ad_)) {
          one_amplitude = A_s_;
          one_tilt      = n_s_;
          one_running   = alpha_s_;
        }

        if ((ppt->has_bi) && (index_ic1 == perturbations_module_->index_ic_bi_)) {
          one_amplitude = A_s_ * ppm->f_bi * ppm->f_bi;
          one_tilt      = ppm->n_bi;
          one_running   = ppm->alpha_bi;
        }

        if ((ppt->has_cdi) && (index_ic1 == perturbations_module_->index_ic_cdi_)) {
          one_amplitude = A_s_ * ppm->f_cdi * ppm->f_cdi;
          one_tilt      = ppm->n_cdi;
          one_running   = ppm->alpha_cdi;
        }

        if ((ppt->has_nid) && (index_ic1 == perturbations_module_->index_ic_nid_)) {
          one_amplitude = A_s_ * ppm->f_nid * ppm->f_nid;
          one_tilt      = ppm->n_nid;
          one_running   = ppm->alpha_nid;
        }

        if ((ppt->has_niv) && (index_ic1 == perturbations_module_->index_ic_niv_)) {
          one_amplitude = A_s_ * ppm->f_niv * ppm->f_niv;
          one_tilt      = ppm->n_niv;
          one_running   = ppm->alpha_niv;
        }
      }

      if (_vectorsEXT_) {
        /* the same spectrum for both vector initial conditions, 2410.03612 eq. 3.12 */
        if (((ppt->has_iso_v) && (index_ic1 == perturbations_module_->index_ic_iso_v_)) ||
            ((ppt->has_oct_v) && (index_ic1 == perturbations_module_->index_ic_oct_v_))) {
          one_amplitude = A_s_ * ppm->r_v;
          one_tilt      = ppm->n_v + 1.; /* +1 to match usual definition of n_v (as for n_t) */
          one_running   = ppm->alpha_v;
        }
      }

      if (_tensorsEXT_) {
        if (index_ic1 == perturbations_module_->index_ic_ten_) {
          one_amplitude = A_s_ * r_;
          one_tilt    = n_t_ + 1.; /* +1 to match usual definition of n_t (equivalent to n_s - 1) */
          one_running = alpha_t_;
        }
      }

      class_test(one_amplitude <= 0.,
                 "inconsistent input for primordial amplitude: %g for index_md=%d, index_ic=%d\n",
                 one_amplitude,
                 index_md,
                 index_ic1);

      index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md]);

      is_non_zero_[index_md][index_ic1_ic2] = true;
      amplitude_[index_md][index_ic1_ic2]   = one_amplitude;
      tilt_[index_md][index_ic1_ic2]        = one_tilt;
      running_[index_md][index_ic1_ic2]     = one_running;
    }

    /* non-diagonal coefficients */

    for (index_ic1 = 0; index_ic1 < ic_size_[index_md]; index_ic1++) {
      for (index_ic2 = index_ic1 + 1; index_ic2 < ic_size_[index_md]; index_ic2++) {
        /* uncorrelated unless a pair below says otherwise (the vector iso and oct modes) */
        one_correlation = 0.;
        one_tilt        = 0.;
        one_running     = 0.;
        if (_scalarsEXT_) {
          for (const IcPair& pair : ic_pairs) {
            if ((index_ic1 == pair.index_ic1) && (index_ic2 == pair.index_ic2)) {
              one_correlation = pair.correlation;
              one_tilt        = pair.tilt;
              one_running     = pair.running;
            }
          }
        }

        class_test((one_correlation < -1) || (one_correlation > 1),
                   "inconsistent input for isocurvature cross-correlation\n");

        index_ic1_ic2 = index_symmetric_matrix(index_ic1, index_ic2, ic_size_[index_md]);
        index_ic1_ic1 = index_symmetric_matrix(index_ic1, index_ic1, ic_size_[index_md]);
        index_ic2_ic2 = index_symmetric_matrix(index_ic2, index_ic2, ic_size_[index_md]);

        if (one_correlation == 0.) {
          is_non_zero_[index_md][index_ic1_ic2] = false;
          amplitude_[index_md][index_ic1_ic2]   = 0.;
          tilt_[index_md][index_ic1_ic2]        = 0.;
          running_[index_md][index_ic1_ic2]     = 0.;
        }
        else {
          is_non_zero_[index_md][index_ic1_ic2] = true;
          amplitude_[index_md][index_ic1_ic2]   = sqrt(amplitude_[index_md][index_ic1_ic1] *
                                                       amplitude_[index_md][index_ic2_ic2]) *
                                                  one_correlation;
          tilt_[index_md][index_ic1_ic2] =
              0.5 * (tilt_[index_md][index_ic1_ic1] + tilt_[index_md][index_ic2_ic2]) + one_tilt;
          running_[index_md][index_ic1_ic2] = 0.5 * (running_[index_md][index_ic1_ic1] +
                                                     running_[index_md][index_ic2_ic2]) +
                                              one_running;
        }
      }
    }
  }
}

/**
 * This routine returns the primordial spectrum in the simple analytic case with
 * amplitudes, tilts, runnings, for each mode (scalar/tensor...),
 * pair of initial conditions, and wavenumber.
 *
 * @param index_md     Input: index of mode (scalar, tensor, ...)
 * @param index_ic1_ic2  Input: pair of initial conditions (ic1, ic2)
 * @param k              Input: wavenumber in same units as pivot scale, i.e. in 1/Mpc
 * @param pk             Output: primordial power spectrum A (k/k_pivot)^(n+...)
 */

void PrimordialModule::primordial_analytic_spectrum(int index_md,
                                                    int index_ic1_ic2,
                                                    double k,
                                                    double* pk) const {
  if (is_non_zero_[index_md][index_ic1_ic2]) {
    *pk = amplitude_[index_md][index_ic1_ic2] *
          exp((tilt_[index_md][index_ic1_ic2] - 1.) * log(k / ppm->k_pivot) +
              0.5 * running_[index_md][index_ic1_ic2] * pow(log(k / ppm->k_pivot), 2.));
  }
  else {
    *pk = 0.;
  }
}

/**
 * This routine encodes the inflaton scalar potential
 *
 * @param phi            Input: background inflaton field value in units of Mp
 * @return the inflaton potential in units of \f$ Mp^4\f$, with its derivatives wrt the field
 */

PrimordialModule::InflatonPotential PrimordialModule::primordial_inflation_potential(
    double phi) const {
  InflatonPotential v{};

  switch (ppm->potential) {
      /* V(phi)=polynomial in phi */
    case polynomial:

      v.V   = ppm->V0 + phi * ppm->V1 + pow(phi, 2) / 2. * ppm->V2 + pow(phi, 3) / 6. * ppm->V3 +
              pow(phi, 4) / 24. * ppm->V4;
      v.dV  = ppm->V1 + phi * ppm->V2 + pow(phi, 2) / 2. * ppm->V3 + pow(phi, 3) / 6. * ppm->V4;
      v.ddV = ppm->V2 + phi * ppm->V3 + pow(phi, 2) / 2. * ppm->V4;
      break;

      /* V(phi) = Lambda^4(1+cos(phi/f)) = V0 (1+cos(phi/V1)) */
    case natural:

      v.V   = ppm->V0 * (1. + cos(phi / ppm->V1));
      v.dV  = -ppm->V0 / ppm->V1 * sin(phi / ppm->V1);
      v.ddV = -ppm->V0 / ppm->V1 / ppm->V1 * cos(phi / ppm->V1);
      break;

      /* Higgs inflation from arXiv:1403.6078 */
    case higgs_inflation: {
      // correspondence with 1403.6078:
      // V0 = b
      // V1 = ksi
      // V2 = kappa
      // V3 = delta_lambda
      // mu = bar(mu)/M_P
      // phi = -chi/M_P

      const double e   = exp(2. / sqrt(6.) * sqrt(8. * _PI_) * phi);
      const double de  = 2. / sqrt(6.) * sqrt(8. * _PI_) * e;
      const double dde = 2. / 3. * 8. * _PI_ * e;

      const double mu   = pow(1. - e, 0.5);
      const double dmu  = -0.5 * de * pow(1. - e, -0.5);
      const double ddmu = -0.5 * dde * pow(1. - e, -0.5) - 0.25 * de * de * pow(1. - e, -1.5);

      const double l   = log(mu / ppm->V2);
      const double dl  = dmu / mu;
      const double ddl = ddmu / mu - dl * dl;

      const double p   = 1. / 16. + ppm->V3 / ppm->V0 + l * l;
      const double dp  = 2. * dl * l;
      const double ddp = 2. * ddl * l + 2. * dl * dl;

      v.V   = ppm->V0 / 4. / pow(8. * _PI_, 2) / ppm->V1 / ppm->V1 * p * pow(mu, 4);
      v.dV  = ppm->V0 / 4. / pow(8. * _PI_, 2) / ppm->V1 / ppm->V1 *
              (dp * pow(mu, 4) + 4. * p * dmu * pow(mu, 3));
      v.ddV = ppm->V0 / 4. / pow(8. * _PI_, 2) / ppm->V1 / ppm->V1 *
              (ddp * pow(mu, 4) + 8. * dp * dmu * pow(mu, 3) + 4. * p * ddmu * pow(mu, 3) +
               12. * p * pow(dmu * mu, 2));

      break;
    }

      /* Axion monodromy with a sinusoidal modulation, arXiv:0907.2916 eq. (2.2),
         generalised from the linear monodromy of that paper to an arbitrary power.
         Conventions, parameter choices and the numbers this shape was validated
         against are in
         docs/superpowers/specs/2026-09-06-axion-monodromy-inflation-design.md.

         The paper's inflaton x runs down towards x=0, whereas this module requires
         phi to grow with dV/dphi<0, so the two are related by a reflection

           x = V4 - phi ,

         and since phi_pivot=0 for P_k_ini type = inflation_V, V4 is directly the
         field value x_* at which the pivot scale leaves the horizon. Note that the
         paper works in reduced Planck units while this module uses phi and V in
         units of the (non-reduced) Planck mass, so V4 and V1 are the paper's
         phi_* and f divided by sqrt(8 pi).

           V0 = mu^(4-p) , the monodromy scale, in units of Mp^(4-p)
           V1 = f        , the axion decay constant, in units of Mp
           V2 = b        , modulation amplitude, = Lambda^4/(mu^(4-p) f); b<1 for p=1
           V3 = p        , the monodromy power (p=1 is the paper's linear case)
           V4 = x_*      , the field value at the pivot scale, in units of Mp     */
    case monodromy: {
      const double f = ppm->V1;
      const double b = ppm->V2;
      const double p = ppm->V3;
      const double x = ppm->V4 - phi;

      /* pow(x, p) is not defined for x<0 and non-integer p, and x=0 is the end
         of the monodromy branch: refuse both rather than return a NaN that the
         positivity check in primordial_inflation_check_potential cannot see. */
      class_test(x <= 0.,
                 "the monodromy potential is only defined for phi < V_4 = %g, but it was "
                 "evaluated at phi=%g (x = V_4 - phi = %g). Raise V_4, i.e. start the "
                 "observable window further from the end of the monodromy branch",
                 ppm->V4,
                 phi,
                 x);

      const double x_pm1 = pow(x, p - 1.);

      /* dV/dphi = -dV/dx, d2V/dphi2 = +d2V/dx2. The x^(p-2) term is dropped
         rather than multiplied by zero for p=1: 0*pow(0,-1) would be a NaN. */
      v.V   = ppm->V0 * (x * x_pm1 + b * f * cos(x / f));
      v.dV  = -ppm->V0 * (p * x_pm1 - b * sin(x / f));
      v.ddV = ppm->V0 * (-b / f * cos(x / f));
      if (p != 1.) {
        v.ddV += ppm->V0 * p * (p - 1.) * x_pm1 / x;
      }
      break;
    }

      /* code here other shapes */

    default:
      class_stop("ppm->potential=%d different from all known cases", ppm->potential);
  }

  return v;
}

/**
 * This routine encodes the function \f$ H(\phi)\f$
 *
 * @param phi            Input: background inflaton field value in units of Mp
 * @return the Hubble parameter in units of Mp, with its derivatives wrt the field
 */

PrimordialModule::InflationHubble PrimordialModule::primordial_inflation_hubble(double phi) const {
  return {ppm->H0 + phi * ppm->H1 + pow(phi, 2) / 2. * ppm->H2 + pow(phi, 3) / 6. * ppm->H3 +
              pow(phi, 4) / 24. * ppm->H4,
          ppm->H1 + phi * ppm->H2 + pow(phi, 2) / 2. * ppm->H3 + pow(phi, 3) / 6. * ppm->H4,
          ppm->H2 + phi * ppm->H3 + pow(phi, 2) / 2. * ppm->H4,
          ppm->H3 + phi * ppm->H4};
}

/**
 * The rates of change with ln a of the background, from the exact equations of motion.
 *
 * With \f$ \epsilon = 4 \pi (d\phi/d\ln a)^2 \f$, Friedmann's equation is
 * \f$ H^2 (1 - \epsilon/3) = 8 \pi V/3 \f$ and the one of the field
 * \f$ \phi_{NN} = -(3 - \epsilon) (\phi_N + V'/(8 \pi V)) \f$ (N = ln a). For an H(phi),
 * \f$ \phi_N = -H'/(4 \pi H) \f$.
 *
 * @param state     Input: the background
 * @param slow_roll Input: with a potential, replace the equation of the field by its first-order
 *                         approximation \f$ \phi_N = -V'/(8 \pi V) \f$, which neglects the kinetic
 *                         energy and can be integrated backward in time
 * @return the rates and H; dlndphi is 0 in slow roll, where dphi follows from phi
 */

PrimordialModule::InflatonRates PrimordialModule::primordial_inflation_rates(
    const InflatonState& state, bool slow_roll) const {
  InflatonRates rates{};

  if (has_potential()) {
    const InflatonPotential v = primordial_inflation_potential(state.phi);
    const double slow_dphi    = -v.dV / v.V / 8. / _PI_;

    if (slow_roll) {
      rates.H    = sqrt(8. * _PI_ / 3. * v.V);
      rates.dphi = slow_dphi;
      return rates;
    }

    const double dphi    = state.dphi;
    const double epsilon = 4. * _PI_ * dphi * dphi;
    const double H2      = 8. * _PI_ / 3. * v.V / (1. - epsilon / 3.);

    rates.H          = sqrt(H2);
    rates.dphi       = dphi;
    rates.dlndphi    = -(3. - epsilon) * (1. - slow_dphi / dphi);
    rates.app_over_a = 2. - epsilon;
    rates.zpp_over_z = 2. - v.ddV / H2 - 7. * epsilon - 16. * _PI_ * dphi * v.dV / H2 +
                       2. * epsilon * epsilon;
    return rates;
  }

  const InflationHubble h = primordial_inflation_hubble(state.phi);
  const double dlnH       = h.dH / h.H;
  const double ddH        = h.ddH / h.H;
  const double dddH       = h.dddH / h.H;

  rates.H          = h.H;
  rates.dphi       = -dlnH / 4. / _PI_;
  rates.dlndphi    = (h.ddH / h.dH - dlnH) * rates.dphi;
  rates.app_over_a = 2. - 4. * _PI_ * rates.dphi * rates.dphi;
  rates.zpp_over_z = 2. - 3. / 4. / _PI_ * ddH + 1. / 2. / _PI_ * dlnH * dlnH +
                     (ddH * ddH / 2. + dlnH * dddH / 2. - 2. * dlnH * dlnH * ddH + pow(dlnH, 4)) /
                         8. / _PI_ / _PI_;
  return rates;
}

/**
 * Main routine of inflation simulator. Its goal is to check the
 * background evolution before and after the pivot value
 * phi=phi_pivot, and then, if this evolution is suitable, to call the
 * routine primordial_inflation_spectra().
 */

void PrimordialModule::primordial_inflation_solve_inflation() {
  /** Summary: */

  /** - eventually, needs first to find phi_pivot */
  phi_pivot_ = (ppm->primordial_spec_type == inflation_V_end)
                   ? primordial_inflation_find_phi_pivot()
                   : 0.;

  /** - state at the pivot, when k_pivot crosses the horizon while phi=phi_pivot. The slope of the
      potential or of \f$ H(\phi)\f$ is checked there, and with a potential the slow-roll
      attractor is assumed to have been reached. If there is no such solution, the code stops. */

  if (has_potential() && (ppm->primordial_verbose > 1)) {
    printf(" (search attractor at pivot)\n");
  }
  InflatonState pivot;
  pivot.phi = phi_pivot_;
  pivot.dphi =
      primordial_inflation_find_attractor(phi_pivot_,
                                          ppr->primordial_inflation_attractor_precision_pivot);
  pivot.lna = log(ppm->k_pivot / primordial_inflation_rates(pivot).H);

  /** - integrate background solution starting from phi_pivot and until
      k_max>>aH. This ensures that the inflationary model considered
      here is valid and that the primordial spectrum can be
      computed. Otherwise, if slow-roll brakes too early, model is not
      suitable and run stops. */

  if (ppm->primordial_verbose > 1) {
    printf(" (check inflation duration after phi_pivot=%e)\n", phi_pivot_);
  }

  const double k_min = exp(lnk_[0]);
  const double k_max = exp(lnk_[lnk_size_ - 1]);

  primordial_inflation_evolve_background(pivot,
                                         _aH_,
                                         k_max / ppr->primordial_inflation_ratio_max,
                                         true,
                                         forward);

  /* we need to do the opposite: to check that there is an initial
     time such that k_min << (aH)_ini. A guess is made by integrating
     backward in time. This can be done exactly for inflation_H, or
     only approximately for inflation_V (using the first-order
     approximation to the attractor inflationary solution). However
     this approximation is irrelevant because nevertheless, later on,
     we compute the attractor solution at the initial time with high
     accuracy, and then we integrate the background equations forward
     in time. Hence the approximation made here introduces zero
     mistake on the final result. It is just a way to find quickly a
     reasonable initial phi value. In the inflation_V case, if the
     exact forward integration reveals that the guess was not good
     (i.e. does not correspond to "early enough"), we iterate over
     sequences of backward/forward integration, until a correct time is
     found. For potential such that no solution exists (no long-enough
     slow-roll period before the pivot scale), the run stops. */

  if (ppm->primordial_verbose > 1) {
    printf(" (check inflation duration before pivot)\n");
  }

  const double aH_ini = k_min / ppr->primordial_inflation_ratio_min;
  InflatonState ini   = pivot;

  if (has_potential()) {
    int counter = 0;
    do {
      counter++;
      class_test(counter >= ppr->primordial_inflation_phi_ini_maxit,
                 "when searching for an initial value of phi just before observable inflation "
                 "takes place, could not converge after %d iterations. The potential does not "
                 "allow eough inflationary e-folds before reaching the pivot scale",
                 counter);

      /* with the approximate backward solution, aim a bit earlier than aH_ini */
      ini = primordial_inflation_evolve_background(ini,
                                                   _aH_,
                                                   aH_ini * ppr->primordial_inflation_aH_ini_target,
                                                   true,
                                                   backward);
      ini.dphi = primordial_inflation_find_attractor(
          ini.phi,
          ppr->primordial_inflation_attractor_precision_initial);

      /* shift ln a so that the exact forward solution passes phi_pivot at the pivot's ln a */
      ini.lna += pivot.lna -
                 primordial_inflation_evolve_background(ini, _phi_, phi_pivot_, true, forward).lna;
    } while (aH(ini) > aH_ini);
  }
  else {
    ini = primordial_inflation_evolve_background(ini, _aH_, aH_ini, true, backward);
  }

  /** - starting from this time, we run the routine
      which takes care of computing the primordial spectrum. */

  if (ppm->primordial_verbose > 1) {
    printf(" (compute spectrum)\n");
  }

  if (ppm->behavior == numerical) {
    primordial_inflation_spectra(ini);
  }
  else if (ppm->behavior == analytical) {
    primordial_inflation_analytic_spectra(ini);
  }
  else {
    class_stop("Uncomprehensible value of the flag ppm->behavior=%d", ppm->behavior);
  }

  /** - before ending, we want to compute and store the values of \f$ \phi \f$
      corresponding to k=aH for k_min and k_max */

  const InflatonState at_k_min =
      primordial_inflation_evolve_background(ini, _aH_, k_min, false, forward);
  phi_min_ = at_k_min.phi;
  phi_max_ = primordial_inflation_evolve_background(at_k_min, _aH_, k_max, false, forward).phi;

  if (ppm->primordial_verbose > 1) {
    printf(" (observable power spectrum goes from %e to %e)\n", phi_min_, phi_max_);
  }
}

/**
 * Routine for the computation of an analytic apporoximation to the
 * the primordial spectrum. In general, should be used only for
 * comparing with exact numerical computation performed by
 * primordial_inflation_spectra().
 *
 * @param state Input: the background before the first mode leaves the horizon
 */

void PrimordialModule::primordial_inflation_analytic_spectra(InflatonState state) {
  /** - loop over Fourier wavenumbers */
  for (int index_k = 0; index_k < lnk_size_; index_k++) {
    /* evolve background until k=aH is reached */
    state = primordial_inflation_evolve_background(state, _aH_, exp(lnk_[index_k]), false, forward);

    /** - get potential (and its derivatives) at the value of phi at time when k=aH */
    const InflatonPotential v = primordial_inflation_check_potential(state.phi);

    /** - calculate the analytic slow-roll formula for the spectra */
    const double curvature = 128. * _PI_ / 3. * pow(v.V, 3) / pow(v.dV, 2);
    const double tensors   = pow(v.dV / v.V, 2) / _PI_ * 128. * _PI_ / 3. * pow(v.V, 3) /
                             pow(v.dV, 2);

    /** - store the obtained result for curvature and tensor perturbations */
    lnpk_[perturbations_module_->index_md_scalars_][index_k] = log(curvature);
    lnpk_[perturbations_module_->index_md_tensors_][index_k] = log(tensors);
  }

  is_non_zero_[perturbations_module_->index_md_scalars_][perturbations_module_->index_ic_ad_] =
      true;
  is_non_zero_[perturbations_module_->index_md_tensors_][perturbations_module_->index_ic_ten_] =
      true;
}

/**
 * Routine with a loop over wavenumbers for the computation of the primordial
 * spectrum. For each wavenumber it calls primordial_inflation_one_k()
 *
 * @param ini Input: the background before the first mode is followed
 */

void PrimordialModule::primordial_inflation_spectra(const InflatonState& ini) {
  Tools::TaskSystem task_system(pba->number_of_threads);
  std::vector<std::future<void>> future_output;

  /* loop over Fourier wavenumbers */
  for (int index_k = 0; index_k < lnk_size_; index_k++) {
    future_output.push_back(task_system.AsyncTask([this, &ini, index_k]() {
      const InflationSpectra spectra = primordial_inflation_one_k(exp(lnk_[index_k]), ini);
      lnpk_[perturbations_module_->index_md_scalars_][index_k] = log(spectra.curvature);
      lnpk_[perturbations_module_->index_md_tensors_][index_k] = log(spectra.tensors);
    }));
  }
  for (std::future<void>& future : future_output) {
    future.get();
  }

  is_non_zero_[perturbations_module_->index_md_scalars_][perturbations_module_->index_ic_ad_] =
      true;
  is_non_zero_[perturbations_module_->index_md_tensors_][perturbations_module_->index_ic_ten_] =
      true;
}

/**
 * The integrations of the inflation simulator: from ln a = lna to the first zero of `stop_at`,
 * forward or backward in ln a. The evolvers integrate towards larger x, so x counts the e-folds
 * from the start, and the functions given are called with ln a instead.
 *
 * @param derivs    Input: dy/dlna
 * @param stop_at   Input: a function of (ln a, y, dy/dlna) that is positive until the end
 * @param each_step Input: called after each step with the same arguments
 * @param y         Input/Output: the state
 * @return ln a at the end
 */

template <std::size_t size, class Derivs, class StopAt, class EachStep>
double PrimordialModule::primordial_inflation_integrate(double lna,
                                                        integration_direction direction,
                                                        const Derivs& derivs,
                                                        const StopAt& stop_at,
                                                        const EachStep& each_step,
                                                        std::array<double, size>& y) const {
  constexpr double kMostEfolds = 1000.;
  const double sign            = (direction == forward) ? 1. : -1.;
  const double range[]         = {0., kMostEfolds};
  double end                   = 0.;
  std::array<int, size> used{};

  auto evolver_derivs = [&](double x, double* y_x, double* dy_x) {
    derivs(lna + sign * x, y_x, dy_x);
    for (std::size_t i = 0; i < size; i++) {
      dy_x[i] *= sign;
    }
  };
  auto evolver_stop = [&](double x, double* y_x, double* dy_x) {
    return stop_at(lna + sign * x, y_x, dy_x);
  };
  auto evolver_step = [&](double x, double* y_x, double* /*dy_x*/) {
    end = x;
    each_step(lna + sign * x, y_x);
  };
  auto no_output = [](double, double*, double*, int) {};

  EvolverOptions options;
  options.rtol = ppr->primordial_inflation_tol_integration;
  /* The variables are of order one or logarithms: the tolerance is an absolute one below that. */
  options.abstol          = options.rtol;
  options.x_sampling      = range;
  options.x_sampling_size = 2;
  options.used_in_output  = used.data();
  options.output          = no_output;
  options.print_variables = evolver_step;
  options.stop_at         = evolver_stop;
  options.max_step        = ppr->primordial_inflation_bg_stepsize;
  options.erk             = ppr->erk_controller_config();
  evolver_tsit5(evolver_derivs, 0., kMostEfolds, y.data(), size, options);

  class_test(end >= kMostEfolds,
             "inflation did not get to the requested point within %g e-folds",
             kMostEfolds);
  return lna + sign * end;
}

/**
 * Routine integrating the background plus perturbation equations for
 * each wavenumber, and returning the scalar and tensor spectrum.
 *
 * The modes are the Mukhanov variable \f$ \xi \f$ and \f$ a h \f$, in units of the amplitude
 * \f$ 1/\sqrt{2k} \f$ of the vacuum, and their conformal time derivatives over k.
 *
 * @param k     Input: Fourier wavenumber
 * @param ini   Input: the background before the mode is followed
 * @return the curvature and tensor perturbation
 */

PrimordialModule::InflationSpectra PrimordialModule::primordial_inflation_one_k(
    double k, const InflatonState& ini) const {
  enum { phi, lndphi, xi_re, xi_im, dxi_re, dxi_im, ah_re, ah_im, dah_re, dah_im, size };

  /** - evolve the background until the relevant initial time for
      integrating perturbations */
  const InflatonState start =
      primordial_inflation_evolve_background(ini,
                                             _aH_,
                                             k / ppr->primordial_inflation_ratio_min,
                                             false,
                                             forward);

  /** - initial conditions for the perturbations, Bunch-Davies vacuum */
  std::array<double, size> y{};
  y[phi]    = start.phi;
  y[lndphi] = log(start.dphi);
  y[xi_re]  = 1.;
  y[dxi_im] = -1.;
  y[ah_re]  = 1.;
  y[dah_im] = -1.;

  InflatonRates rates{};
  double k_over_aH = 0.;

  auto derivs = [&](double lna, const double* y, double* dy) {
    rates      = primordial_inflation_rates({lna, y[phi], exp(y[lndphi])});
    k_over_aH  = k * exp(-lna) / rates.H;
    dy[phi]    = rates.dphi;
    dy[lndphi] = rates.dlndphi;
    /* xi'' = -(k^2 - z''/z) xi, and the same for a h with a''/a */
    const double scalar = rates.zpp_over_z / k_over_aH - k_over_aH;
    const double tensor = rates.app_over_a / k_over_aH - k_over_aH;
    dy[xi_re]           = k_over_aH * y[dxi_re];
    dy[xi_im]           = k_over_aH * y[dxi_im];
    dy[dxi_re]          = scalar * y[xi_re];
    dy[dxi_im]          = scalar * y[xi_im];
    dy[ah_re]           = k_over_aH * y[dah_re];
    dy[ah_im]           = k_over_aH * y[dah_im];
    dy[dah_re]          = tensor * y[ah_re];
    dy[dah_im]          = tensor * y[ah_im];
  };

  /** - follow the mode until it is well outside the horizon AND the curvature is stable. derivs
      has just been called at the point asked for. */
  auto until_frozen = [&](double /*lna*/, const double* y, const double* dy) {
    const double horizon = log(k_over_aH / ppr->primordial_inflation_ratio_max);
    if (horizon > 0.) {
      return horizon;
    }
    /* d ln P / d ln a, where P goes as |xi|^2 / z^2 and z = a dphi/dlna */
    const double dlnP = 2. * (y[xi_re] * dy[xi_re] + y[xi_im] * dy[xi_im]) /
                            (y[xi_re] * y[xi_re] + y[xi_im] * y[xi_im]) -
                        2. * (1. + rates.dlndphi);
    return std::max(horizon, fabs(dlnP) / ppr->primordial_inflation_tol_curvature - 1.);
  };
  auto each_step = [](double, const double*) {};

  const double lna =
      primordial_inflation_integrate(start.lna, forward, derivs, until_frozen, each_step, y);

  /** - return the final value of curvature and tensor perturbation for this wavenumber. Outside the
      horizon both spectra fall towards their constant value as 1 + (k/aH)^2, exactly in de Sitter
      space: dividing by this makes up for stopping at k/aH = primordial_inflation_ratio_max */
  const InflatonRates end = primordial_inflation_rates({lna, y[phi], exp(y[lndphi])});
  const double dphi       = end.dphi;
  const double k_over_a   = k * exp(-lna) / sqrt(1. + pow(k * exp(-lna) / end.H, 2));
  InflationSpectra spectra{};
  spectra.curvature = pow(k_over_a / (2. * _PI_ * dphi), 2) *
                      (y[xi_re] * y[xi_re] + y[xi_im] * y[xi_im]);
  spectra.tensors = 16. / _PI_ * k_over_a * k_over_a * (y[ah_re] * y[ah_re] + y[ah_im] * y[ah_im]);
  return spectra;
}

/**
 * Routine searching for the inflationary attractor solution at a
 * given phi_0, by iterations, with a given tolerance. If no solution
 * found within tolerance, returns error message. The principle is the
 * following. The code starts integrating the background equations
 * from various values of phi, corresponding to earlier and earlier
 * value before phi_0, and separated by a small arbitrary step size,
 * corresponding roughly to 1 e-fold of inflation. Each time, the
 * integration starts from the slow-roll prediction. If the \f$ d\phi/d\ln a \f$ found
 * in phi_0 is stable (up to the parameter "precision"), the code considers that there is an
 * attractor, and stops iterating. If this process does not converge,
 * it returns an error message.
 *
 * @param phi_0     Input: field value at which we wish to find the solution
 * @param precision Input: tolerance on output values (if too large, an attractor will always considered to be found)
 * @return \f$ d\phi/d\ln a \f$ at phi_0 for the attractor solution. H(phi) has it without a search
 */

double PrimordialModule::primordial_inflation_find_attractor(double phi_0, double precision) const {
  if (!has_potential()) {
    primordial_inflation_check_hubble(phi_0);
    return primordial_inflation_rates({0., phi_0, 0.}).dphi;
  }

  auto slow_roll = [&](double phi) {
    const InflatonPotential v = primordial_inflation_check_potential(phi);
    return -v.dV / v.V / 8. / _PI_;
  };

  double phi  = phi_0;
  double dphi = slow_roll(phi_0);
  double previous;
  int counter = 0;

  /* loop over different values of phi, from which the background
     equations are integrated until phi_0 */

  do {
    counter++;
    class_test(counter >= ppr->primordial_inflation_attractor_maxit,
               "could not converge after %d iterations: there exists no attractor solution near "
               "phi=%g. Potential probably too steep in this region, or precision parameter "
               "primordial_inflation_attractor_precision=%g too small",
               counter,
               phi_0,
               precision);

    /* take one step in phi, corresponding roughly to adding one more
       e-fold of inflation */
    phi      -= 0.5 * slow_roll(phi_0);
    previous  = dphi;
    dphi      = primordial_inflation_evolve_background({0., phi, slow_roll(phi)},
                                                       _phi_,
                                                       phi_0,
                                                       true,
                                                       forward)
                    .dphi;
  } while (fabs(dphi / previous - 1.) >= precision);

  if (ppm->primordial_verbose > 1) {
    printf(" (attractor found in phi=%g with dphi/dlna=%g, H=%g)\n",
           phi_0,
           dphi,
           primordial_inflation_rates({0., phi_0, dphi}).H);
  }
  return dphi;
}

/**
 * Routine integrating background equations only, until the target quantity (aH, phi, a, or
 * for target = _end_inflation_ the end of the accelerated expansion) reaches its value `stop`.
 * The state comes back as it is if it is there or beyond already. In addition, if
 * check_epsilon is true, the routine controls at each step that inflation holds (epsilon<1),
 * otherwise it returns an error. The integration can be carried
 * forward or backward in time. For the inflation_H case, only a 1st
 * order differential equation is involved, so the forward and
 * backward case can be done exactly without problems. For the
 * inflation_V case, the equation of motion is 2nd order. What the
 * module will do in the backward case is to search for an approximate
 * solution, corresponding to the (first-order) attractor inflationary
 * solution. This approximate backward solution is used in order to
 * estimate some initial times, but the approximation made here will
 * never impact the final result: the module is written in such a way
 * that after using this approximation, the code always computes (and
 * relies on) the exact forward solution.
 *
 * @param state         Input: the background at the start
 * @param target        Input: the quantity that ends the integration
 * @param stop          Input: its value there (not used for _end_inflation_)
 * @param check_epsilon Input: whether we should impose inflation (epsilon<1) at each step
 * @param direction     Input: whether we should integrate forward or backward in time
 * @return the background at the end
 */

PrimordialModule::InflatonState PrimordialModule::primordial_inflation_evolve_background(
    const InflatonState& state,
    target_quantity target,
    double stop,
    bool check_epsilon,
    integration_direction direction) const {
  const bool slow_roll = (direction == backward) && has_potential();
  const double sign    = (direction == forward) ? 1. : -1.;
  InflatonRates rates{};

  auto derivs = [&](double lna, const double* y, double* dy) {
    rates = primordial_inflation_rates({lna, y[0], exp(y[1])}, slow_roll);
    dy[0] = rates.dphi;
    dy[1] = rates.dlndphi;
  };

  /* what is left to the target. derivs has just been called at the point asked for */
  auto distance = [&](double lna, const double* y, const double* /*dy*/) {
    switch (target) {
      case _aH_:
        return sign * (log(stop / rates.H) - lna);
      case _phi_:
        return sign * (stop - y[0]);
      case _a_:
        return sign * (log(stop) - lna);
      case _end_inflation_:
        return rates.app_over_a - 1.; /* the second time derivative of a over a H^2 */
    }
    return 0.;
  };

  /* check that V(phi) or H(phi) do not take forbidden values (negative or positive derivative),
     and eventually that epsilon does not become greater than one */
  double epsilon  = primordial_inflation_get_epsilon(state.phi);
  auto check_step = [&](double /*lna*/, const double* y) {
    if (has_potential()) {
      primordial_inflation_check_potential(y[0]);
    }
    else {
      primordial_inflation_check_hubble(y[0]);
    }
    if (check_epsilon) {
      const double epsilon_old = epsilon;
      epsilon                  = primordial_inflation_get_epsilon(y[0]);
      class_test((epsilon > 1) && (epsilon_old <= 1),
                 "Inflaton evolution crosses the border from epsilon<1 to epsilon>1 at "
                 "phi=%g. Inflation disrupted during the observable e-folds",
                 y[0]);
    }
  };

  std::array<double, 2> y{state.phi, (has_potential() && !slow_roll) ? log(state.dphi) : 0.};
  const double lna =
      primordial_inflation_integrate(state.lna, direction, derivs, distance, check_step, y);
  return {lna, y[0], primordial_inflation_rates({lna, y[0], exp(y[1])}, slow_roll).dphi};
}

/**
 * Routine checking positivity and negative slope of potential. The
 * negative slope is an arbitrary choice. Currently the code can only
 * deal with monotonic variations of the inflaton during inflation. So
 * the slope had to be always negative or always positive... we took
 * the first option.
 *
 * @param phi       Input: field value where to perform the check
 * @return the inflaton potential with its derivatives (see primordial_inflation_potential())
 */

PrimordialModule::InflatonPotential PrimordialModule::primordial_inflation_check_potential(
    double phi) const {
  const InflatonPotential v = primordial_inflation_potential(phi);

  class_test(v.V <= 0.,
             "This potential becomes negative at phi=%g, before the end of observable inflation. "
             "It  cannot be treated by this code",
             phi);

  class_test(v.dV >= 0.,
             "All the code is written for the case dV/dphi<0. Here, in phi=%g, we have dV/dphi=%g. "
             "This potential cannot be treated by this code",
             phi,
             v.dV);

  return v;
}

/**
 * Routine checking positivity and negative slope of \f$ H(\phi)\f$. The
 * negative slope is an arbitrary choice. Currently the code can only
 * deal with monotonic variations of the inflaton during
 * inflation. And H can only decrease with time. So the slope \f$ dH/d\phi\f$
 * has to be always negative or always positive... we took the first
 * option: phi increases, H decreases.
 *
 * @param phi       Input: field value where to perform the check
 * @return the Hubble parameter with its derivatives (see primordial_inflation_hubble())
 */

PrimordialModule::InflationHubble PrimordialModule::primordial_inflation_check_hubble(
    double phi) const {
  const InflationHubble h = primordial_inflation_hubble(phi);

  class_test(h.H < 0., "this H(phi) is not physical. H = %e", h.H);

  class_test(h.dH >= 0., "this H(phi) is not decreasing with growing phi. dH/dphi = %e", h.dH);

  return h;
}

/**
 * Routine computing the first slow-roll parameter epsilon
 *
 * @param phi       Input: field value where to compute epsilon
 * @return epsilon
 */

double PrimordialModule::primordial_inflation_get_epsilon(double phi) const {
  if (has_potential()) {
    const InflatonPotential v = primordial_inflation_potential(phi);
    return 1. / 16. / _PI_ * pow(v.dV / v.V, 2);
  }

  const InflationHubble h = primordial_inflation_hubble(phi);
  return 1. / 4. / _PI_ * pow(h.dH / h.H, 2);
}

/**
 * Routine searching phi_pivot when a given amount of inflation is requested.
 *
 * @return phi_pivot
 */

double PrimordialModule::primordial_inflation_find_phi_pivot() const {
  /** Summary: */

  /* The amount of inflation is counted in ln a or in ln aH; phi_pivot_target holds
     log(a_end/a_*) or log(aH_end/aH_*) accordingly. */
  const bool count_a                    = (ppm->phi_pivot_method == N_star);
  const target_quantity amount_quantity = count_a ? _a_ : _aH_;
  auto amount = [&](const InflatonState& state) { return count_a ? state.lna : log(aH(state)); };

  double phi_start;             /* where the search for phi_pivot starts */
  target_quantity end_quantity; /* what marks the end of inflation */

  /** - case in which epsilon>1 in vicinity of phi_end: hence we must find the value phi_stop <
      phi_end where inflation ends up naturally */

  if (primordial_inflation_get_epsilon(ppm->phi_end - ppr->primordial_inflation_end_dphi) > 1.) {
    end_quantity = _end_inflation_;

    /** - --> find latest value of the field such that epsilon = primordial_inflation_small_epsilon (default: 0.1) */

    /** - --> bracketing right-hand value is phi_end (but the potential will not be evaluated exactly there, only closeby */
    double phi_right = ppm->phi_end;

    /** - --> bracketing left-hand value is found by iterating with logarithmic step until epsilon < primordial_inflation_small_epsilon */
    double dphi = ppr->primordial_inflation_end_dphi;
    do {
      dphi *= ppr->primordial_inflation_end_logstep;
    } while (primordial_inflation_get_epsilon(ppm->phi_end - dphi) >
             ppr->primordial_inflation_small_epsilon);
    double phi_left = ppm->phi_end - dphi;

    /** - --> find value such that epsilon = primordial_inflation_small_epsilon by bisection */
    /* bisection kept inline: bisects phi but stops on |epsilon - target| and phi_start from the final iteration is read afterward */
    double epsilon;
    do {
      phi_start = 0.5 * (phi_left + phi_right);
      epsilon   = primordial_inflation_get_epsilon(phi_start);
      if (epsilon < ppr->primordial_inflation_small_epsilon) {
        phi_left = phi_start;
      }
      else {
        phi_right = phi_start;
      }
    } while (fabs(epsilon - ppr->primordial_inflation_small_epsilon) >
             ppr->primordial_inflation_small_epsilon_tol);
  }

  /** - case in which epsilon<1: inflation is still going on at phi_end and is stopped there by
      hand, like in hybrid models. No inflation is left after phi_start = phi_end */
  else {
    end_quantity = _phi_;
    phi_start    = ppm->phi_end;
  }

  auto on_attractor = [&](double phi) {
    return InflatonState{
        0.,
        phi,
        primordial_inflation_find_attractor(phi,
                                            ppr->primordial_inflation_attractor_precision_initial)};
  };
  auto end_of_inflation = [&](const InflatonState& state) {
    return primordial_inflation_evolve_background(state,
                                                  end_quantity,
                                                  ppm->phi_end,
                                                  false,
                                                  forward);
  };

  /** - --> find inflationary attractor in phi_start (should exist since epsilon<<1 there), and the
      end of inflation from there */
  const InflatonState start = on_attractor(phi_start);
  const InflatonState end   = end_of_inflation(start);

  double target = ppm->phi_pivot_target;
  if (ppm->phi_pivot_method == ln_aH_ratio_auto) {
    /* get the target value of ln_aH_ratio */

    double rho_end  = 2. / 8. / _PI_ * pow(aH(end), 2);
    rho_end         = 8 * _PI_ / 3. * rho_end / (_G_ * _h_P_ / pow(_c_, 3)) * pow(_Mpc_over_m_, 2);
    const double h  = 0.7;
    const double H0 = h * 1.e5 / _c_;
    const double rho_c0 = pow(H0, 2);

    const double sigma_B  = 2. * pow(_PI_, 5) * pow(_k_B_, 4) / 15. / pow(_h_P_, 3) / pow(_c_, 2);
    const double Omega_g0 = (4. * sigma_B / _c_ * pow(2.726, 4.)) /
                            (3. * _c_ * _c_ * 1.e10 * h * h / _Mpc_over_m_ / _Mpc_over_m_ / 8. /
                             _PI_ / _G_);
    const double Omega_r0 = 3.046 * 7. / 8. * pow(4. / 11., 4. / 3.) * Omega_g0;

    target = log(H0 / 0.05 * pow(Omega_r0, 0.5) * pow(2. / 100., 1. / 12.) *
                 pow(rho_end / rho_c0, 0.25));
  }

  /** - --> by starting from phi_start and integrating an approximate
      solution backward in time, try to estimate roughly a value close
      to phi_pivot but a bit smaller. This is done by trying to reach
      an amount of inflation equal to the requested one, minus the
      amount after phi_start, and plus
      primordial_inflation_extra_efolds efolds (default: two). Note
      that it is not aggressive to require two extra e-folds of
      inflation before the pivot, since the calculation of the spectrum
      in the observable range will require even more. */

  const double phi_try =
      primordial_inflation_evolve_background(start,
                                             amount_quantity,
                                             exp(amount(end) - target -
                                                 ppr->primordial_inflation_extra_efolds),
                                             true,
                                             backward)
          .phi;

  /** - --> check the total amount of inflation between phi_try and the end of inflation */

  const InflatonState early = on_attractor(phi_try);
  const InflatonState stop  = end_of_inflation(early);

  class_test(amount(stop) - amount(early) < target,
             "phi_try not small enough, log(aH_stop/aH_try) or log(a_stop/a_try) (depending on "
             "what you asked) is equal to %e instead of requested %e; must write here a loop to "
             "deal automatically with this situation (by decreasing phi_try iteratively), or "
             "must increase precision parameter primordial_inflation_extra_efolds",
             amount(stop) - amount(early),
             target);

  /** - --> go back to phi_try, and now find phi_pivot such that the amount
      of inflation between phi_pivot and the end of inflation is
      exactly the one requested. */
  const InflatonState pivot = primordial_inflation_evolve_background(early,
                                                                     amount_quantity,
                                                                     exp(amount(stop) - target),
                                                                     false,
                                                                     forward);

  if (ppm->primordial_verbose > 1) {
    printf(" (inflation stops in phi_stop = %e)\n", stop.phi);
    printf(" (reached phi_pivot=%e)\n", pivot.phi);

    /* - --> In verbose mode, check that phi_pivot is correct. Done by
       restarting from phi_pivot and going again till the end of
       inflation. */

    const InflatonState again = end_of_inflation(pivot);
    printf(" (from phi_pivot till the end, ln(aH_2/aH_1) = %e, ln(a_2/a_1) = %e)\n",
           log(aH(again) / aH(pivot)),
           again.lna - pivot.lna);
  }
  return pivot.phi;
}

/**
 * This routine reads the primordial spectrum from an external command,
 * and stores the tabulated values.
 * The sampling of the k's given by the external command is preserved.
 *
 * Author: Jesus Torrado (torradocacho@lorentz.leidenuniv.nl)
 * Date:   2013-12-20
 */

void PrimordialModule::primordial_external_spectrum_init() {
  /** Summary: */

  FILE* process;
  int n_data_guess;
  int n_data = 0;
  std::vector<double> k;
  std::vector<double> pks;
  std::vector<double> pkt;
  double this_k;
  double this_pks;
  double this_pkt = 0.0;
  int status;

  /** - Initialization */
  /* Prepare the data (with some initial size) */
  n_data_guess = 100;
  k.reserve(n_data_guess);
  pks.reserve(n_data_guess);
  if (ppt->has_tensors) {
    pkt.reserve(n_data_guess);
  }
  /* Prepare the command */
  /* If the command is just a "cat", no arguments need to be passed */
  std::string arguments;
  if (ppm->command.rfind("cat ", 0) == 0) {
    arguments = " ";
  }
  /* otherwise pass the list of arguments */
  else {
    char numbuf[256];  // scalar numeric scratch: 10 %g doubles fit easily
    snprintf(numbuf,
             sizeof(numbuf),
             " %g %g %g %g %g %g %g %g %g %g",
             ppm->custom1,
             ppm->custom2,
             ppm->custom3,
             ppm->custom4,
             ppm->custom5,
             ppm->custom6,
             ppm->custom7,
             ppm->custom8,
             ppm->custom9,
             ppm->custom10);
    arguments = numbuf;
  }
  /* write the actual command in a string */
  std::string command_with_arguments = ppm->command + " " + arguments;
  if (ppm->primordial_verbose > 0) {
    printf(" -> running: %s\n", command_with_arguments.c_str());
  }

  /** - Launch the command and retrieve the output */
  /* Launch the process */
  // external_Pk runs the user's own command by design.
  process = popen(command_with_arguments.c_str(), "r");  // NOLINT(bugprone-command-processor)
  class_test(process == nullptr,
             "The program failed to set the environment for the external command. Maybe you ran "
             "out of memory.");
  /* Read output and store it */
  std::string line;
  while (read_line(process, line)) {
    const int columns = ppt->has_tensors ? 3 : 2;
    class_test(sscanf(line.c_str(), "%lf %lf %lf", &this_k, &this_pks, &this_pkt) < columns,
               "line %d of the external primordial spectrum should hold %d numbers, but reads '%s'",
               n_data + 1,
               columns,
               line.c_str());
    /* Store */
    k.push_back(this_k);
    pks.push_back(this_pks);
    if (ppt->has_tensors) {
      pkt.push_back(this_pkt);
    }
    n_data++;
    /* Check ascending order of the k's */
    if ((n_data > 1) && (k[n_data - 1] <= k[n_data - 2])) {
      class_stop(
          "The k's are not strictly sorted in ascending order, "
          "as it is required for the calculation of the splines.\n");
    }
  }
  /* Close the process */
  status = pclose(process);
  class_test(status != 0.,
             "The attempt to launch the external command was unsuccessful. "
             "Try doing it by hand to check for errors.");
  class_test(n_data < 2,
             "The external command printed %d points of the primordial spectrum; at least 2 are "
             "needed.",
             n_data);
  /* Test limits of the k's */
  class_test(k[1] > perturbations_module_->k_min_,
             "Your table for the primordial spectrum does not have "
             "at least 2 points before the minimum value of k: %e . "
             "The splines interpolation would not be safe.",
             perturbations_module_->k_min_);
  class_test(k[n_data - 2] < perturbations_module_->k_max_,
             "Your table for the primordial spectrum does not have "
             "at least 2 points after the maximum value of k: %e . "
             "The splines interpolation would not be safe.",
             perturbations_module_->k_max_);

  /** - The CMB lensing source is continued past the last perturbation mode, and the spectra
        integrate it there, up to k_max_lensing_extrapolated. The table only has to cover the
        computed modes, so beyond its last point ln P is continued linearly in ln k, through
        the last two points, as the non-linear module does for its own tail. */
  if (ppt->k_max_lensing_extrapolated > k[n_data - 1]) {
    const double ln_k_step  = log(10.) / ppr->k_per_decade_primordial;
    const double ln_k_ratio = log(k[n_data - 1] / k[n_data - 2]);
    const double slope_s    = log(pks[n_data - 1] / pks[n_data - 2]) / ln_k_ratio;
    const double slope_t    = ppt->has_tensors ? log(pkt[n_data - 1] / pkt[n_data - 2]) / ln_k_ratio
                                               : 0.;
    const double k_last     = k[n_data - 1];
    const double pks_last   = pks[n_data - 1];
    const double pkt_last   = ppt->has_tensors ? pkt[n_data - 1] : 0.;
    for (int step = 1; k.back() < ppt->k_max_lensing_extrapolated; step++) {
      const double ln_k_over_k_last = step * ln_k_step;
      k.push_back(k_last * exp(ln_k_over_k_last));
      pks.push_back(pks_last * exp(slope_s * ln_k_over_k_last));
      if (ppt->has_tensors) {
        pkt.push_back(pkt_last * exp(slope_t * ln_k_over_k_last));
      }
      n_data++;
    }
  }

  /** - Store the read results into CLASS structures */
  lnk_size_ = n_data;
  /** - Make room */
  lnk_.resize(lnk_size_);
  lnpk_[perturbations_module_->index_md_scalars_].resize(lnk_size_);
  ddlnpk_[perturbations_module_->index_md_scalars_].resize(lnk_size_);
  if (ppt->has_tensors) {
    lnpk_[perturbations_module_->index_md_tensors_].resize(lnk_size_);
    ddlnpk_[perturbations_module_->index_md_tensors_].resize(lnk_size_);
  };
  /** - Store values */
  for (int index_k = 0; index_k < lnk_size_; index_k++) {
    lnk_[index_k]                                            = log(k[index_k]);
    lnpk_[perturbations_module_->index_md_scalars_][index_k] = log(pks[index_k]);
    if (ppt->has_tensors) {
      lnpk_[perturbations_module_->index_md_tensors_][index_k] = log(pkt[index_k]);
    }
  };
  /** - Tell CLASS that there are scalar (and tensor) modes */
  is_non_zero_[perturbations_module_->index_md_scalars_][perturbations_module_->index_ic_ad_] =
      true;
  if (ppt->has_tensors) {
    is_non_zero_[perturbations_module_->index_md_tensors_][perturbations_module_->index_ic_ten_] =
        true;
  }
}

OutputTable PrimordialModule::GetOutputTable() const {
  OutputTable table("primordial spectrum");
  table.ReserveRows(lnk_size_);
  for (int index_k = 0; index_k < lnk_size_; index_k++) {
    table.Set("k [1/Mpc]", exp(lnk_[index_k]));
    if (ppt->has_scalars) {
      table.Set("P_scalar(k)", exp(lnpk_[perturbations_module_->index_md_scalars_][index_k]));
    }
    if (ppt->has_tensors) {
      table.Set("P_tensor(k)", exp(lnpk_[perturbations_module_->index_md_tensors_][index_k]));
    }
    table.EndRow();
  }
  return table;
}

namespace {
// Euler's constant and ln 2, with numpy's digits (classy used numpy.math's EULER and LOGE2).
constexpr double kEulerGamma = 0.577215664901532860606512090082402431;
constexpr double kLogOf2     = 0.693147180559945309417232121458176568;

/** The slow-roll parameters epsilon_1, epsilon_2 and epsilon_2 epsilon_3 from r, n_s and
 *  alpha_s at the pivot scale, to second order. */
struct SlowRoll {
  double eps1;
  double eps2;
  double eps23;
};

SlowRoll SlowRollParameters(const PrimordialModule& m) {
  const double r       = m.r_;
  const double n_s     = m.n_s_;
  const double alpha_s = m.alpha_s_;
  const double C       = kEulerGamma + kLogOf2 - 2.0;
  SlowRoll sr{};
  sr.eps1  = r * (1. / 16. + C / 16. * (r / 8. + n_s - 1.));
  sr.eps2  = -n_s + 1. + C * alpha_s - r * (1. / 8. + 1. / 8. * (n_s - 1.) * (C - 1.5)) -
             (r / 8.) * (r / 8.) * (C - 1.);
  sr.eps23 = 1. / 8. * (r * r / 8. + (n_s - 1.) * r - 8. * alpha_s);
  return sr;
}
}  // namespace

const DerivedParameterTable<PrimordialModule>& PrimordialModule::DerivedParameters() {
  using M = PrimordialModule;
  // Each value is what classy computed before these moved here, in the same order of
  // operations.
  static const DerivedParameterTable<M> table = {
      {"A_s", [](const M& m) { return m.A_s_; }},
      {"ln10^{10}A_s", [](const M& m) { return std::log(1.e10 * m.A_s_); }},
      {"n_s", [](const M& m) { return m.n_s_; }},
      {"alpha_s", [](const M& m) { return m.alpha_s_; }},
      {"beta_s", [](const M& m) { return m.beta_s_; }},
      {"r", [](const M& m) { return m.r_; }},  // at the pivot scale
      {"r_0002",                               // at k = 0.002/Mpc
       [](const M& m) {
         const double ratio = 0.002 / m.ppm->k_pivot;
         return m.r_ * std::pow(ratio, m.n_t_ - m.n_s_ - 1 + 0.5 * m.alpha_s_ * std::log(ratio));
       }},
      {"n_t", [](const M& m) { return m.n_t_; }},
      {"alpha_t", [](const M& m) { return m.alpha_t_; }},
      {"V_0", [](const M& m) { return m.ppm->V0; }},
      {"V_1", [](const M& m) { return m.ppm->V1; }},
      {"V_2", [](const M& m) { return m.ppm->V2; }},
      {"V_3", [](const M& m) { return m.ppm->V3; }},
      {"V_4", [](const M& m) { return m.ppm->V4; }},
      {"epsilon_V",
       [](const M& m) {
         const SlowRoll sr = SlowRollParameters(m);
         const double f    = (1. - sr.eps1 / 3. + sr.eps2 / 6.) / (1. - sr.eps1 / 3.);
         return sr.eps1 * (f * f);
       }},
      {"eta_V",
       [](const M& m) {
         const SlowRoll sr = SlowRollParameters(m);
         return (2. * sr.eps1 - sr.eps2 / 2. - 2. / 3. * (sr.eps1 * sr.eps1) +
                 5. / 6. * sr.eps1 * sr.eps2 - sr.eps2 * sr.eps2 / 12. - sr.eps23 / 6.) /
                (1. - sr.eps1 / 3.);
       }},
      {"ksi_V^2",
       [](const M& m) {
         const SlowRoll sr = SlowRollParameters(m);
         const double d    = 1. - sr.eps1 / 3.;
         return 2. * (1. - sr.eps1 / 3. + sr.eps2 / 6.) *
                (2. * (sr.eps1 * sr.eps1) - 3. / 2. * sr.eps1 * sr.eps2 + sr.eps23 / 4.) / (d * d);
       }},
      {"phi_min", [](const M& m) { return m.phi_min_; }},
      {"phi_max", [](const M& m) { return m.phi_max_; }},
  };
  return table;
}
