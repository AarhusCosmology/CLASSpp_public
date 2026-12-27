/** @file lensing_module.cpp
 * Computes lensed CMB power spectra from unlensed spectra using the full-sky
 * method of Challinor and Lewis for the lifetime of a LensingModule instance.
 */

#include "lensing_module.h"

#include <algorithm>
#include <array>
#include <numeric>

#include "errors.h"
#include "quadrature.h"
#include "spectra_module.h"
#include "thread_pool.h"
#include "wigner_d.h"

/**
 * Anisotropy power spectra \f$ C_l\f$'s for all types, modes and initial conditions.
 * SO FAR: ONLY SCALAR
 *
 * This routine evaluates all the lensed \f$ C_l\f$'s at a given value of l by
 * picking it in the pre-computed table. When relevant, it also
 * sums over all initial conditions for each mode, and over all modes.
 *
 * This function can be called from whatever module at whatever time,
 * valid for the lifetime of the module instance.
 *
 */

LensingModule::LensingModule(InputModulePtr input_module, SpectraModulePtr spectra_module)
    : BaseModule(std::move(input_module)), spectra_module_(std::move(spectra_module)) {
  lensing_init();
}

LensingModule::~LensingModule() = default;

std::map<std::string, std::vector<double>> LensingModule::cl_output(int lmax) const {
  class_test_severe(!ple->has_lensed_cls,
                    "No lensed Cls were computed. Add 'lCl' to the list of outputs and set "
                    "'lensing' to 'yes'.");
  class_test_severe((lmax > l_lensed_max_) || (lmax < 0),
                    "Error: lmax = %d is outside the allowed range [0, %d]\n",
                    lmax,
                    l_lensed_max_);
  std::vector<int> l_values(std::max(lmax - 1, 0));
  std::iota(l_values.begin(), l_values.end(), 2);
  auto output = cl_output_at_l_values(l_values);
  if (lmax == 0) {
    for (auto& [name, values] : output) {
      values.resize(1); /* the columns always start with l = 0 and 1 */
    }
  }
  return output;
}

std::map<std::string, std::vector<double>> LensingModule::cl_output_computed() const {
  std::vector<int> l_values;
  for (int index_l = 0; index_l < l_size_; ++index_l) {
    double ell = l_[index_l];
    if (ell > l_lensed_max_) {
      break;
    }
    l_values.push_back(ell);
  }
  return cl_output_at_l_values(l_values);
}

std::map<std::string, std::vector<double>> LensingModule::cl_output_at_l_values(
    const std::vector<int>& l_values) const {
  class_test_severe(!ple->has_lensed_cls, "No lensed Cls was computed, adjust your inputs.\n");

  std::map<std::string, int> index_map;

  if (has_tt_) {
    index_map["tt"] = index_lt_tt_;
  }
  if (has_ee_) {
    index_map["ee"] = index_lt_ee_;
  }
  if (has_te_) {
    index_map["te"] = index_lt_te_;
  }
  if (has_bb_) {
    index_map["bb"] = index_lt_bb_;
  }
  if (has_pp_) {
    index_map["pp"] = index_lt_pp_;
  }
  if (has_tp_) {
    index_map["tp"] = index_lt_tp_;
  }

  // Create vectors for fast iteration in nested loop below.
  std::vector<std::vector<double>> data_vectors;
  std::vector<int> indices;
  std::vector<std::string> keys;

  for (const auto& element : index_map) {
    data_vectors.emplace_back(l_values.size() + 2, 0.0);
    indices.push_back(element.second);
    keys.push_back(element.first);
  }

  std::vector<double> cl_lensed(lt_size_);
  for (int index_l = 0; index_l < l_values.size(); ++index_l) {
    lensing_cl_at_l(l_values[index_l], cl_lensed.data());
    for (int i = 0; i < data_vectors.size(); ++i) {
      data_vectors[i][index_l + 2] = cl_lensed[indices[i]];
    }
  }
  // Now move vectors into map. We could have created the vectors inside the map directly, but that would
  // lead to many unnecessary map-lookups in the l-loop above.
  std::map<std::string, std::vector<double>> output;
  for (int i = 0; i < data_vectors.size(); ++i) {
    output[keys[i]] = std::move(data_vectors[i]);
  }
  std::vector<double> ell = {0.0, 1.0};
  ell.insert(ell.end(), l_values.begin(), l_values.end());
  output["ell"] = std::move(ell);
  return output;
}

void LensingModule::lensing_cl_at_l(int l, double* cl_lensed) const {
  class_test(l > l_lensed_max_,
             "you asked for lensed Cls at l=%d, they were computed only up to l=%d, you should "
             "increase l_max_scalars or decrease the precision parameter delta_l_max",
             l,
             l_lensed_max_);

  int last_index;
  array_interpolate_spline(l_.data(),
                           l_size_,
                           cl_lens_.data(),
                           ddcl_lens_.data(),
                           lt_size_,
                           l,
                           &last_index,
                           cl_lensed,
                           lt_size_);
  for (const auto& [index_lt, spline] : acoustic_) {
    cl_lensed[index_lt] = spline(l);
  }

  /* set to zero for the types such that l<l_max */
  for (int index_lt = 0; index_lt < lt_size_; index_lt++) {
    if (l > l_max_lt_[index_lt]) {
      cl_lensed[index_lt] = 0.;
    }
  }
}

/**
 * This routine initializes the lensing structure (in particular,
 * computes table of lensed anisotropy spectra \f$ C_l^{X} \f$)
 */

void LensingModule::lensing_init() {
  /** Summary: */

  /** - check that we really want to compute at least one spectrum */

  if (!ple->has_lensed_cls) {
    if (ple->lensing_verbose > 0) {
      printf("No lensing requested. Lensing module skipped.\n");
    }
    return;
  }
  if (ple->lensing_verbose > 0) {
    printf("Computing lensed spectra ");
    if (ppr->accurate_lensing) {
      printf("(accurate mode)\n");
    }
    else {
      printf("(fast mode)\n");
    }
  }

  /** - initialize indices and allocate some of the arrays in the
      lensing structure */

  lensing_indices();

  /** - put all precision variables hare; will be stored later in precision structure */
  /** - Last element in \f$ \mu \f$ will be for \f$ \mu=1 \f$, needed for sigma2.
      The rest will be chosen as roots of a Gauss-Legendre quadrature **/

  int num_mu;
  if (ppr->accurate_lensing) {
    num_mu  = (l_unlensed_max_ + ppr->num_mu_minus_lmax); /* Must be even ?? CHECK */
    num_mu += num_mu % 2;                                 /* Force it to be even */
  }
  else {
    /* two nodes per multipole over [0,pi], of which this mode uses 1/16; at least 32, so that the
       taper and the end correction below act on different nodes at a very small l_max */
    num_mu = std::max(32, (l_unlensed_max_ * 2) / 16);
  }
  /** - allocate array of \f$ \mu \f$ values, as well as quadrature weights */

  std::vector<double> mu(num_mu);
  /* Reserve last element of mu for mu=1, needed for sigma2 */
  mu[num_mu - 1] = 1.0;

  std::vector<double> w8(num_mu - 1);

  if (ppr->accurate_lensing) {
    QuadratureRule rule = GaussLegendre(num_mu - 1, ppr->tol_gauss_legendre);
    std::copy(rule.x.begin(), rule.x.end(), mu.begin());
    w8 = std::move(rule.w);
  }
  else {
    /* Equidistant sum over theta on [0,pi/16], of the difference with the unlensed correlation
       functions. Its two ends need care:
       - the difference is small but not zero at pi/16. Cut off there, it rings in l: up to 2% in the
         lensed TT at 3500 < l < 5000. The last taper_width radians are weighted down to zero with
         two continuous derivatives instead (as in CAMB's CorrFuncFullSkyApodized).
       - at theta = 0 the integrand is odd, a theta^3 + b theta^5 + ..., and the sum is off by the
         Euler-Maclaurin terms h^4 a/120 - h^6 b/252 + ... The factors on the first five weights
         cancel these up to theta^11: they are 1 + c_i, with sum_i c_i i^p = B_(p+1)/(p+1) for
         p = 3, 5, 7, 9, 11 (B: Bernoulli numbers). */
    constexpr double taper_width = 0.03;
    constexpr std::array<double, 5> end_correction{-1.7472192962644351e-02,
                                                   1.6917082678491410e-03,
                                                   -2.0525556022827848e-04,
                                                   1.9955654204579470e-05,
                                                   -1.0405460512934058e-06};

    const double theta_max   = _PI_ / 16.;
    const double delta_theta = theta_max / static_cast<double>(num_mu - 1);
    for (int index_mu = 0; index_mu < num_mu - 1; index_mu++) {
      const double theta = (index_mu + 1) * delta_theta;
      const double x     = std::min(1., (theta_max - theta) / taper_width);
      const double taper = x * x * x * (10. + x * (-15. + x * 6.));

      mu[index_mu] = cos(theta);
      w8[index_mu] = sin(theta) * delta_theta * taper; /* We integrate on mu */
      if (index_mu < static_cast<int>(end_correction.size())) {
        w8[index_mu] *= 1. + end_correction[index_mu];
      }
    }
  }

  /** - Locally store unlensed temperature \f$ cl_{tt}\f$ and potential \f$ cl_{pp}\f$ spectra **/
  std::vector<double> cl_tt(l_unlensed_max_ + 1);
  std::vector<double> cl_te;
  if (has_te_) {
    cl_te.resize(l_unlensed_max_ + 1);
  }
  std::vector<double> cl_ee;
  std::vector<double> cl_bb;
  if (has_ee_ || has_bb_) {
    cl_ee.resize(l_unlensed_max_ + 1);
    cl_bb.resize(l_unlensed_max_ + 1);
  }
  std::vector<double> cl_pp(l_unlensed_max_ + 1);

  SpectraModule::ClAtL cl_at_l;
  for (int l = 2; l <= l_unlensed_max_; l++) {
    spectra_module_->spectra_cl_at_l(l, cl_at_l);
    const std::vector<double>& cl_unlensed = cl_at_l.total;
    /* lensed EE and BB can be requested without TT (output = pCl,lCl): index_lt_tt_ is then unset */
    if (has_tt_) {
      cl_tt[l] = cl_unlensed[index_lt_tt_];
    }
    cl_pp[l] = cl_unlensed[index_lt_pp_];
    if (has_te_) {
      cl_te[l] = cl_unlensed[index_lt_te_];
    }
    if (has_ee_ || has_bb_) {
      cl_ee[l] = cl_unlensed[index_lt_ee_];
      cl_bb[l] = cl_unlensed[index_lt_bb_];
    }
  }

  std::vector<double> sqrt1(l_unlensed_max_ + 1);
  std::vector<double> sqrt2(l_unlensed_max_ + 1);
  std::vector<double> sqrt3(l_unlensed_max_ + 1);
  std::vector<double> sqrt4(l_unlensed_max_ + 1);
  std::vector<double> sqrt5(l_unlensed_max_ + 1);
  for (int l = 2; l <= l_unlensed_max_; l++) {
    double ll = static_cast<double>(l);
    sqrt1[l]  = sqrt((ll + 2) * (ll + 1) * ll * (ll - 1));
    sqrt2[l]  = sqrt((ll + 2) * (ll - 1));
    sqrt3[l]  = sqrt((ll + 3) * (ll - 2));
    sqrt4[l]  = sqrt((ll + 4) * (ll + 3) * (ll - 2.) * (ll - 3));
    sqrt5[l]  = sqrt(ll * (ll + 1));
  }

  /** - \f$ Cgl(\mu=1) \f$, the point sigma2\f$(\mu)\f$ = Cgl(1) - Cgl(\f$\mu\f$) is measured from */
  double Cgl_at_1 = 0.;
  {
    wigner::Nodes mu_at_1{};
    mu_at_1.fill(mu[num_mu - 1]);
    std::vector<double> d11_at_1(static_cast<size_t>(l_unlensed_max_ + 1) * wigner::kChunk);
    wigner::D(1, 1, mu_at_1, l_unlensed_max_, d11_at_1.data());
    for (int l = 2; l <= l_unlensed_max_; l++) {
      Cgl_at_1 += (2. * l + 1.) * l * (l + 1.) * cl_pp[l] *
                  d11_at_1[static_cast<size_t>(l) * wigner::kChunk];
    }
    Cgl_at_1 /= 4. * _PI_;
  }

  /** - Lensed correlation functions and their transform back to multipoles, streamed over \f$ \mu \f$.

      Both steps need every Wigner \f$ d^l_{mm'}(\mu) \f$ at every node and multipole, for up to
      twelve (m,m') pairs. Tabulated all at once that is 12 x num_mu x l_max doubles -- 12 GB at
      the l_max ~ 11000 a high-l CMB likelihood needs, with accurate_lensing's num_mu ~ l_max.
      Neither step needs more than a few nodes at a time, so the nodes are cut into chunks of
      wigner::kChunk: a task tabulates the d-functions of its chunk only, as d[l][node], forms the
      correlation functions there, and adds the chunk's share of the Gauss-Legendre (or Riemann)
      sum into that chunk's own row of partial sums. The partial sums are then added in chunk
      order. Chunks, not threads, are the unit of summation, so the result does not depend on the
      number of threads. Every loop runs over the nodes of the chunk innermost, so that the
      recurrences and the sums over l are vectorised across nodes; each node's sums still add
      their terms in increasing l. */

  const int num_nodes  = num_mu - 1; /* the last mu (=1) only serves Cgl_at_1 */
  const int num_chunks = (num_nodes + wigner::kChunk - 1) / wigner::kChunk;
  const int row_size   = l_unlensed_max_ + 1;

  std::vector<double> partial_tt;
  std::vector<double> partial_te;
  std::vector<double> partial_p;
  std::vector<double> partial_m;
  if (has_tt_) {
    partial_tt.assign(static_cast<size_t>(num_chunks) * l_size_, 0.0);
  }
  if (has_te_) {
    partial_te.assign(static_cast<size_t>(num_chunks) * l_size_, 0.0);
  }
  if (has_ee_ || has_bb_) {
    partial_p.assign(static_cast<size_t>(num_chunks) * l_size_, 0.0);
    partial_m.assign(static_cast<size_t>(num_chunks) * l_size_, 0.0);
  }

  const int num_d = 4 + (has_te_ ? 3 : 0) + ((has_ee_ || has_bb_) ? 5 : 0);

  /* One task per thread, each walking its own stride of chunks with one reused buffer. */
  auto process_chunks = [&](int first_chunk, int stride) {
    std::vector<double> buf(static_cast<size_t>(num_d) * row_size * wigner::kChunk);
    int next_d  = 0;
    auto table  = [&]() { return &buf[static_cast<size_t>(next_d++) * row_size * wigner::kChunk]; };
    double* d00 = table();
    double* d11 = table();
    double* d1m1 = table();
    double* d2m2 = table();
    double* d20  = nullptr;
    double* d3m1 = nullptr;
    double* d4m2 = nullptr;
    double* d22  = nullptr;
    double* d31  = nullptr;
    double* d3m3 = nullptr;
    double* d40  = nullptr;
    double* d4m4 = nullptr;
    if (has_te_) {
      d20  = table();
      d3m1 = table();
      d4m2 = table();
    }
    if (has_ee_ || has_bb_) {
      d22  = table();
      d31  = table();
      d3m3 = table();
      d40  = table();
      d4m4 = table();
    }
    /* element (l, node) of a table */
    auto at = [](const double* d, int l, int j) {
      return d[static_cast<size_t>(l) * wigner::kChunk + j];
    };

    for (int index_chunk = first_chunk; index_chunk < num_chunks; index_chunk += stride) {
      const int mu_first = index_chunk * wigner::kChunk;
      const int n        = std::min(wigner::kChunk, num_nodes - mu_first);

      /* the last chunk is padded with copies of its last node, whose results are not used */
      wigner::Nodes mu_chunk{};
      for (int j = 0; j < wigner::kChunk; j++) {
        mu_chunk[j] = mu[mu_first + std::min(j, n - 1)];
      }

      /** - --> Wigner d-functions of this chunk, computed by recurrence in l */
      wigner::D(0, 0, mu_chunk, l_unlensed_max_, d00);
      wigner::D(1, 1, mu_chunk, l_unlensed_max_, d11);
      wigner::D(1, -1, mu_chunk, l_unlensed_max_, d1m1);
      wigner::D(2, -2, mu_chunk, l_unlensed_max_, d2m2);
      if (has_te_) {
        wigner::D(2, 0, mu_chunk, l_unlensed_max_, d20);
        wigner::D(3, -1, mu_chunk, l_unlensed_max_, d3m1);
        wigner::D(4, -2, mu_chunk, l_unlensed_max_, d4m2);
      }
      if (has_ee_ || has_bb_) {
        wigner::D(2, 2, mu_chunk, l_unlensed_max_, d22);
        wigner::D(3, 1, mu_chunk, l_unlensed_max_, d31);
        wigner::D(3, -3, mu_chunk, l_unlensed_max_, d3m3);
        wigner::D(4, 0, mu_chunk, l_unlensed_max_, d40);
        wigner::D(4, -4, mu_chunk, l_unlensed_max_, d4m4);
      }

      /** - --> Cgl(\f$\mu\f$), Cgl2(\f$\mu\f$) and sigma2(\f$\mu\f$) at the nodes of the chunk */
      wigner::Nodes Cgl{};
      wigner::Nodes Cgl2{};
      for (int l = 2; l <= l_unlensed_max_; l++) {
        for (int j = 0; j < wigner::kChunk; j++) {
          Cgl[j]  += (2. * l + 1.) * l * (l + 1.) * cl_pp[l] * at(d11, l, j);
          Cgl2[j] += (2. * l + 1.) * l * (l + 1.) * cl_pp[l] * at(d1m1, l, j);
        }
      }
      wigner::Nodes sigma2{};
      for (int j = 0; j < wigner::kChunk; j++) {
        Cgl[j]    /= 4. * _PI_;
        Cgl2[j]   /= 4. * _PI_;
        sigma2[j]  = Cgl_at_1 - Cgl[j];
      }

      /** - --> ksi (TT), ksiX (TE), ksip and ksim (EE, BB) at the nodes of the chunk */
      wigner::Nodes ksi{};
      wigner::Nodes ksiX{};
      wigner::Nodes ksip{};
      wigner::Nodes ksim{};

      /* exp(-l(l+1) sigma2/4) by recurrence in l, which unlike a call of exp() vectorises: it grows
         by the factor exp(-l sigma2/2), and that by the factor exp(-sigma2/2). Both factors are
         close to 1 and are kept as their difference from 1: the rounding error of exp(-sigma2/2)
         itself would enter l^2/2 times. */
      wigner::Nodes gauss{};
      wigner::Nodes step_minus_one{};       /* exp(-l sigma2/2) - 1 */
      wigner::Nodes first_step_minus_one{}; /* exp(-sigma2/2) - 1 */
      for (int j = 0; j < wigner::kChunk; j++) {
        first_step_minus_one[j] = expm1(-0.5 * sigma2[j]);
        step_minus_one[j]       = first_step_minus_one[j];
        gauss[j]                = exp(-0.5 * sigma2[j]); /* l = 1 */
      }

      for (int l = 2; l <= l_unlensed_max_; l++) {
        double ll = static_cast<double>(l);

        for (int j = 0; j < wigner::kChunk; j++) {
          step_minus_one[j] += first_step_minus_one[j] * (1. + step_minus_one[j]);
          gauss[j]          += gauss[j] * step_minus_one[j];
        }

        double fac  = ll * (ll + 1) / 4.;
        double fac1 = (2 * ll + 1) / (4. * _PI_);

        for (int j = 0; j < wigner::kChunk; j++) {
          /* In the following we will keep terms of the form (sigma2)^k*(Cgl2)^m
             with k+m <= 2 */

          double X_000  = gauss[j];
          double X_p000 = -fac * X_000;
          /* X_220 = 0.25*sqrt1[l] * exp(-(fac-0.5)*sigma2); */
          double X_220 = 0.25 * sqrt1[l] * X_000; /* Order 0 */
          /* next 5 lines useless, but avoid compiler warning 'may be used uninitialized' */
          double X_242  = 0.;
          double X_132  = 0.;
          double X_121  = 0.;
          double X_p022 = 0.;
          double X_022  = 0.;

          if (has_te_ || has_ee_ || has_bb_) {
            /* X_022 = exp(-(fac-1.)*sigma2); */
            X_022  = X_000 * (1 + sigma2[j] * (1 + 0.5 * sigma2[j])); /* Order 2 */
            X_p022 = -(fac - 1.) * X_022; /* Old versions were missing the
            minus sign in this line, which introduced a very small error
            on the high-l C_l^TE lensed spectrum [credits for bug fix:
            Selim Hotinli] */

            /* X_242 = 0.25*sqrt4[l] * exp(-(fac-5./2.)*sigma2); */
            X_242 = 0.25 * sqrt4[l] * X_000; /* Order 0 */
            if (has_ee_ || has_bb_) {
              /* X_121 = - 0.5*sqrt2[l] * exp(-(fac-2./3.)*sigma2);
                 X_132 = - 0.5*sqrt3[l] * exp(-(fac-5./3.)*sigma2); */
              X_121 = -0.5 * sqrt2[l] * X_000 * (1 + 2. / 3. * sigma2[j]); /* Order 1 */
              X_132 = -0.5 * sqrt3[l] * X_000 * (1 + 5. / 3. * sigma2[j]); /* Order 1 */
            }
          }

          if (has_tt_) {
            double res = fac1 * cl_tt[l];

            double lens = (X_000 * X_000 * at(d00, l, j) +
                           X_p000 * X_p000 * at(d1m1, l, j) * Cgl2[j] * 8. / (ll * (ll + 1)) +
                           (X_p000 * X_p000 * at(d00, l, j) + X_220 * X_220 * at(d2m2, l, j)) *
                               Cgl2[j] * Cgl2[j]);
            if (!ppr->accurate_lensing) {
              /* Remove unlensed correlation function */
              lens -= at(d00, l, j);
            }
            res    *= lens;
            ksi[j] += res;
          }

          if (has_te_) {
            double resX = fac1 * cl_te[l];

            double lens = (X_022 * X_000 * at(d20, l, j) +
                           Cgl2[j] * 2. * X_p000 / sqrt5[l] *
                               (X_121 * at(d11, l, j) + X_132 * at(d3m1, l, j)) +
                           0.5 * Cgl2[j] * Cgl2[j] *
                               ((2. * X_p022 * X_p000 + X_220 * X_220) * at(d20, l, j) +
                                X_220 * X_242 * at(d4m2, l, j)));
            if (!ppr->accurate_lensing) {
              lens -= at(d20, l, j);
            }
            resX    *= lens;
            ksiX[j] += resX;
          }

          if (has_ee_ || has_bb_) {
            double resp = fac1 * (cl_ee[l] + cl_bb[l]);
            double resm = fac1 * (cl_ee[l] - cl_bb[l]);

            double lensp = (X_022 * X_022 * at(d22, l, j) +
                            2. * Cgl2[j] * X_132 * X_121 * at(d31, l, j) +
                            Cgl2[j] * Cgl2[j] *
                                (X_p022 * X_p022 * at(d22, l, j) + X_242 * X_220 * at(d40, l, j)));

            double lensm = (X_022 * X_022 * at(d2m2, l, j) +
                            Cgl2[j] *
                                (X_121 * X_121 * at(d1m1, l, j) + X_132 * X_132 * at(d3m3, l, j)) +
                            0.5 * Cgl2[j] * Cgl2[j] *
                                (2. * X_p022 * X_p022 * at(d2m2, l, j) +
                                 X_220 * X_220 * at(d00, l, j) + X_242 * X_242 * at(d4m4, l, j)));
            if (!ppr->accurate_lensing) {
              lensp -= at(d22, l, j);
              lensm -= at(d2m2, l, j);
            }
            resp    *= lensp;
            resm    *= lensm;
            ksip[j] += resp;
            ksim[j] += resm;
          }
        }
      }

      /** - --> this chunk's share of the transform back to the lensed \f$ C_l\f$'s */
      const size_t offset = static_cast<size_t>(index_chunk) * l_size_;
      for (int index_l = 0; index_l < l_size_; index_l++) {
        const int l = static_cast<int>(l_[index_l]);
        for (int j = 0; j < n; j++) {
          const int index_mu = mu_first + j;
          if (has_tt_) {
            partial_tt[offset + index_l] += ksi[j] * at(d00, l, j) * w8[index_mu];
          }
          if (has_te_) {
            partial_te[offset + index_l] += ksiX[j] * at(d20, l, j) * w8[index_mu];
          }
          if (has_ee_ || has_bb_) {
            partial_p[offset + index_l] += ksip[j] * at(d22, l, j) * w8[index_mu];
            partial_m[offset + index_l] += ksim[j] * at(d2m2, l, j) * w8[index_mu];
          }
        }
      }
    }
  };

  const int num_tasks = std::max(1, std::min(static_cast<int>(pba->number_of_threads), num_chunks));
  Tools::TaskSystem task_system(num_tasks);
  std::vector<std::future<void>> tasks;
  for (int index_task = 0; index_task < num_tasks; index_task++) {
    tasks.push_back(
        task_system.AsyncTask([&, index_task]() { process_chunks(index_task, num_tasks); }));
  }
  for (auto& task : tasks) {
    task.get();
  }

  /** - compute lensed \f$ C_l\f$'s by adding up the chunks' partial sums, in chunk order */
  for (int index_l = 0; index_l < l_size_; index_l++) {
    double cltt = 0.;
    double clte = 0.;
    double clp  = 0.;
    double clm  = 0.;
    for (int index_chunk = 0; index_chunk < num_chunks; index_chunk++) {
      const size_t index = static_cast<size_t>(index_chunk) * l_size_ + index_l;
      if (has_tt_) {
        cltt += partial_tt[index];
      }
      if (has_te_) {
        clte += partial_te[index];
      }
      if (has_ee_ || has_bb_) {
        clp += partial_p[index];
        clm += partial_m[index];
      }
    }
    /* the fast mode transforms the difference with the unlensed correlation functions: add the
       unlensed spectra back */
    const int l           = static_cast<int>(l_[index_l]);
    const double unlensed = ppr->accurate_lensing ? 0. : 1.;
    double* cl_lens_at_l  = &cl_lens_[index_l * lt_size_];
    if (has_tt_) {
      cl_lens_at_l[index_lt_tt_] = cltt * 2.0 * _PI_ + unlensed * cl_tt[l];
    }
    if (has_te_) {
      cl_lens_at_l[index_lt_te_] = clte * 2.0 * _PI_ + unlensed * cl_te[l];
    }
    if (has_ee_ || has_bb_) {
      cl_lens_at_l[index_lt_ee_] = (clp + clm) * _PI_ + unlensed * cl_ee[l];
      cl_lens_at_l[index_lt_bb_] = (clp - clm) * _PI_ + unlensed * cl_bb[l];
    }
  }

  /** - spline computed \f$ C_l\f$'s in view of interpolation */

  array_spline_table_lines(l_.data(),
                           l_size_,
                           cl_lens_.data(),
                           lt_size_,
                           ddcl_lens_.data(),
                           _SPLINE_EST_DERIV_);

  /** - the lensed TT, EE and TE still oscillate with the acoustic peaks: interpolated like the
      unlensed ones (SpectraModule::spectra_cls) */
  for (const int index_lt : {index_lt_tt_, index_lt_ee_, index_lt_te_}) {
    if ((index_lt >= 0) && AcousticSpline::Applies(l_.data(),
                                                   l_size_,
                                                   cl_lens_.data() + index_lt,
                                                   lt_size_,
                                                   spectra_module_->acoustic_omega_)) {
      acoustic_.emplace_back(index_lt,
                             AcousticSpline(l_.data(),
                                            l_size_,
                                            cl_lens_.data() + index_lt,
                                            lt_size_,
                                            spectra_module_->acoustic_omega_));
    }
  }

  /** - Exit **/
}

/**
 * This routine defines indices and allocates tables in the lensing structure
 */

void LensingModule::lensing_indices() {
  /* indices of all Cl types (lensed and unlensed) */

  has_tt_      = spectra_module_->has_tt_;
  index_lt_tt_ = spectra_module_->index_ct_tt_;
  has_ee_      = spectra_module_->has_ee_;
  index_lt_ee_ = spectra_module_->index_ct_ee_;
  has_te_      = spectra_module_->has_te_;
  index_lt_te_ = spectra_module_->index_ct_te_;
  has_bb_      = spectra_module_->has_bb_;
  index_lt_bb_ = spectra_module_->index_ct_bb_;
  has_pp_      = spectra_module_->has_pp_;
  index_lt_pp_ = spectra_module_->index_ct_pp_;
  has_tp_      = spectra_module_->has_tp_;
  index_lt_tp_ = spectra_module_->index_ct_tp_;

  lt_size_ = spectra_module_->ct_size_;

  /* number of multipoles */

  l_unlensed_max_ = spectra_module_->l_max_tot_;

  l_lensed_max_ = l_unlensed_max_ - ppr->delta_l_max;

  int index_l;
  for (index_l = 0;
       (index_l < spectra_module_->l_size_max_) && (spectra_module_->l_[index_l] <= l_lensed_max_);
       index_l++) {
    ;
  }

  /* two more points where there are any, in order to be able to interpolate till l_lensed_max_ */
  l_size_ = std::min(index_l + 2, spectra_module_->l_size_max_);

  l_.resize(l_size_);

  for (index_l = 0; index_l < l_size_; index_l++) {
    l_[index_l] = spectra_module_->l_[index_l];
  }

  /* allocate table where results will be stored */

  cl_lens_.resize(l_size_ * lt_size_);

  ddcl_lens_.resize(l_size_ * lt_size_);

  /* fill with unlensed cls */

  SpectraModule::ClAtL cl_at_l;
  for (index_l = 0; index_l < l_size_; index_l++) {
    spectra_module_->spectra_cl_at_l(l_[index_l], cl_at_l);
    std::copy(cl_at_l.total.begin(), cl_at_l.total.end(), cl_lens_.begin() + index_l * lt_size_);
  }

  /* we want to output Cl_lensed up to the same l_max as Cl_unlensed
     (even if a number delta_l_max of extra values of l have been used
     internally for more accurate results). Notable exception to the
     above rule: ClBB_lensed(scalars) must be outputed at least up to the same l_max as
     ClEE_unlensed(scalars) (since ClBB_unlensed is null for scalars)
  */

  l_max_lt_.resize(lt_size_);
  for (int index_lt = 0; index_lt < lt_size_; index_lt++) {
    l_max_lt_[index_lt] = 0;
    for (int index_md = 0; index_md < spectra_module_->md_size_; index_md++) {
      l_max_lt_[index_lt] = std::max(l_max_lt_[index_lt],
                                     spectra_module_->l_max_ct_[index_md][index_lt]);

      if ((has_bb_) && (has_ee_) && (index_lt == index_lt_bb_)) {
        l_max_lt_[index_lt] = std::max(l_max_lt_[index_lt],
                                       spectra_module_->l_max_ct_[index_md][index_lt_ee_]);
      }
    }
  }
}
