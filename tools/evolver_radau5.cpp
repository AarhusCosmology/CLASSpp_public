#include "evolver_radau5.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

#include "common.h"
#include "dense_lu.h"
#include "evolver_ndf15.h" /* numjac and its workspace */
#include "nonfinite.h"

namespace {

using Complex = std::complex<double>;

/* Radau IIA(5) in the form that splits the 3n system: T^-1 A^-1 T is gamma in the first
   block and [[alpha, -beta], [beta, alpha]] in the second, the real form of
   alpha + i beta (Hairer & Wanner II, section IV.8). Row-major. Checked
   numerically against the Butcher matrix: T T^-1 = 1 to rounding and T^-1 A^-1 T has that
   form with the constants below (spec, section "Constants"). */
constexpr double kSqrt6   = 2.449489742783178098197284074705891;
constexpr double kTinv[9] = {4.178718591551904727,
                             0.327682820761062387,
                             0.523376445499449548,
                             0.502872634945786876,
                             -2.571926949855605429,
                             0.596039204828224925,
                             -4.17871859155190473,
                             -0.327682820761062387,
                             0.476623554500550452};
constexpr double kT[9]    = {0.09443876248897524149,
                             0.03002919410514742449,
                             -0.1412552950209542084,
                             0.250213122965333311,
                             -0.382942112757261938,
                             0.204129352293799932,
                             1.0,
                             0.0,
                             1.0};
constexpr double kC[3]    = {(4.0 - kSqrt6) / 10.0, (4.0 + kSqrt6) / 10.0, 1.0};
/* The embedded error estimate's weights on the stages. */
constexpr double kE[3] = {(-13.0 - 7.0 * kSqrt6) / 3.0, (-13.0 + 7.0 * kSqrt6) / 3.0, -1.0 / 3.0};
/* gamma = 3 - 3^(1/3) + 3^(2/3), alpha + i beta = (6 + 3^(1/3) - 3^(2/3))/2
   + i 3^(1/6) (3 + 3^(2/3))/2: the eigenvalues of A^-1. */
constexpr double kGamma = 3.637834252744495732;
constexpr double kAlpha = 2.681082873627752134;
constexpr double kBeta  = 3.050430199247410569;

constexpr int kNewtonMaxIterations = 10;
/* Jacobian reuse: Hairer and Wanner's THET, at the value they advise when a Jacobian
   is expensive. */
constexpr double kReuseJacobianRate = 0.1;
/* The step is kept, and with it the factorisation, while the proposed step is between 1 and
   1.2 times the current one: Hairer and Wanner's QUOT1 and QUOT2. Up to 2 times, as before
   2026-12-19, a step cut short (to land on x_end, or at the start of a leg) stayed short
   wherever the error allowed growth by less than a factor 2: 28 steps of 1.9e-7 after the
   leg ending at x = 35 of the density matrices (T_RH = 1.5 MeV), and 526 steps instead of
   420 in Robertson's problem. */
constexpr double kKeepStepMin = 1.0;
constexpr double kKeepStepMax = 1.2;

/** The collocation polynomial through the stages: y(x0 + s h) = y0 + sum_k P_k(s) Z_k,
 *  with P_k(c_j) = delta_jk and P_k(0) = 0. Beyond s = 1 it extrapolates, which is how
 *  the next step's Newton iteration gets its starting guess. dP holds dP_k/ds. */
void Collocation(double s, double P[3], double dP[3]) {
  const double s2 = s * s;
  const double s3 = s2 * s;
  P[0]            = (13.0 + 7.0 * kSqrt6) / 3.0 * s + (-23.0 - 22.0 * kSqrt6) / 3.0 * s2 +
                    (10.0 / 3.0 + 5.0 * kSqrt6) * s3;
  P[1]            = (13.0 - 7.0 * kSqrt6) / 3.0 * s + (-23.0 + 22.0 * kSqrt6) / 3.0 * s2 +
                    (10.0 / 3.0 - 5.0 * kSqrt6) * s3;
  P[2]            = s / 3.0 - 8.0 / 3.0 * s2 + 10.0 / 3.0 * s3;
  dP[0]           = (13.0 + 7.0 * kSqrt6) / 3.0 + 2.0 * (-23.0 - 22.0 * kSqrt6) / 3.0 * s +
                    3.0 * (10.0 / 3.0 + 5.0 * kSqrt6) * s2;
  dP[1]           = (13.0 - 7.0 * kSqrt6) / 3.0 + 2.0 * (-23.0 + 22.0 * kSqrt6) / 3.0 * s +
                    3.0 * (10.0 / 3.0 - 5.0 * kSqrt6) * s2;
  dP[2]           = 1.0 / 3.0 - 16.0 / 3.0 * s + 10.0 * s2;
}

/** out_k = init + sum_j C[k][j] in_j for the three stacked blocks of length n; `init`
 *  null means zero. The whole cost of moving between the stages Z and the transformed
 *  W, O(9 n). */
void TransformStages(const double* C, const double* in, double* out, const double* init, int n) {
  for (int k = 0; k < 3; ++k) {
    for (int i = 0; i < n; ++i) {
      out[k * n + i] = init == nullptr ? 0.0 : init[i];
    }
  }
  for (int k = 0; k < 3; ++k) {
    for (int j = 0; j < 3; ++j) {
      const double c = C[k * 3 + j];
      for (int i = 0; i < n; ++i) {
        out[k * n + i] += c * in[j * n + i];
      }
    }
  }
}

/** Fills lu with shift * 1 - J (J row-major) and factorises it. Returns false for an
 *  exactly singular matrix. */
template <typename T>
bool FactoriseShifted(DenseLu<T>& lu, T shift, const std::vector<double>& J) {
  const int n = lu.size();
  T* a        = lu.data();
  for (std::size_t k = 0; k < static_cast<std::size_t>(n) * static_cast<std::size_t>(n); ++k) {
    a[k] = -J[k];
  }
  for (int i = 0; i < n; ++i) {
    lu(i, i) += shift;
  }
  return lu.Factorise();
}

}  // namespace

void evolver_radau5(EvolverDerivs derivs,
                    double x_ini,
                    double x_end,
                    double* y_inout,
                    int y_size,
                    const EvolverOptions& options) {
  EvolverOptionsCheck(options,
                      "evolver_radau5",
                      x_ini,
                      {EvolverFeature::Jacobian,
                       EvolverFeature::Stats,
                       EvolverFeature::AbsTol,
                       EvolverFeature::ExactSamples,
                       EvolverFeature::ErrorNorm});

  const int neq                 = y_size;
  const auto n                  = static_cast<std::size_t>(neq);
  const double rtol             = options.rtol;
  const double abstol           = options.abstol;
  const double* x_sampling      = options.x_sampling;
  const int x_size              = options.x_sampling_size;
  const int* used_in_output     = options.used_in_output;
  const EvolverOutput output    = options.output.value();
  const auto& print_variables   = options.print_variables;
  const auto& analytic          = options.jacobian;
  const int exact_every         = options.exact_sample_every;
  const double newton_tolerance = rtol *
                                  std::max(100.0 * DBL_EPSILON, std::min(0.03, std::sqrt(rtol)));

  EvolverStats counters;

  std::vector<double> W(3 * n);
  std::vector<double> dW(3 * n);
  std::vector<double> Z(3 * n);
  std::vector<double> stages(3 * n);
  std::vector<double> F(3 * n);
  std::vector<double> rhs(3 * n);
  std::vector<double> Z_last(3 * n);
  std::vector<double> y0(y_inout, y_inout + n);
  std::vector<double> f0(n);
  std::vector<double> y_new(n);
  std::vector<double> f_new(n);
  std::vector<double> y_last(n);
  std::vector<double> err(n);
  std::vector<double> diff(n);
  std::vector<double> y_tmp(n);
  std::vector<double> f_tmp(n);
  std::vector<double> dy_tmp(n);
  std::vector<Complex> rhs_complex(n);
  std::vector<double> J(n * n);

  DenseLu<double> lu_real(neq);
  DenseLu<Complex> lu_complex(neq);

  /* The fallback: ndf15's numjac, which indexes y and f from 1 and keeps what it learns
     about the increments between calls. */
  struct jacobian numeric;
  struct numjac_workspace numeric_ws;
  std::vector<double> y1;
  std::vector<double> f1;
  if (!analytic.has_value()) {
    initialize_jacobian(&numeric, neq);
    initialize_numjac_workspace(&numeric_ws, neq);
    numeric.use_sparse = 0;
    y1.assign(n + 1, 0.0);
    f1.assign(n + 1, 0.0);
  }
  /* The Jacobian at (x, y0), whose right-hand side is f0. */
  const auto refresh_jacobian = [&](double x) {
    counters.jacobians += 1;
    if (analytic.has_value()) {
      (*analytic)(x, y0.data(), f0.data(), J.data());
      return;
    }
    for (std::size_t i = 0; i < n; ++i) {
      y1[i + 1] = y0[i];
      f1[i + 1] = f0[i];
    }
    int evaluations = 0;
    numjac(derivs, x, y1.data(), f1.data(), &numeric, &numeric_ws, abstol, neq, &evaluations);
    counters.derivs_evaluations += evaluations;
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        J[i * n + j] = numeric.dfdy[i + 1][j + 1];
      }
    }
  };
  const auto factorise = [&](double h, double x) {
    counters.lu_decompositions += 2;
    const bool real_ok          = FactoriseShifted(lu_real, kGamma / h, J);
    const bool complex_ok       = FactoriseShifted(lu_complex, Complex(kAlpha / h, kBeta / h), J);
    class_test(!real_ok || !complex_ok,
               "radau5: the iteration matrix is singular at x = %e with h = %e",
               x,
               h);
  };
  /* Error weights: ndf15's, max(|y_old|, |y_new|, abstol); the norm of the weighted errors
     the largest, or their root mean square (EvolverOptions::error_norm). */
  const bool rms_norm   = options.error_norm.value_or(EvolverErrorNorm::max_norm) ==
                          EvolverErrorNorm::rms_norm;
  const auto error_norm = [&](const double* e, const double* a, const double* b) {
    double largest     = 0.0;
    double sum_squares = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double weight    = std::max({std::fabs(a[i]), std::fabs(b[i]), abstol});
      const double weighted  = std::fabs(e[i]) / weight;
      largest                = std::max(largest, weighted);
      sum_squares           += weighted * weighted;
    }
    return rms_norm ? std::sqrt(sum_squares / static_cast<double>(n)) : largest;
  };

  /* Forward only, as EvolverOptionsCheck requires of every evolver. */
  double x = x_ini;
  derivs(x, y0.data(), f0.data());
  counters.derivs_evaluations += 1;
  refresh_jacobian(x);
  bool jacobian_current = true;

  /* The initial step, as ndf15 chooses it: from y'' = J f + df/dx, the latter by one
     difference in x. */
  double absh = x_end - x_ini;
  {
    const double dx = std::min(std::sqrt(DBL_EPSILON) * std::max(std::fabs(x), std::fabs(x + absh)),
                               absh);
    derivs(x + dx, y0.data(), f_tmp.data());
    counters.derivs_evaluations += 1;
    for (std::size_t i = 0; i < n; ++i) {
      double Jf = 0.0;
      for (std::size_t j = 0; j < n; ++j) {
        Jf += J[i * n + j] * f0[j];
      }
      dy_tmp[i] = Jf + (f_tmp[i] - f0[i]) / dx;
    }
    const double rh = 1.25 *
                      std::sqrt(0.5 * error_norm(dy_tmp.data(), y0.data(), y0.data()) / rtol);
    if (absh * rh > 1.0) {
      absh = 1.0 / rh;
    }
  }
  double h      = absh;
  double h_last = h;
  factorise(h, x);

  bool first_step    = true;
  bool last_rejected = false;
  double norm_dW_old = 1.0;
  double rate_old    = 1.0;

  int index = 0;
  while (index < x_size && x_sampling[index] < x) {
    ++index;
  }

  while (x < x_end) {
    class_test(StepMakesNoProgress(x, h),
               "radau5: step size %e underflows the resolution of x = %e, so the integration "
               "cannot advance",
               h,
               x);
    /* The step ends at x_end, or with exact_sample_every at the next sample whose position
       is a multiple of it, when it would pass it or come within 10% of it. A step that still
       has this length when it is accepted lands on the target exactly. */
    double x_target = x_end;
    if (exact_every > 0) {
      const int stop = index + (exact_every - 1 - index % exact_every);
      if (stop < x_size && x_sampling[stop] > x && x_sampling[stop] < x_end) {
        x_target = x_sampling[stop];
      }
    }
    if (1.1 * absh >= x_target - x) {
      h    = x_target - x;
      absh = std::fabs(h);
      factorise(h, x);
    }

    double norm_err     = 0.0;
    double absh_new     = absh;
    int iterations_used = kNewtonMaxIterations;
    double rate_used    = 1.0;
    bool have_y_new     = false;
    while (!have_y_new) {
      /* The starting guess: the previous step's collocation polynomial, extrapolated. */
      if (first_step) {
        std::fill(Z.begin(), Z.end(), 0.0);
      }
      else {
        for (int k = 0; k < 3; ++k) {
          double P[3];
          double dP[3];
          Collocation(1.0 + kC[k] * h / h_last, P, dP);
          for (std::size_t i = 0; i < n; ++i) {
            Z[k * n + i] = y_last[i] - y0[i] + P[0] * Z_last[i] + P[1] * Z_last[n + i] +
                           P[2] * Z_last[2 * n + i];
          }
        }
      }
      TransformStages(kTinv, Z.data(), W.data(), nullptr, neq);

      const double gamma = kGamma / h;
      const double alpha = kAlpha / h;
      const double beta  = kBeta / h;
      double rate        = 1.0e-3;
      bool converged     = false;
      absh_new           = 0.5 * absh;
      int iteration      = 1;
      for (; iteration <= kNewtonMaxIterations; ++iteration) {
        TransformStages(kT, W.data(), stages.data(), y0.data(), neq);
        for (int k = 0; k < 3; ++k) {
          derivs(x + kC[k] * h, &stages[k * n], &F[k * n]);
        }
        counters.derivs_evaluations += 3;
        TransformStages(kTinv, F.data(), rhs.data(), nullptr, neq);
        for (std::size_t i = 0; i < n; ++i) {
          rhs[i]         -= gamma * W[i];
          rhs_complex[i]  = Complex(rhs[n + i] - alpha * W[n + i] + beta * W[2 * n + i],
                                    rhs[2 * n + i] - beta * W[n + i] - alpha * W[2 * n + i]);
        }
        lu_real.Solve(rhs.data());
        lu_complex.Solve(rhs_complex.data());
        counters.linear_solves += 2;
        for (std::size_t i = 0; i < n; ++i) {
          dW[i]         = rhs[i];
          dW[n + i]     = rhs_complex[i].real();
          dW[2 * n + i] = rhs_complex[i].imag();
        }
        /* A non-finite increment is divergence. FirstNonFinite, not std::isnan, because
           of -ffast-math (nonfinite.h). */
        if (FirstNonFinite(dW.data(), 3 * neq) >= 0) {
          break;
        }
        /* Scaled by the state, not by W: W is zero on the first step, and an ordinary
           correction measured against it reads as enormous. */
        double norm_dW = 0.0;
        for (int k = 0; k < 3; ++k) {
          for (std::size_t i = 0; i < n; ++i) {
            norm_dW = std::max(norm_dW,
                               std::fabs(dW[k * n + i]) / std::max(std::fabs(y0[i]), abstol));
          }
        }
        if (iteration > 1) {
          const double rate_k = norm_dW / norm_dW_old;
          rate                = iteration == 2 ? rate_k : std::sqrt(rate_k * rate_old);
          rate_old            = rate_k;
        }
        if (rate > 0.99) {
          break; /* diverging */
        }
        const double eta      = rate / (1.0 - rate);
        const double estimate = eta * norm_dW *
                                std::pow(rate, kNewtonMaxIterations - iteration - 1) /
                                newton_tolerance;
        if (iteration > 1 && estimate > 1.0) {
          /* Converging, but too slowly to make it in the iterations left: retry with the
             step it would converge at. */
          const double correction = std::max(1.0e-4, std::min(20.0, estimate));
          absh_new = absh * 0.8 *
                     std::pow(correction, -1.0 / (4.0 + kNewtonMaxIterations - iteration - 1));
          break;
        }
        norm_dW_old = std::max(norm_dW, 100.0 * DBL_EPSILON);
        for (std::size_t i = 0; i < 3 * n; ++i) {
          W[i] += dW[i];
        }
        if (eta * norm_dW <= newton_tolerance) {
          converged = true;
          break;
        }
      }

      if (converged) {
        TransformStages(kT, W.data(), Z.data(), nullptr, neq);
        /* Stiffly accurate: the new value is the last stage. */
        for (std::size_t i = 0; i < n; ++i) {
          y_new[i] = y0[i] + Z[2 * n + i];
        }
        converged = FirstNonFinite(y_new.data(), neq) < 0;
      }
      if (!converged) {
        counters.steps_rejected += 1;
        if (!jacobian_current) {
          refresh_jacobian(x);
          jacobian_current = true;
        }
        absh = absh_new;
        h    = absh;
        class_test(StepMakesNoProgress(x, h),
                   "radau5: Newton does not converge, and the step fell to %e at x = %e",
                   h,
                   x);
        factorise(h, x);
        continue;
      }

      iterations_used = iteration;
      rate_used       = rate;
      for (std::size_t i = 0; i < n; ++i) {
        diff[i] = f0[i] + (kE[0] * Z[i] + kE[1] * Z[n + i] + kE[2] * Z[2 * n + i]) / h;
        err[i]  = diff[i];
      }
      lu_real.Solve(err.data());
      counters.linear_solves += 1;
      norm_err                = error_norm(err.data(), y0.data(), y_new.data());
      if (norm_err >= rtol && (first_step || last_rejected)) {
        /* Hairer and Wanner's second estimate: the first is a linearised bound, and is
           optimistic exactly where a step has just failed. */
        for (std::size_t i = 0; i < n; ++i) {
          y_tmp[i] = y0[i] + err[i];
        }
        derivs(x, y_tmp.data(), f_tmp.data());
        counters.derivs_evaluations += 1;
        for (std::size_t i = 0; i < n; ++i) {
          err[i] = diff[i] + f_tmp[i] - f0[i];
        }
        lu_real.Solve(err.data());
        counters.linear_solves += 1;
        norm_err                = error_norm(err.data(), y0.data(), y_new.data());
      }
      const double safety = 0.9 * (2.0 * kNewtonMaxIterations + 1.0) /
                            (2.0 * kNewtonMaxIterations + iterations_used);
      absh_new            = safety * absh * std::pow(rtol / std::max(norm_err, 1.0e-300), 0.25);
      absh_new            = std::min(absh_new, 5.0 * absh);
      absh_new            = std::max(absh_new, 0.1 * absh);
      have_y_new          = true;
    }

    if (!(norm_err <= rtol)) {
      /* The error test failed. Newton converged, so the Jacobian is still good: only
         the iteration matrix, which carries h, is refactorised. */
      counters.steps_rejected += 1;
      last_rejected            = true;
      absh                     = std::max(0.1 * absh, absh_new);
      h                        = absh;
      factorise(h, x);
      continue;
    }

    /* Accepted. */
    counters.steps_accepted += 1;
    first_step               = false;
    last_rejected            = false;
    const double x_new       = h == x_target - x ? x_target : x + h;
    derivs(x_new, y_new.data(), f_new.data());
    counters.derivs_evaluations += 1;

    for (; index < x_size && x_sampling[index] <= x_new; ++index) {
      if (x_sampling[index] == x_new) {
        output(x_sampling[index], y_new.data(), f_new.data(), index);
        counters.exact_points += 1;
        continue;
      }
      double P[3];
      double dP[3];
      Collocation((x_sampling[index] - x) / h, P, dP);
      for (std::size_t i = 0; i < n; ++i) {
        if (used_in_output[i] == 0) {
          continue;
        }
        y_tmp[i]  = y0[i] + P[0] * Z[i] + P[1] * Z[n + i] + P[2] * Z[2 * n + i];
        dy_tmp[i] = (dP[0] * Z[i] + dP[1] * Z[n + i] + dP[2] * Z[2 * n + i]) / h;
      }
      output(x_sampling[index], y_tmp.data(), dy_tmp.data(), index);
      counters.dense_points += 1;
    }

    y_last           = y0;
    Z_last           = Z;
    h_last           = h;
    x                = x_new;
    y0               = y_new;
    f0               = f_new;
    jacobian_current = false;
    if (print_variables.has_value()) {
      (*print_variables)(x, y0.data(), f0.data());
    }

    /* The Jacobian is kept while Newton is comfortable, and refreshed here, before the
       next step, when it was not: one Jacobian rather than a wasted step and one. The
       step is kept exactly when its proposed change is small and the Jacobian was kept,
       so that the factorisation, which carries h, still holds. */
    const double ratio        = absh_new / absh;
    const bool reuse_jacobian = iterations_used == 1 || rate_used < kReuseJacobianRate;
    bool reuse_step           = reuse_jacobian && ratio >= kKeepStepMin && ratio <= kKeepStepMax;
    if (!reuse_jacobian) {
      refresh_jacobian(x);
      jacobian_current = true;
    }
    if (absh_new > x_end - x) {
      absh_new   = x_end - x;
      reuse_step = false;
    }
    if (!reuse_step && x < x_end) {
      absh = absh_new;
      h    = absh;
      factorise(h, x);
    }
  }

  std::copy(y0.begin(), y0.end(), y_inout);
  if (options.stats != nullptr) {
    *options.stats = counters;
  }
}
