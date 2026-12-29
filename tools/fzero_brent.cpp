#include "fzero_brent.h"

#include <algorithm>
#include <cmath>
#include <exception>

#include "errors.h"
#include "nonfinite.h"

namespace {

/* A hunt that has found no sign change by then is not going to: Newton's 20 trials cost
   about 40 evaluations before giving up. */
constexpr int kMaxHuntEvaluations = 30;
/* Bisection takes a bracket of width 1 down to adjacent doubles at unit scale in about 55
   halvings (a jump of the residual is refused there); Brent's method interpolates instead
   wherever that converges faster. A jump much closer to 0 than 1 runs into this cap
   instead, a computation error as well. */
constexpr int kMaxBrentEvaluations = 100;

}  // namespace

double fzero_Brent(FunctionRef<double(double x)> func,
                   double a,
                   double fa,
                   double b,
                   double fb,
                   double tolF,
                   double tolx,
                   int* fevals) {
  if (std::fabs(fa) <= tolF) {
    return a;
  }
  if (std::fabs(fb) <= tolF) {
    return b;
  }
  class_test((fa > 0.) == (fb > 0.),
             "no sign change between x = %.17g (residual %g) and x = %.17g (residual %g)",
             a,
             fa,
             b,
             fb);
  /* After Brent, "Algorithms for Minimization without Derivatives" (1973), ch. 4. b is the best
     estimate, c the end that keeps the sign change, a the previous b. */
  double c  = a;
  double fc = fa;
  double d  = b - a;
  double e  = d;
  for (int n = 0; n < kMaxBrentEvaluations; ++n) {
    if ((fb > 0.) == (fc > 0.)) {
      c  = a;
      fc = fa;
      d  = b - a;
      e  = d;
    }
    if (std::fabs(fc) < std::fabs(fb)) {
      a  = b;
      b  = c;
      c  = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const double m = 0.5 * (c - b);
    if (std::fabs(m) <= 0.5 * tolx) {
      return b;
    }
    /* The sign change sits between two adjacent doubles and |F| is above tolF at both: a
       jump of the residual, not a root. Any wider bracket still holds a representable point
       that may be the root, however steep the residual or close to 0 the root. */
    const double next = std::nextafter(b, c);
    class_test(next == c,
               "the residual jumps from %g to %g across x = %.17g without a root",
               fb,
               fc,
               b);
    /* The smallest step: the spacing of doubles at b, towards c, so that every step reaches
       a new representable point inside the bracket, or what tolx allows. */
    const double tol = std::max(std::fabs(next - b), 0.5 * tolx);
    if (std::fabs(e) < tol || std::fabs(fa) <= std::fabs(fb)) {
      d = m;
      e = m;
    }
    else {
      double p;
      double q;
      const double s = fb / fa;
      if (a == c) {  // secant
        p = 2. * m * s;
        q = 1. - s;
      }
      else {  // inverse quadratic interpolation through a, b and c
        const double qa = fa / fc;
        const double r  = fb / fc;
        p               = s * (2. * m * qa * (qa - r) - (b - a) * (r - 1.));
        q               = (qa - 1.) * (r - 1.) * (s - 1.);
      }
      if (p > 0.) {
        q = -q;
      }
      else {
        p = -p;
      }
      const double e_before = e;
      e                     = d;
      /* Interpolate only inside the bracket, and only while the steps shrink fast enough;
         bisect otherwise. */
      if (2. * p < 3. * m * q - std::fabs(tol * q) && p < std::fabs(0.5 * e_before * q)) {
        d = p / q;
      }
      else {
        d = m;
        e = m;
      }
    }
    a   = b;
    fa  = fb;
    b  += (std::fabs(d) > tol) ? d : std::copysign(tol, m);
    fb  = func(b);
    ++*fevals;
    class_test(IsNonFinite(fb), "the residual is %g at x = %.17g inside the bracket", fb, b);
    if (std::fabs(fb) <= tolF) {
      return b;
    }
  }
  class_stop("Brent's method did not converge in %d evaluations: |F| = %g > %g at x = %.17g",
             kMaxBrentEvaluations,
             std::fabs(fb),
             tolF,
             b);
}

double fzero_Brent(
    FunctionRef<double(double x)> func, double x_guess, double dxdF, double tolF, int* fevals) {
  double x1 = x_guess;
  double f1 = func(x1);
  ++*fevals;
  class_test(IsNonFinite(f1), "the residual is %g at the guess x = %.17g", f1, x1);
  if (std::fabs(f1) <= tolF) {
    return x1;
  }

  double dx = 1.5 * f1 * dxdF;
  class_test(IsNonFinite(dx) || dx == 0.,
             "no first step from the guess x = %.17g: residual %g, seed slope dx/dF = %g",
             x1,
             f1,
             dxdF);
  double direction = 1.;
  for (int n = 0; n < kMaxHuntEvaluations; ++n) {
    const double x2 = x1 - direction * dx;
    double f2       = 0.;
    bool refused    = false;
    try {
      f2 = func(x2);
    }
    catch (const std::exception& e) {
      /* A bug, bad_alloc or the machine is not about this x: only a computation error is
         a refused trial point. */
      if (!IsComputationError(e)) {
        throw;
      }
      refused = true;
    }
    ++*fevals;
    if (refused || IsNonFinite(f2)) {
      dx *= 0.5;  // back off towards the last good point
      continue;
    }
    if (std::fabs(f2) <= tolF) {
      return x2;
    }
    if ((f1 > 0.) != (f2 > 0.)) {
      return fzero_Brent(func, x1, f1, x2, f2, tolF, 0., fevals);
    }
    if (std::fabs(f2) > 5. * std::fabs(f1)) {
      direction = -direction;  // moving away from the root
    }
    else {
      x1  = x2;
      f1  = f2;
      dx *= 2.;
    }
  }
  class_stop(
      "no sign change of the residual within %d evaluations from x = %.17g (residual %g "
      "at x = %.17g): the target may be out of reach",
      kMaxHuntEvaluations,
      x_guess,
      f1,
      x1);
}
