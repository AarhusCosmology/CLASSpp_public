/******************************************/
/* Quadrature Sampling Strategy for CLASS */
/* 10/12 2010                             */
/* Thomas Tram                            */
/******************************************/
#include "quadrature.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <ranges>
#include <vector>

#include "nonfinite.h"

QuadratureRule GaussLegendre(int n, double tol) {
  QuadratureRule rule;
  rule.x.resize(n);
  rule.w.resize(n);
  for (int i = 0; i < (n + 1) / 2; ++i) {
    double z    = cos(_PI_ * (i + 0.75) / (n + 0.5));
    double pp   = 0.; /* P'_n(z) */
    double step = 0.;
    int counter = 0;
    do {
      double p1 = 1.; /* P_n(z) after the loop */
      double p2 = 0.; /* P_(n-1)(z) */
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2              = p1;
        p1              = ((2. * j - 1.) * z * p2 - (j - 1.) * p3) / j;
      }
      pp    = n * (z * p1 - p2) / (z * z - 1.);
      step  = p1 / pp;
      z    -= step;
      class_test(++counter == _MAX_IT_,
                 "a node of the Gauss-Legendre rule of %d points did not converge to %g",
                 n,
                 tol);
    } while (fabs(step) > tol);
    rule.x[i]         = -z;
    rule.x[n - 1 - i] = z;
    rule.w[i]         = 2. / ((1. - z * z) * pp * pp);
    rule.w[n - 1 - i] = rule.w[i];
  }
  return rule;
}

/* Newton's method on L_N from the asymptotic initial guesses, with the normalised recurrence
   j L_j = (2j - 1 + alpha - x) L_{j-1} - (j - 1 + alpha) L_{j-2}. The monic one grows like N! and
   overflows a double for N above about 100, while the density matrices of bbn_density_matrix.h need
   N ~ 450 for 60 nodes below y = 20
   (docs/superpowers/specs/2026-12-18-density-matrix-stage-design.md). */
QuadratureRule GaussLaguerre(int N, double alpha, bool totalweight) {
  QuadratureRule rule;
  rule.x.resize(N);
  rule.w.resize(N);
  const double log_gamma_ratio = lgamma(alpha + N) - lgamma(static_cast<double>(N));
  double x0                    = 0.;
  for (int i = 0; i < N; i++) {
    if (i == 0) {
      x0 = (1.0 + alpha) * (3.0 + 0.92 * alpha) / (1.0 + 2.4 * N + 1.8 * alpha);
    }
    else if (i == 1) {
      x0 += (15.0 + 6.25 * alpha) / (1.0 + 0.9 * alpha + 2.5 * N);
    }
    else {
      const double r1     = (1.0 + 2.55 * (i - 1)) / (1.9 * (i - 1));
      const double r2     = 1.26 * (i - 1) * alpha / (1.0 + 3.5 * (i - 1));
      const double ratio  = (r1 + r2) / (1.0 + 0.3 * alpha);
      x0                 += ratio * (x0 - rule.x[i - 2]);
    }
    double p1        = 1.0; /* L_N(x0) after the loop, times e^-log_scale */
    double p2        = 0.0; /* L_(N-1)(x0), the same */
    double pp        = 1.0; /* L'_N(x0), the same */
    double log_scale = 0.0;
    for (int iter = 0; iter < 100; iter++) {
      p1        = 1.0;
      p2        = 0.0;
      log_scale = 0.0;
      for (int j = 1; j <= N; j++) {
        const double p3 = p2;
        p2              = p1;
        p1              = ((2 * j - 1 + alpha - x0) * p2 - (j - 1 + alpha) * p3) / j;
        /* Far out L_j grows like e^(x/2) and would overflow: carry a scale. */
        if (fabs(p1) > 1e150) {
          p1        *= 1e-150;
          p2        *= 1e-150;
          log_scale += 150.0 * log(10.0);
        }
      }
      pp              = (N * p1 - (N + alpha) * p2) / x0;
      const double d  = p1 / pp;
      x0             -= d;
      if (fabs(d) <= 1e-15 * (fabs(x0) + 1.0)) {
        break;
      }
    }
    rule.x[i] = x0;
    /* w = -Gamma(alpha + N) / (Gamma(N) N L'_N L_(N-1)), in logarithms: far out the two
       factors under- or overflow separately. */
    const double log_w = log_gamma_ratio - log(static_cast<double>(N)) - log(fabs(pp)) -
                         log(fabs(p2)) - 2.0 * log_scale + (totalweight ? x0 : 0.0);
    rule.w[i]          = exp(log_w);
  }
  return rule;
}

namespace {

/** Eigenvalues, in increasing order, of the symmetric tridiagonal matrix with the given diagonal
 *  and the elements off[i] between rows i and i + 1, by the implicit QL iteration. */
std::vector<double> TridiagonalEigenvalues(std::vector<double> diagonal, std::vector<double> off) {
  const int n = static_cast<int>(diagonal.size());
  off.resize(n, 0.);
  constexpr int kMaxIterations = 100;
  for (int l = 0; l < n; ++l) {
    for (int iterations = 0;; ++iterations) {
      int m = l;
      for (; m < n - 1; ++m) {
        const double scale = std::abs(diagonal[m]) + std::abs(diagonal[m + 1]);
        if (std::abs(off[m]) <= std::numeric_limits<double>::epsilon() * scale) {
          break;
        }
      }
      if (m == l) {
        break;
      }
      class_test(iterations == kMaxIterations, "the nodes of a Gauss rule did not converge");

      double g = (diagonal[l + 1] - diagonal[l]) / (2. * off[l]);
      double r = std::hypot(g, 1.);
      g        = diagonal[m] - diagonal[l] + off[l] / (g + std::copysign(r, g));
      double s = 1.;
      double c = 1.;
      double p = 0.;
      int i    = m - 1;
      for (; i >= l; --i) {
        const double f = s * off[i];
        const double b = c * off[i];
        r              = std::hypot(f, g);
        off[i + 1]     = r;
        if (r == 0.) {
          diagonal[i + 1] -= p;
          off[m]           = 0.;
          break;
        }
        s               = f / r;
        c               = g / r;
        g               = diagonal[i + 1] - p;
        r               = (diagonal[i] - g) * s + 2. * c * b;
        p               = s * r;
        diagonal[i + 1] = g + p;
        g               = c * r - b;
      }
      if (r == 0. && i >= l) {
        continue;
      }
      diagonal[l] -= p;
      off[l]       = g;
      off[m]       = 0.;
    }
  }
  std::ranges::sort(diagonal);
  return diagonal;
}

/** Points per panel of a discretised distribution, and how often a panel may be halved. */
constexpr int kPanelPoints   = 8;
constexpr int kPanelMaxDepth = 40;
/** Relative accuracy of its moments, and of the norm of a polynomial on it. */
constexpr double kMomentTolerance     = 1.e-13;
constexpr double kPolynomialTolerance = 1.e-12;
/** Panels with less than this part of the integrals carry no points. */
constexpr double kNegligible = 1.e-22;
/** Rounds of refinement for the polynomials, and points, before a weight is given up. */
constexpr int kMaxRefinements = 20;
constexpr size_t kMaxPoints   = 2000000;

/** A distribution f on [0, infinity) as a sum of points: Gauss-Legendre panels between the given
 *  knots. They are halved until the integrals of q^2 f, q^2.25 f, q^3 f and q^4 f over each panel
 *  have converged, relative to the best estimate so far of the whole: the first panels may catch
 *  only the wing of a narrow peak. ResolvePolynomial() halves those that need it for a rule of many
 *  nodes. */
class PanelMeasure {
 public:
  PanelMeasure(QuadratureFunction f, const std::vector<double>& knots)
      : f_(f), legendre_(GaussLegendre(kPanelPoints, 1.e-15)) {
    std::vector<Panel> coarse;
    for (size_t i = 1; i < knots.size(); ++i) {
      if (knots[i] > knots[i - 1]) {
        coarse.push_back(Evaluate(knots[i - 1], knots[i]));
        for (int m = 0; m < kMoments; ++m) {
          total_[m] += coarse.back().moment[m];
        }
      }
    }
    for (const Panel& panel : coarse) {
      Refine(panel, 0);
    }
    for (Panel& panel : panels_) {
      negative         += panel.negative;
      panel.has_points  = panel.moment[0] > kNegligible * total_[0] ||
                          panel.moment[3] > kNegligible * total_[3];
    }
  }

  /** Calls visit(q, w) for every point, w being the weight of integral f(q) g(q) dq. */
  template <typename Visit>
  void ForEachPoint(const Visit& visit) const {
    for (const Panel& panel : panels_) {
      for (int i = 0; panel.has_points && i < kPanelPoints; ++i) {
        visit(panel.q[i], panel.w[i]);
      }
    }
  }

  /** Halve every panel whose part of the integral of f square is not converged to
   *  kPolynomialTolerance; square(q) is a normalised polynomial squared, with the power of q in the
   *  weight. A panel without points gets them once its part counts. Returns
   *  whether anything changed. */
  template <typename Square>
  bool ResolvePolynomial(const Square& square) {
    const auto integral = [&](const Panel& panel) {
      double sum = 0.;
      for (int i = 0; i < kPanelPoints; ++i) {
        if (panel.w[i] > 0.) {
          sum += panel.w[i] * square(panel.q[i]);
        }
      }
      return sum;
    };
    return Halve([&](const Panel& panel, const Panel& left, const Panel& right) {
      const double fine = integral(left) + integral(right);
      return std::abs(fine - integral(panel)) > kPolynomialTolerance ||
             (!panel.has_points && fine > kPolynomialTolerance * 1.e-3);
    });
  }
  void HalveAll() {
    Halve([](const Panel& panel, const Panel&, const Panel&) { return panel.has_points; });
  }

  /** The integral of q^2 max(-f, 0): a distribution should have none, a spline may. */
  double negative = 0.;

 private:
  static constexpr int kMoments = 4;
  struct Panel {
    double a                = 0.;
    double b                = 0.;
    double q[kPanelPoints]  = {};
    double w[kPanelPoints]  = {};
    double moment[kMoments] = {0., 0., 0., 0.};
    double negative         = 0.;
    bool has_points         = true;
  };

  Panel Evaluate(double a, double b) const {
    Panel panel;
    panel.a = a;
    panel.b = b;
    for (int i = 0; i < kPanelPoints; ++i) {
      const double q  = 0.5 * (a + b) + 0.5 * (b - a) * legendre_.x[i];
      const double dq = 0.5 * (b - a) * legendre_.w[i];
      double f        = 0.;
      f_(q, &f);
      class_test(IsNonFinite(f), "the distribution function is not finite at q = %g", q);
      if (f < 0.) {
        panel.negative -= dq * f * q * q;
        f               = 0.;
      }
      panel.q[i]        = q;
      panel.w[i]        = dq * f;
      const double q2w  = q * q * panel.w[i];
      panel.moment[0]  += q2w;
      panel.moment[1]  += q2w * std::sqrt(std::sqrt(q));
      panel.moment[2]  += q2w * q;
      panel.moment[3]  += q2w * q * q;
    }
    return panel;
  }

  void Refine(const Panel& panel, int depth) {
    const double mid  = 0.5 * (panel.a + panel.b);
    const Panel left  = Evaluate(panel.a, mid);
    const Panel right = Evaluate(mid, panel.b);
    bool converged    = true;
    for (int m = 0; m < kMoments; ++m) {
      const double change  = left.moment[m] + right.moment[m] - panel.moment[m];
      total_[m]           += change;
      converged            = converged && std::abs(change) <= kMomentTolerance * total_[m];
    }
    if (converged || depth == kPanelMaxDepth) {
      panels_.push_back(panel);
      return;
    }
    Refine(left, depth + 1);
    Refine(right, depth + 1);
  }

  template <typename Needed>
  bool Halve(const Needed& needed) {
    std::vector<Panel> panels;
    panels.reserve(panels_.size());
    bool changed = false;
    for (const Panel& panel : panels_) {
      const double mid  = 0.5 * (panel.a + panel.b);
      const Panel left  = Evaluate(panel.a, mid);
      const Panel right = Evaluate(mid, panel.b);
      if (needed(panel, left, right)) {
        panels.push_back(left);
        panels.push_back(right);
        changed = true;
      }
      else {
        panels.push_back(panel);
      }
    }
    panels_ = std::move(panels);
    return changed;
  }

  QuadratureFunction f_;
  QuadratureRule legendre_;
  std::vector<Panel> panels_;
  double total_[kMoments] = {0., 0., 0., 0.};
};

/** Panels for a distribution known as a function: from 0 to 1e-8, and in equal steps of ln q on
 *  to 2e9. A peak is found if it is wider than about a hundredth of its q. */
std::vector<double> LogarithmicKnots() {
  constexpr double kFirst = 1.e-8;
  constexpr int kPanels   = 400;
  std::vector<double> knots(1, 0.);
  for (int i = 0; i <= kPanels; ++i) {
    knots.push_back(kFirst * std::exp(0.1 * i));
  }
  return knots;
}

double FermiDirac(double x) {
  return 1. / (std::exp(x) + 1.);
}

}  // namespace

OrthogonalPolynomials::OrthogonalPolynomials(std::vector<double> t, const std::vector<double>& mu)
    : t_(std::move(t)), norm_(std::accumulate(mu.begin(), mu.end(), 0.)) {
  class_test(!(norm_ > 0.) || IsNonFinite(norm_), "a Gauss rule needs a weight with an integral");
  std::vector<double> v(mu.size());
  std::ranges::transform(mu, v.begin(), [&](double m) { return std::sqrt(m / norm_); });
  basis_.push_back(std::move(v));
}

int OrthogonalPolynomials::Extend(int n) {
  const size_t points = t_.size();
  while (static_cast<int>(a_.size()) < n && !complete_) {
    const std::vector<double>& last = basis_.back();
    std::vector<double> next(points);
    double a     = 0.;
    double scale = 0.;
    for (size_t i = 0; i < points; ++i) {
      next[i]  = t_[i] * last[i];
      a       += next[i] * last[i];
      scale   += next[i] * next[i];
    }
    a_.push_back(a);
    /* Twice is enough: against the whole basis, since the three-term recurrence alone loses the
       orthogonality to rounding. */
    for (int pass = 0; pass < 2; ++pass) {
      for (const std::vector<double>& v : basis_) {
        const double overlap = std::inner_product(next.begin(), next.end(), v.begin(), 0.);
        for (size_t i = 0; i < points; ++i) {
          next[i] -= overlap * v[i];
        }
      }
    }
    const double b = std::sqrt(std::inner_product(next.begin(), next.end(), next.begin(), 0.));
    if (b <= 1.e-13 * std::sqrt(scale)) {
      complete_ = true; /* as many nodes as the measure has points: the rule is exact */
      break;
    }
    b_.push_back(b);
    for (double& x : next) {
      x /= b;
    }
    basis_.push_back(std::move(next));
  }
  return std::min(n, static_cast<int>(a_.size()));
}

void OrthogonalPolynomials::Evaluate(int n,
                                     double t,
                                     std::vector<double>& p,
                                     std::vector<double>& dp) const {
  p.assign(n, 0.);
  dp.assign(n, 0.);
  p[0] = 1. / std::sqrt(norm_);
  for (int j = 0; j + 1 < n; ++j) {
    p[j + 1]  = (t - a_[j]) * p[j];
    dp[j + 1] = p[j] + (t - a_[j]) * dp[j];
    if (j > 0) {
      p[j + 1]  -= b_[j - 1] * p[j - 1];
      dp[j + 1] -= b_[j - 1] * dp[j - 1];
    }
    p[j + 1]  /= b_[j];
    dp[j + 1] /= b_[j];
  }
}

void OrthogonalPolynomials::GaussRule(int n, std::vector<double>& t, std::vector<double>& mu) {
  class_test(n < 1 || Extend(n) < n, "the weight has no Gauss rule of %d nodes", n);
  t = TridiagonalEigenvalues(std::vector<double>(a_.begin(), a_.begin() + n),
                             std::vector<double>(b_.begin(), b_.begin() + n - 1));
  mu.resize(n);
  std::vector<double> p;
  std::vector<double> dp;
  for (auto [t_i, mu_i] : std::views::zip(t, mu)) {
    /* 1 / sum_j p_j(t_i)^2: small weights keep their relative accuracy. */
    Evaluate(n, t_i, p, dp);
    mu_i = 1. / std::inner_product(p.begin(), p.end(), p.begin(), 0.);
  }
}

/** The orthonormal polynomials of the weight q^power f(q), in the variable t(q, mean), with the
 *  points refined for as many of them as are asked for. */
class WeightPolynomials {
 public:
  WeightPolynomials(QuadratureFunction f,
                    const std::vector<double>& knots,
                    int power,
                    double (*variable)(double q, double mean))
      : measure_(f, knots), power_(power), variable_(variable) {
    double sum   = 0.;
    double first = 0.;
    measure_.ForEachPoint([&](double q, double w) {
      const double share  = w * std::pow(q, power_);
      sum                += share;
      first              += share * q;
    });
    class_test(!(sum > 0.), "the distribution function is zero: there is nothing to sample");
    mean_ = first / sum;
    CollectPoints();
  }

  /** The polynomials of an n-point rule. The discretisation is refined until it resolves the last
   *  of them, as in Gautschi (1982). */
  OrthogonalPolynomials& Get(int n) {
    for (int i = 0; n > resolved_; ++i) {
      class_test(i == kMaxRefinements || t_.size() > kMaxPoints,
                 "the distribution function cannot be sampled finely enough for a momentum grid of "
                 "%d nodes",
                 n);
      if (polynomials_->Extend(n) < n) {
        measure_.HalveAll();
        CollectPoints();
        continue;
      }
      std::vector<double> p;
      std::vector<double> dp;
      const auto square = [&](double q) {
        polynomials_->Evaluate(n, variable_(q, mean_), p, dp);
        return std::pow(q, power_) * p.back() * p.back();
      };
      /* A sharp edge needs many halvings, but the polynomials of too coarse points are wrong
         between them: a few at a time, and then new polynomials. */
      bool changed = false;
      for (int depth = 0; depth < 3 && measure_.ResolvePolynomial(square); ++depth) {
        changed = true;
      }
      if (changed) {
        CollectPoints();
      }
      else {
        resolved_ = n;
      }
    }
    return *polynomials_;
  }

  int resolved() const {
    return resolved_;
  }
  double mean() const {
    return mean_;
  }
  double negative() const {
    return measure_.negative;
  }
  /** The points, their share of the weight, and their variable. */
  const std::vector<double>& q() const {
    return q_;
  }
  const std::vector<double>& mu() const {
    return mu_;
  }
  const std::vector<double>& t() const {
    return t_;
  }

 private:
  void CollectPoints() {
    q_.clear();
    mu_.clear();
    t_.clear();
    measure_.ForEachPoint([this](double q, double w) {
      q_.push_back(q);
      mu_.push_back(w * std::pow(q, power_));
      t_.push_back(variable_(q, mean_));
    });
    polynomials_ = std::make_unique<OrthogonalPolynomials>(t_, mu_);
  }

  PanelMeasure measure_;
  int power_;
  double (*variable_)(double q, double mean);
  double mean_ = 0.;
  std::vector<double> q_, mu_, t_;
  std::unique_ptr<OrthogonalPolynomials> polynomials_;
  int resolved_ = 0;
};

QuadratureRule GaussFermiDirac(int n) {
  const auto weight = [](double x, double* f) { *f = FermiDirac(x); };
  WeightPolynomials polynomials(weight, LogarithmicKnots(), 0, [](double x, double /*mean*/) {
    return x;
  });
  QuadratureRule rule;
  polynomials.Get(n).GaussRule(n, rule.x, rule.w);
  return rule;
}

namespace {

/** The variable of PsdQuadrature's polynomials, t = ln(1 + sqrt(q/q_mean)), with its derivative
 *  dt/dlnq and its inverse. */
double PolynomialVariable(double q, double q_mean) {
  return std::log1p(std::sqrt(q / q_mean));
}
double PolynomialVariableSlope(double t) {
  return -0.5 * std::expm1(-t);
}
double MomentumOf(double t, double q_mean) {
  const double root = std::expm1(t);
  return q_mean * root * root;
}

/** Nodes AdaptiveRule may use; a Bose-Einstein distribution smeared over several decades needs
 *  about 50 for an accuracy of 1e-8. */
constexpr int kMaxNodes = 200;

/** Masses and clustering momenta of the test integrals, in units of the mean momentum. */
constexpr double kTestMasses[]     = {0., 0.03, 0.1, 0.3, 1., 3., 10., 30., 1000.};
constexpr double kTestClustering[] = {0.03, 0.1, 0.3, 1., 3.};

}  // namespace

PsdQuadrature::PsdQuadrature(QuadratureFunction f0, const std::vector<double>& knots)
    : weight_(std::make_unique<WeightPolynomials>(f0,
                                                  knots.empty() ? LogarithmicKnots() : knots,
                                                  2,
                                                  PolynomialVariable)) {
  number_       = std::accumulate(weight_->mu().begin(), weight_->mu().end(), 0.);
  double fourth = 0.; /* integral q^4 f0, the highest moment that enters */
  double beyond = 0.; /* its part from q > 1e9 */
  for (const auto& [q, mu] : std::views::zip(weight_->q(), weight_->mu())) {
    const double part  = mu * q * q;
    fourth            += part;
    beyond            += (q > 1.e9) ? part : 0.;
  }
  class_test(knots.empty() && beyond > 1.e-10 * fourth,
             "the distribution function falls off too slowly for a finite pressure");
  class_test(weight_->negative() > 0.01 * number_,
             "the distribution function is negative for a part %g of its number density; if it "
             "is a table without negative values, the spline through it overshoots: add rows "
             "where it changes fast",
             weight_->negative() / number_);
}

PsdQuadrature::~PsdQuadrature() = default;

PsdQuadrature::TestIntegrals PsdQuadrature::Integrate(const std::vector<double>& q,
                                                      const std::vector<double>& mu,
                                                      const std::vector<double>& dlnf0_dlnq) const {
  /* integral q^2 f0 g dlnf0/dlnq dq: the sum itself, or by parts for the reference. */
  const auto driver = [&](size_t i, double g, double dg_dlnq) {
    return dlnf0_dlnq.empty() ? -mu[i] * (3. * g + dg_dlnq) : mu[i] * g * dlnf0_dlnq[i];
  };
  TestIntegrals result;
  for (const double mass : kTestMasses) {
    const double M  = mass * weight_->mean();
    double rho      = 0.;
    double p        = 0.;
    double pseudo_p = 0.;
    double drivers  = 0.;
    for (size_t i = 0; i < q.size(); ++i) {
      const double energy    = std::sqrt(q[i] * q[i] + M * M);
      const double velocity  = q[i] / energy;
      rho                   += mu[i] * energy;
      p                     += mu[i] * q[i] * velocity / 3.;
      pseudo_p              += mu[i] * q[i] * velocity * velocity * velocity / 3.;
      drivers               += driver(i, energy, q[i] * velocity);
    }
    /* The fluid equations read pseudo_p/p, and pseudo_p <= p: p + pseudo_p measures its error in
       units of p, where alone it would send the nodes after the q^6 tail of a large mass. */
    result.background.insert(result.background.end(), {rho, p, p + pseudo_p});
    /* Gravity sees the pressure beside the energy density, and it is small for a large mass. */
    result.perturbations.insert(result.perturbations.end(), {rho, rho + p, drivers});
  }
  for (const double scale : kTestClustering) {
    double clustering = 0.;
    for (size_t i = 0; i < q.size(); ++i) {
      const double x  = q[i] / (scale * weight_->mean());
      const double g  = 1. / (1. + x * x);
      clustering     += driver(i, g, -2. * x * x * g * g);
    }
    result.response.push_back(clustering);
  }
  double streaming = 0.;
  for (size_t i = 0; i < q.size(); ++i) {
    const double x2  = std::pow(q[i] / weight_->mean(), 2);
    const double g   = std::exp(-x2 / 6.);
    streaming       += driver(i, g, -x2 / 3. * g);
  }
  result.response.push_back(streaming);
  return result;
}

double PsdQuadrature::Error(const PsdRule& rule, Use use) {
  if (!reference_) {
    reference_ = std::make_unique<TestIntegrals>(Integrate(weight_->q(), weight_->mu(), {}));
  }
  std::vector<double> mu;
  for (const auto& [q, w] : std::views::zip(rule.q, rule.w)) {
    mu.push_back(q * q * w);
  }
  const TestIntegrals sums = Integrate(rule.q, mu, rule.dlnf0_dlnq);
  double error             = 0.;
  const auto compare       = [&error](const std::vector<double>& a, const std::vector<double>& b) {
    for (const auto& [value, reference] : std::views::zip(a, b)) {
      error = std::max(error, std::abs(value / reference - 1.));
    }
  };
  if (use != Use::Perturbations) {
    compare(sums.background, reference_->background);
  }
  if (use == Use::Background) {
    return error;
  }
  compare(sums.perturbations, reference_->perturbations);
  /* In units of the matter that clusters fully, - 3 times the number density. */
  for (const auto& [response, reference] : std::views::zip(sums.response, reference_->response)) {
    error = std::max(error, std::abs(response - reference) / (3. * number_));
  }
  return error;
}

void PsdQuadrature::Prepare(int n) {
  if (static_cast<int>(derivative_.size()) >= n) {
    return;
  }
  const OrthogonalPolynomials& polynomials = weight_->Get(n);
  const std::vector<double>& t             = weight_->t();
  const std::vector<double>& mu            = weight_->mu();
  reference_.reset();
  derivative_.assign(n, 0.);
  std::vector<double> norm(n, 0.);
  std::vector<double> p;
  std::vector<double> dp;
  for (const auto& [t_i, mu_i] : std::views::zip(t, mu)) {
    polynomials.Evaluate(n, t_i, p, dp);
    const double slope = PolynomialVariableSlope(t_i);
    for (int j = 0; j < n; ++j) {
      derivative_[j] -= mu_i * (3. * p[j] + slope * dp[j]);
      norm[j]        += mu_i * p[j] * p[j];
    }
  }
  /* The points are fine enough, so this is rounding in the recurrence. */
  for (int j = 0; j < n; ++j) {
    class_test(!(std::abs(norm[j] - 1.) < 1.e-6),
               "the distribution function does not support a momentum grid of %d nodes, only "
               "of %d; use fewer momentum bins or increase tol_ncdm or tol_ncdm_bg",
               n,
               j);
  }
}

PsdRule PsdQuadrature::FixedRule(int n) {
  Prepare(n);
  OrthogonalPolynomials& polynomials = weight_->Get(n);
  std::vector<double> t;
  std::vector<double> mu;
  polynomials.GaussRule(n, t, mu);

  PsdRule rule;
  std::vector<double> p;
  std::vector<double> dp;
  for (const auto& [t_i, mu_i] : std::views::zip(t, mu)) {
    const double q = MomentumOf(t_i, weight_->mean());
    polynomials.Evaluate(n, t_i, p, dp);
    rule.q.push_back(q);
    rule.w.push_back(mu_i / (q * q));
    rule.dlnf0_dlnq.push_back(std::inner_product(p.begin(), p.end(), derivative_.begin(), 0.));
  }
  return rule;
}

PsdRule PsdQuadrature::AdaptiveRule(double rtol, Use use) {
  for (int n = 2; n <= kMaxNodes; ++n) {
    if (n > static_cast<int>(derivative_.size())) {
      Prepare(std::min(std::max(8, n + n / 2), kMaxNodes)); /* ahead, not for every n anew */
    }
    PsdRule rule = FixedRule(n);
    if (Error(rule, use) < rtol) {
      return rule;
    }
  }
  class_stop(
      "no momentum grid of up to %d nodes integrates the distribution function to a relative "
      "accuracy of %g; increase tol_ncdm or tol_ncdm_bg",
      kMaxNodes,
      rtol);
}

QuadratureRule ManualRule(quadrature_method method, int n, double qmax, const GBQuadParams& gb) {
  QuadratureRule rule;
  switch (method) {
    case qm_auto:
    case qm_PSD:
      break;  // PsdQuadrature
    case qm_Laguerre:
      return GaussLaguerre(n, 0., true);
    case qm_FermiDirac:
      rule = GaussFermiDirac(n);
      for (auto [x, w] : std::views::zip(rule.x, rule.w)) {
        const double weight = FermiDirac(x);
        class_test(!(weight > 0.) || !(w > 0.),
                   "qm_FermiDirac: with %d momentum bins the last lie where the Fermi-Dirac weight "
                   "is not representable",
                   n);
        w /= weight;
      }
      return rule;
    case qm_GB_Laguerre: {
      // Generalized Gauss-Laguerre on the GL weight q^(alpha+1) e^(-alpha x q),
      // i.e. the integrand q^2 * f0 with the grey-body f0 ~ q^(alpha-1) e^(-alpha x q).
      // The rule divides nodes by gb.x_times_alpha, so it is only meaningful for a
      // grey-body species. Fail loudly if it was selected without valid GB params
      // (e.g. quadrature_strategy=qm_GB_Laguerre on a non-grey-body species) rather
      // than dividing by zero into NaN abscissas.
      class_test(!gb.active || gb.x_times_alpha <= 0.,
                 "qm_GB_Laguerre requires grey-body parameters (active alpha*x > 0); it was "
                 "selected for a species that did not provide them");
      rule                 = GaussLaguerre(n, gb.alpha + 1., true);
      const double scaling = 1. / gb.x_times_alpha;
      for (auto [x, w] : std::views::zip(rule.x, rule.w)) {
        w *= pow(x, -(gb.alpha + 1.)) * scaling;  // bare weight (original node)
        x *= scaling;                             // node onto the alpha*x grid
      }
      return rule;
    }
    case qm_trapz: {
      // q = 0 counts as an extra point with weight 0.
      const double h = qmax / n;
      for (int i = 0; i < n; ++i) {
        rule.x.push_back(h + i * h);
        rule.w.push_back(i == n - 1 ? 0.5 * h : h);
      }
      return rule;
    }
    case qm_trapz_indefinite: {
      // The trapezoidal rule in t, with q = 1/t - 1. It is closed, but the distribution function goes
      // to zero in both limits, so this is a rule of n + 2 points without the outer two.
      const double h = 1. / (n + 1.);
      for (int i = 0; i < n; ++i) {
        const double t = h + i * h;
        rule.x.push_back(1. / t - 1.);
        rule.w.push_back(h / t / t);
      }
      return rule;
    }
  }
  class_stop_severe("quadrature_strategy = %d is not a rule with given nodes (1 to 5)",
                    static_cast<int>(method));
}
