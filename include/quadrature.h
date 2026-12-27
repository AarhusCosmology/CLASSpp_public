#ifndef __QSS__
#define __QSS__

/******************************************/
/* Quadrature Sampling Strategy for CLASS */
/* 10/12 2010                             */
/* Thomas Tram                            */
/******************************************/
#include <memory>
#include <vector>

#include "common.h"
#include "function_ref.h"

/** Nodes x, in increasing order, and weights w of a quadrature rule: integral g = sum w g(x). */
struct QuadratureRule {
  std::vector<double> x, w;
};

/** The n-point Gauss-Legendre rule on [-1, 1], with nodes accurate to tol. */
QuadratureRule GaussLegendre(int n, double tol);

/** The n-point Gauss-Laguerre rule, for the weight x^alpha e^-x on [0, infinity). With totalweight
 *  the weights include e^x, so that they integrate against x^alpha alone. */
QuadratureRule GaussLaguerre(int n, double alpha, bool totalweight);

/** The n-point Gauss rule for the weight 1 / (e^x + 1) on [0, infinity). */
QuadratureRule GaussFermiDirac(int n);

/** The values of quadrature_strategy. */
enum quadrature_method {
  qm_auto,
  qm_Laguerre,
  qm_trapz_indefinite,
  qm_trapz,
  qm_GB_Laguerre,
  qm_FermiDirac,
  qm_PSD,
};

/** Optional grey-body parameters threaded into manual quadrature. When
 *  `active` is false the GB-specific methods are not used. Defined here (not in
 *  a species header) so quadrature.cpp stays species-agnostic. Distinct from
 *  greybody::GreyBodyParams (the moment-solver class) — this is just the few
 *  coefficients the quadrature engine needs. */
struct GBQuadParams {
  bool active          = false;
  double alpha         = 0.;
  double x_times_alpha = 0.;
};

/** A function of the momentum q, writing its value to the second argument: the
 *  distribution function f0(q) takes this shape. */
using QuadratureFunction = FunctionRef<void(double q, double* value)>;

/** Orthonormal polynomials p_0, p_1, ... of a weight given as points t with masses mu, and the
 *  Gauss rules of that weight.
 *
 *  The recurrence b_j p_(j+1) = (t - a_j) p_j - b_(j-1) p_(j-1) comes from the Lanczos iteration
 *  on the points, reorthogonalised against all earlier vectors. The nodes of the n-point rule are
 *  the eigenvalues of the n x n matrix of a and b (Golub & Welsch, Math. Comp. 23, 221, 1969). They
 *  lie inside the range of the points, and the weights are positive, whatever the shape of the weight.
 *  A continuous weight becomes such points by a fine quadrature: the discretised Stieltjes and Lanczos
 *  procedures of Gautschi, SIAM J. Sci. Stat. Comput. 3, 289 (1982), and of his book Orthogonal
 *  Polynomials: Computation and Approximation (Oxford, 2004). */
class OrthogonalPolynomials {
 public:
  OrthogonalPolynomials(std::vector<double> t, const std::vector<double>& mu);

  /** Have the recurrence of the n-point rule ready; returns the largest order available up to
   *  n, which is smaller when the weight has fewer than n points. */
  int Extend(int n);
  /** Nodes, in increasing order, and weights of the n-point Gauss rule. */
  void GaussRule(int n, std::vector<double>& t, std::vector<double>& mu);
  /** p_0 ... p_(n-1) and their derivatives at t; after Extend(n). */
  void Evaluate(int n, double t, std::vector<double>& p, std::vector<double>& dp) const;

 private:
  std::vector<double> t_;
  double norm_ = 0.;
  std::vector<double> a_, b_;
  std::vector<std::vector<double>> basis_; /* sqrt(mu) p_j at the points */
  bool complete_ = false;
};

class WeightPolynomials;

/** Momenta q, weights w of integral f0(q) g(q) dq = sum w g(q), and d ln f0/d ln q. */
struct PsdRule {
  std::vector<double> q, w, dlnf0_dlnq;
};

/** Gauss rules of a phase-space distribution f0 itself.
 *
 *  The weight is q^2 f0(q), the number density, and the polynomials are in
 *  t = ln(1 + sqrt(q/q_mean)), with q_mean the mean momentum. A Gauss rule puts all the structure of f0
 *  into its nodes and weights, and only the functions it integrates, which are smooth in q, decide
 *  how many nodes are needed: a narrow peak costs nothing extra in the density. The q^2 removes
 *  the 1/q of a Bose-Einstein distribution. In t, the energy sqrt(q^2 + M^2) is smooth for a
 *  thermal distribution as well as for one that is decades wide, whose nodes a polynomial in q
 *  would place in its far tail.
 *
 *  dlnf0_dlnq is the derivative as the metric drivers of the Boltzmann hierarchy need it: with
 *  it, sum w q^2 g dlnf0/dlnq = - integral f0 d(q^3 g)/dq dq for every polynomial g(t) of degree
 *  below the number of nodes. It is the projection of d ln f0/d ln q on these polynomials, found
 *  by integration by parts, so f0 is never differentiated: a narrow peak, a sharp edge or the
 *  noise of a table do no harm, and energy and momentum are conserved to the accuracy of the rule.
 *  See docs/superpowers/specs/2026-12-27-psd-gauss-quadrature-design.md. */
class PsdQuadrature {
 public:
  /** f0 must outlive this object. Without knots it is sampled in equal steps of ln q; with them,
   *  panels start at the knots (those of a table, including its tail). */
  explicit PsdQuadrature(QuadratureFunction f0, const std::vector<double>& knots = {});
  ~PsdQuadrature();
  PsdQuadrature(const PsdQuadrature&)            = delete;
  PsdQuadrature& operator=(const PsdQuadrature&) = delete;
  PsdQuadrature(PsdQuadrature&&)                 = delete;
  PsdQuadrature& operator=(PsdQuadrature&&)      = delete;

  /** The Gauss rule of n nodes; an error if the distribution does not support that many. */
  PsdRule FixedRule(int n);
  /** What a grid is for, and with it the integrals AdaptiveRule tests. */
  enum class Use { Background, Perturbations, Both };
  /** The smallest Gauss rule that is accurate to rtol for every mass, from relativistic to not.
   *  For the background: energy density, pressure and pseudo-pressure. For the perturbations: rho,
   *  rho + p, the sum of the metric drivers, and two responses to a potential, which count in
   *  units of matter that clusters fully. 1/(1 + (q/q_c)^2) is that of particles that cluster
   *  below a momentum q_c, and decides for broad distributions, whose slow particles cluster like
   *  cold matter; exp(-(q/q_mean)^2/6) is free streaming, sin(q/q_mean)/(q/q_mean) without its
   *  oscillations, and decides for warm dark matter. */
  PsdRule AdaptiveRule(double rtol, Use use);

 private:
  struct TestIntegrals {
    std::vector<double> background, perturbations, response;
  };
  /** The test integrals over points q with shares mu of q^2 f0 dq. An empty dlnf0_dlnq means
   *  that its integrals are taken by parts. */
  TestIntegrals Integrate(const std::vector<double>& q,
                          const std::vector<double>& mu,
                          const std::vector<double>& dlnf0_dlnq) const;
  double Error(const PsdRule& rule, Use use);
  /** The polynomials of an n-point rule, and the coefficients of d ln f0/d ln q on them:
   *  integral q^3 f0' p_j dq = - integral q^2 f0 (3 p_j + dp_j/dlnq) dq. */
  void Prepare(int n);

  std::unique_ptr<WeightPolynomials> weight_;
  double number_ = 0.;
  std::vector<double> derivative_;
  std::unique_ptr<TestIntegrals> reference_;
};

/** The momenta q and widths dq of a quadrature_strategy with given nodes, that is any but qm_auto and
 *  qm_PSD: integral g(q) dq = sum dq g(q), whatever the distribution function. qmax is that of qm_trapz
 *  and gb that of qm_GB_Laguerre. */
QuadratureRule ManualRule(quadrature_method method, int n, double qmax, const GBQuadParams& gb);

#endif
