#ifndef __QSS__
#define __QSS__

/******************************************/
/* Quadrature Sampling Strategy for CLASS */
/* 10/12 2010                             */
/* Thomas Tram                            */
/******************************************/
#include "common.h"
#include "function_ref.h"

enum quadrature_method {
  qm_auto,
  qm_Laguerre,
  qm_trapz_indefinite,
  qm_trapz,
  qm_GB_Laguerre,
  qm_FermiDirac,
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

/** A function of the momentum q, writing its value to the second argument: the test
 *  function psi(q) and the distribution function f0(q) both take this shape. */
using QuadratureFunction = FunctionRef<void(double q, double* value)>;

void get_qsampling(double* x,
                   double* w,
                   int* N,
                   int N_max,
                   double rtol,
                   double* qvec,
                   int qsiz,
                   QuadratureFunction test_function,
                   QuadratureFunction distribution_function);
bool get_qsampling_manual(double* x,
                          double* w,
                          double* dq,
                          int N,
                          double qmax,
                          enum quadrature_method method,
                          QuadratureFunction distribution_function,
                          const GBQuadParams& gb);
void compute_Laguerre(double* x, double* w, int N, double alpha, bool totalweight);

/** Compute the N-point Gaussian rule for the weight 1 / (exp(x) + 1) on
 *  [0, infinity). The rule is constructed from Laguerre modified moments
 *  using the modified-Chebyshev algorithm and Golub-Welsch diagonalization.
 *  It is reliable through order 17; higher orders are intentionally rejected
 *  rather than silently returning an ill-conditioned rule. */
bool compute_FermiDirac(double* x, double* w, int N);
void quadrature_gauss_legendre(double* mu, double* w8, int n, double tol);

#endif
