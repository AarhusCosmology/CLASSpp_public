/** @file hyperspherical.cpp Hyperspherical Bessel-function implementation.
 *
 * Thomas Tram, 11.01.2013
 *
 * This module computes hyperspherical Bessel functions.
 */

#include "hyperspherical.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <future>
#include <stdexcept>
#include <utility>

#include "function_ref.h"
#include "fzero_brent.h"
#include "thread_pool.h"

namespace {

constexpr double kOverflow = 1e200; /* where a recurrence is rescaled */

double stable_sinc(double arg) {
  const double arg2 = arg * arg;
  if (fabs(arg) < 1e-4) {
    const double arg4 = arg2 * arg2;
    return 1.0 - arg2 / 6.0 + arg4 / 120.0;
  }
  return sin(arg) / arg;
}

double stable_sinc_minus_cos(double arg) {
  const double arg2 = arg * arg;
  if (fabs(arg) < 1e-3) {
    const double arg4 = arg2 * arg2;
    return arg2 / 3.0 - arg4 / 30.0 + arg4 * arg2 / 840.0;
  }
  return stable_sinc(arg) - cos(arg);
}

void hyperspherical_phi01_exact(
    int K, double beta, double x, double sinK, double cotK, double* phi0, double* phi1) {
  const double beta2 = beta * beta;
  const double arg   = beta * x;
  const double arg2  = arg * arg;
  const double sinc  = stable_sinc(arg);

  if (K == 0) {
    *phi0 = sinc;
    if (fabs(arg) <= 1e-3) {
      const double arg4 = arg2 * arg2;
      *phi1             = arg * (1.0 / 3.0 - arg2 / 30.0 + arg4 / 840.0);
    }
    else {
      *phi1 = stable_sinc_minus_cos(arg) / arg;
    }
    return;
  }

  const double root1 = sqrt(std::max(0.0, beta2 - static_cast<double>(K)));
  if (fabs(x) < 1e-4) {
    const double x2 = x * x;
    const double x4 = x2 * x2;
    if (fabs(arg) < 1e-4) {
      *phi0 = 1.0 - x2 * (beta2 - K) / 6.0;
      *phi1 = x * root1 / 3.0 * (1.0 - (3.0 * beta2 - 7.0 * K) * x2 / 30.0);
      return;
    }

    const double chi_over_sin = 1.0 + K * x2 / 6.0 + 7.0 * x4 / 360.0;
    const double chi_cot_m1   = -K * x2 / 3.0 - x4 / 45.0;
    *phi0                     = sinc * chi_over_sin;
    *phi1 = (stable_sinc_minus_cos(arg) + sinc * chi_cot_m1) * chi_over_sin / (root1 * x);
    return;
  }

  const double chi_over_sin = x / sinK;
  const double chi_cot_m1   = x * cotK - 1.0;
  *phi0                     = sinc * chi_over_sin;
  if (root1 > 0.0) {
    *phi1 = (stable_sinc_minus_cos(arg) + sinc * chi_cot_m1) * chi_over_sin / (root1 * x);
  }
  else {
    *phi1 = 0.0;
  }
}

void ClosedModY(int l, int beta, double* y, int* phisign, int* dphisign) {
  *phisign  = 1;
  *dphisign = 1;

  while (*y > _TWOPI_) {
    *y -= _TWOPI_;
  }

  if ((*y) > _PI_) {
    *y = 2.0 * _PI_ - (*y);
    //phisign *= pow(-1,l)
    if (l % 2 == 1) {  //l is odd
      *phisign = -*phisign;
    }
    else {  //l is even
      *dphisign = -*dphisign;
    }
  }
  if ((*y) > 0.5 * _PI_) {
    *y = _PI_ - (*y);
    //phisign *= pow(-1,beta-l-1)
    if ((beta - l) % 2 == 0) {  //beta-l-1 odd
      *phisign = -*phisign;
    }
    else {  //beta-l-1 even
      *dphisign = -*dphisign;
    }
  }
}

bool get_CF1(int K, int l, double beta, double cotK, double* CF, int* isign) {
  constexpr double tiny = 1e-100;
  const double beta2    = beta * beta;
  const int maxiter     = (K == 1) ? static_cast<int>(beta - l - 10) : 1000000;
  double fj             = l * cotK;  //This is b_0
  double Cj             = fj;
  double Dj             = 0.0;
  *isign                = 1;
  for (int j = 1; j <= maxiter; j++) {
    const double sqrttmp = sqrt(beta2 - K * (l + j + 1) * (l + j + 1));
    double aj            = -sqrt(beta2 - K * (l + j) * (l + j)) / sqrttmp;
    if (j == 1) {
      aj = sqrt(beta2 - K * (l + 1) * (l + 1)) * aj;
    }
    const double bj = (2 * (l + j) + 1) / sqrttmp * cotK;
    Dj              = bj + aj * Dj;
    if (Dj == 0.0) {
      Dj = tiny;
    }
    Cj = bj + aj / Cj;
    if (Cj == 0.0) {
      Cj = tiny;
    }
    Dj                 = 1.0 / Dj;
    const double Delj  = Cj * Dj;
    fj                *= Delj;
    if (Dj < 0) {
      *isign *= -1;
    }
    if (fabs(Delj - 1.0) < DBL_EPSILON) {
      *CF = fj;
      return true;
    }
  }
  return false;
}

double CF1_from_Gegenbauer(int l, int beta, double sinK, double cotK) {
  const int n     = beta - l - 1; /* >= 0, since l < beta in the closed case */
  const int alpha = l + 1;
  const double x  = sinK * cotK;  //cos(x)
  double G;
  double dG;
  switch (n) {
    case 0:
      G  = 1;
      dG = 0;
      break;
    case 1:
      G  = 2 * alpha * x;
      dG = 2 * alpha;
      break;
    case 2:
      G  = -alpha + 2 * alpha * (1 + alpha) * x * x;
      dG = 4 * x * alpha * (1 + alpha);
      break;
    case 3:
      G  = -2 * alpha * (1 + alpha) * x + 4.0 / 3.0 * alpha * (1 + alpha) * (2 + alpha) * x * x * x;
      dG = 2 * alpha * (1 + alpha) * (2 * (2 + alpha) * x * x - 1);
      break;
    default:
      G           = 0.0;
      double Gkm2 = -alpha + 2 * alpha * (1 + alpha) * x * x;
      double Gkm1 = -2 * alpha * (1 + alpha) * x +
                    4.0 / 3.0 * alpha * (1 + alpha) * (2 + alpha) * x * x * x;
      for (int k = 4; k <= n; k++) {
        G = (2 * (k + alpha - 1) * x * Gkm1 - (k + 2 * alpha - 2) * Gkm2) / k;
        if (fabs(G) > kOverflow) {
          Gkm2 = Gkm1 / kOverflow;
          G    = G / kOverflow;
          Gkm1 = G;
        }
        else {
          Gkm2 = Gkm1;
          Gkm1 = G;
        }
      }
      //Derivative. Gkm2 is in fact Gkm1..
      dG = (-n * x * G + (n + 2 * alpha - 1) * Gkm2) / (1.0 - x * x);
  }
  //%Phi = G;
  //%dPhi = l*coty.*G-siny.*dG;
  return l * cotK - sinK * dG / G;
}

/* The recurrences in l at `chunk` nodes x at once, PhiL[l * chunk + node] for l = 0..lmax: forwards
   from the exact phi_0 and phi_1, backwards (lmax >= 1) from the continued fraction at lmax. */
void ForwardsRecurrence(int K,
                        int lmax,
                        double beta,
                        double* x,
                        double* sinK,
                        double* cotK,
                        int chunk,
                        const double* sqrtK,
                        const double* one_over_sqrtK,
                        double* PhiL) {
  for (int index_x = 0; index_x < chunk; index_x++) {
    hyperspherical_phi01_exact(K,
                               beta,
                               x[index_x],
                               sinK[index_x],
                               cotK[index_x],
                               PhiL + index_x,
                               PhiL + chunk + index_x);
  }
  for (int l = 2; l <= lmax; l++) {
    const double a             = (2 * l - 1) * one_over_sqrtK[l];
    const double b             = sqrtK[l - 1] * one_over_sqrtK[l];
    const double* __restrict m = PhiL + (l - 1) * chunk;
    const double* __restrict n = PhiL + (l - 2) * chunk;
    double* __restrict out     = PhiL + l * chunk;
    for (int index_x = 0; index_x < chunk; index_x++) {
      out[index_x] = a * cotK[index_x] * m[index_x] - b * n[index_x];
    }
  }
}

void BackwardsRecurrence(int K,
                         int lmax,
                         double beta,
                         double* x,
                         double* sinK,
                         double* cotK,
                         int chunk,
                         const double* sqrtK,
                         const double* one_over_sqrtK,
                         double* PhiL) {
  double scalevec[_HYPER_CHUNK_] = {0};
  struct Rescaling {
    int l;
    std::array<double, _HYPER_CHUNK_> factor;
  };
  std::vector<Rescaling> rescalings;

  for (int index_x = 0; index_x < chunk; index_x++) {
    double phi_top;
    double phipr1 = 0.0;
    int isign;
    if (K == 1) {
      bool cf1_found = false;
      if (beta > 1.5 * lmax) {
        cf1_found = get_CF1(K, lmax, beta, cotK[index_x], &phipr1, &isign);
      }
      if (!cf1_found) {
        phipr1 =
            CF1_from_Gegenbauer(lmax, static_cast<int>(beta + 0.2), sinK[index_x], cotK[index_x]);
      }
      phi_top = 1.0;
    }
    else {
      get_CF1(K, lmax, beta, cotK[index_x], &phipr1, &isign);
      phi_top  = isign;
      phipr1  *= phi_top;
    }

    PhiL[lmax * chunk + index_x]       = phi_top;
    PhiL[(lmax - 1) * chunk + index_x] = one_over_sqrtK[lmax] *
                                         ((lmax + 1) * cotK[index_x] * phi_top + phipr1);
  }
  for (int l = lmax - 2; l >= 0; l--) {
    //Use recurrence Phi_{l} = --Phi_{l+1} + -- Phi_{l+2}
    const double a             = (2 * l + 3) * one_over_sqrtK[l + 1];
    const double b             = sqrtK[l + 2] * one_over_sqrtK[l + 1];
    const double* __restrict m = PhiL + (l + 1) * chunk;
    const double* __restrict n = PhiL + (l + 2) * chunk;
    double* __restrict out     = PhiL + l * chunk;
    for (int index_x = 0; index_x < chunk; index_x++) {
      out[index_x] = a * cotK[index_x] * m[index_x] - b * n[index_x];
    }

    /* Check if any entry in the chunk has overflowed — the original code only
       checked index_x=0 which caused NaN in closed-model Cl spectra. */
    double maxabs = 0.0;
    for (int index_x = 0; index_x < chunk; index_x++) {
      maxabs = std::max(maxabs, fabs(PhiL[l * chunk + index_x]));
    }
    if (maxabs > kOverflow) {
      /* Continue from rows l and l+1 rescaled, and remember the factors: the rows above get the
         product of all their factors in the single pass at the end. */
      Rescaling& rescaling = rescalings.emplace_back();
      rescaling.l          = l;
      for (int index_x = 0; index_x < chunk; index_x++) {
        rescaling.factor[index_x]        = fabs(1.0 / PhiL[l * chunk + index_x]);
        PhiL[l * chunk + index_x]       *= rescaling.factor[index_x];
        PhiL[(l + 1) * chunk + index_x] *= rescaling.factor[index_x];
      }
    }
  }
  /* Normalise with the larger of the exact phi0 and phi1: at chi = pi/4 and pi/2 phi0 can be
     tiny (Antony Lewis, https://github.com/lesgourg/class_public/issues/662). */
  for (int index_x = 0; index_x < chunk; index_x++) {
    double phi0_exact;
    double phi1_exact;
    hyperspherical_phi01_exact(K,
                               beta,
                               x[index_x],
                               sinK[index_x],
                               cotK[index_x],
                               &phi0_exact,
                               &phi1_exact);
    const double phi0_down = PhiL[index_x];
    const double phi1_down = PhiL[chunk + index_x];
    const bool phi0_larger = fabs(phi0_exact) >= fabs(phi1_exact);
    const bool use_phi0    = phi0_larger ? fabs(phi0_down) > 1e-280 : fabs(phi1_down) <= 1e-280;
    scalevec[index_x]      = use_phi0 ? phi0_exact / phi0_down : phi1_exact / phi1_down;
  }
  /* Upwards in l, a rescaling made at row l also holds for the rows above it; rows l and l+1
     have had theirs. */
  int next = static_cast<int>(rescalings.size()) - 1;
  for (int k = 0; k <= lmax; k++) {
    while (next >= 0 && rescalings[next].l + 2 == k) {
      for (int index_x = 0; index_x < chunk; index_x++) {
        scalevec[index_x] *= rescalings[next].factor[index_x];
      }
      next--;
    }
    for (int index_x = 0; index_x < chunk; index_x++) {
      PhiL[k * chunk + index_x] *= scalevec[index_x];
    }
  }
}

double cheb(double x, int n, const double A[]) {
  const double u = 2 * x - 1.0;
  const double y = 2 * u;
  double b       = 0.0;
  double d       = A[n - 1];
  for (int j = (n - 1); j > 1; j--) {
    const double c = b;
    b              = d;
    d              = y * b - c + A[j - 1];
  }
  return u * d - b + 0.5 * A[0];
}

double airy_1(double z) {
  const double A[5]  = {1.1282427601, -0.6803534e-4, 0.16687e-6, -0.128e-8, 0.2e-10};
  const double B[5]  = {0.7822108673e-1, -0.6895649e-4, 0.32857e-6, -0.37e-8, 0.7e-10};
  const double x     = -z;
  const double zeta  = 2.0 / 3.0 * x * sqrt(x);
  const double theta = zeta + 0.25 * _PI_;
  const double y     = pow(7.0 / x, 3);
  const double FA    = cheb(y, 5, A);
  const double FB    = cheb(y, 5, B) / zeta;

  return pow(x, -0.25) * (sin(theta) * FA - cos(theta) * FB);
}

double airy_2(double z) {
  const double A[17] = {0.11535880704,
                        0.6542816649e-1,
                        0.26091774326,
                        0.21959346500,
                        0.12476382168,
                        -0.43476292594,
                        0.28357718605,
                        -0.9751797082e-1,
                        0.2182551823e-1,
                        -0.350454097e-2,
                        0.42778312e-3,
                        -0.4127564e-4,
                        0.323880e-5,
                        -0.21123e-6,
                        0.1165e-7,
                        -0.55e-9,
                        0.2e-10};
  const double B[16] = {0.10888288487,
                        -0.17511655051,
                        0.13887871101,
                        -0.11469998998,
                        0.22377807641,
                        -0.18546243714,
                        0.8063565186e-1,
                        -0.2208847864e-1,
                        0.422444527e-2,
                        -0.60131028e-3,
                        0.6653890e-4,
                        -0.590842e-5,
                        0.43131e-6,
                        -0.2638e-7,
                        0.137e-8,
                        -0.6e-10};
  //Ej = 3^(-j/3)/Gamma(j/3);
  const double E1 = 0.355028053887817;
  const double E2 = 0.258819403792807;
  const double x  = -(z / 7.0) * (z / 7.0) * (z / 7.0);
  return E1 * cheb(x, 17, A) - E2 * z * cheb(x, 16, B);
}

double airy_3(double z) {
  const double A[20] = {1.2974695794,    -0.20230907821,   -0.45786169516,  0.12953331987,
                        0.6983827954e-1, -0.3005148746e-1, -0.493036334e-2, 0.390425474e-2,
                        -0.1546539e-4,   -0.32193999e-3,   0.3812734e-4,    0.1714935e-4,
                        -0.416096e-5,    -0.50623e-6,      0.26346e-6,      -0.281e-8,
                        -0.1122e-7,      0.120e-8,         0.31e-9,         -0.7e-10};
  return 1.0 / exp(1.75 * z) * cheb(z / 7.0, 20, A);
}

double airy_4(double z) {
  const double A[7] =
      {0.56265126169, -0.76136219e-3, 0.765252e-5, -0.14228e-6, 0.380e-8, -0.13e-9, 0.1e-10};
  const double Y    = z * sqrt(z);
  const double zeta = 2.0 / 3.0 * Y;
  const double x    = 7 * sqrt(7) / Y;
  return pow(z, -0.25) * (1.0 / exp(zeta)) * cheb(x, 7, A);
}

/** The Airy function Ai(z), by Chebyshev series on four intervals. */
double airy_cheb_approx(double z) {
  if (z <= -7) {
    return airy_1(z);
  }
  if (z <= 0) {
    return airy_2(z);
  }
  if (z < 7) {
    return airy_3(z);
  }
  return airy_4(z);
}

/** The highest l of lvec below l_WKB and its index: the recurrences run up to it. */
std::pair<int, int> RecurrenceTop(const int* lvec, int nl, int l_WKB) {
  for (int k = nl - 1; k >= 0; k--) {
    if (lvec[k] < l_WKB) {
      return {lvec[k], k};
    }
  }
  return {-10, -10};
}

/** sin_K(x) = x, sin x or sinh x for K = 0, 1, -1. */
double SinK(int K, double x) {
  return K == 0 ? x : (K == 1 ? sin(x) : sinh(x));
}

/** cot_K(x) = 1/x, cot x or coth x for K = 0, 1, -1. */
double CotK(int K, double x) {
  return 1.0 / (K == 0 ? x : (K == 1 ? tan(x) : tanh(x)));
}

/** sqrt(beta^2 - K l^2), the coefficient of the recurrences in l. */
double SqrtK(int K, double beta, int l) {
  const double beta2 = beta * beta;
  return K == 0 ? beta : sqrt(beta2 - K * static_cast<double>(l) * l);
}

/** The classical turning point, where sin_K(x) = sqrt(l(l+1)) / beta. */
double TurningPoint(int K, double beta, int l) {
  const double turning = sqrt(l * (l + 1.0)) / beta;
  return K == 0 ? turning : (K == 1 ? asin(turning) : asinh(turning));
}

/** First node index of the forwards recurrence, which is stable from the turning point on; the
 *  nodes before it take the backwards one. For small l the turning point can lie below xmin, so
 *  the index is clamped to [0, nx]. */
int ForwardsStart(int K, double beta, double xmin, double deltax, int l_recurrence_max, int nx) {
  const int xfwdidx = static_cast<int>((TurningPoint(K, beta, l_recurrence_max) - xmin) / deltax);
  return std::clamp(xfwdidx, 0, nx);
}

}  // namespace

HypersphericalInterpolationStructure::HypersphericalInterpolationStructure(int K,
                                                                           double beta,
                                                                           int nl,
                                                                           const int* lvec,
                                                                           double xmin,
                                                                           double xmax,
                                                                           double sampling,
                                                                           int l_WKB,
                                                                           double phiminabs)
    : HypersphericalInterpolationStructure(
          K,
          beta,
          nl,
          lvec,
          xmin,
          [&]() {
            const int nx = std::max(static_cast<int>((xmax - xmin) * sampling / (2 * _PI_ / beta)),
                                    2);
            return Grid{nx, (xmax - xmin) / (nx - 1.0)};
          }(),
          l_WKB,
          phiminabs,
          1) {}

HypersphericalInterpolationStructure HypersphericalInterpolationStructure::OnFixedSpacing(
    int K,
    double beta,
    int nl,
    const int* lvec,
    double xmin,
    double xmax,
    double sampling,
    int l_WKB,
    double phiminabs,
    int num_threads) {
  const double deltax = 2 * _PI_ / beta / sampling;
  int nx              = std::max(static_cast<int>(ceil((xmax - xmin) / deltax)) + 1, 2);
  /* The recurrences run over chunks of _HYPER_CHUNK_ nodes: backwards from node 0 up to the
     turning point, forwards from there. Pad so that the last chunk is a whole one, so that
     every node is computed in the same position of a full chunk whatever xmax is. */
  const int xfwdidx =
      ForwardsStart(K, beta, xmin, deltax, RecurrenceTop(lvec, nl, l_WKB).first, nx);
  const int start = (nx > xfwdidx) ? xfwdidx : 0;
  nx              = start + (nx - start + _HYPER_CHUNK_ - 1) / _HYPER_CHUNK_ * _HYPER_CHUNK_;
  return {K, beta, nl, lvec, xmin, Grid{nx, deltax}, l_WKB, phiminabs, num_threads};
}

HypersphericalInterpolationStructure::HypersphericalInterpolationStructure(int K,
                                                                           double beta,
                                                                           int nl,
                                                                           const int* lvec,
                                                                           double xmin,
                                                                           Grid grid,
                                                                           int l_WKB,
                                                                           double phiminabs,
                                                                           int num_threads) {
  /** Size the std::vector members for this geometry, then compute the values
      of Phi and dPhi to complete the interpolation structure. */
  class_test((K != 0) && (K != 1) && (K != -1), "K must be -1, 0, or 1 (got %d)", K);
  const int nx        = grid.nx;
  const double deltax = grid.deltax;
  int lmax            = lvec[nl - 1];
  //Set scalar values:
  this->beta    = beta;
  this->delta_x = deltax;
  this->l_size  = nl;
  this->x_size  = nx;
  this->K       = K;
  //Set pointervalues in pHIS:

  this->chi_at_phimin.resize(nl);
  this->x.resize(nx);
  this->sinK.resize(nx);
  this->cotK.resize(nx);
  this->phi.resize(nx * nl);
  this->dphi.resize(nx * nl);

  //Copy lvector:
  this->l.assign(lvec, lvec + nl);
  //Allocate sqrtK, and PhiL:
  std::vector<double> sqrtK(lmax + 3);
  std::vector<double> one_over_sqrtK(lmax + 3);

  // The recurrences run up to the highest l in lvec below l_WKB:
  const auto [l_recurrence_max, index_recurrence_max] = RecurrenceTop(lvec, nl, l_WKB);

  for (int j = 0; j < nx; j++) {
    this->x[j]    = xmin + j * deltax;
    this->sinK[j] = SinK(K, this->x[j]);
    this->cotK[j] = CotK(K, this->x[j]);
  }
  for (int l = 0; l <= (lmax + 2); l++) {
    sqrtK[l]          = SqrtK(K, beta, l);
    one_over_sqrtK[l] = 1.0 / sqrtK[l];
  }

  const int xfwdidx = ForwardsStart(K, beta, xmin, deltax, l_recurrence_max, nx);
  //Calculate and assign Phi and dPhi values:

  const bool hit_the_ceiling = ((K == 1) && (static_cast<int>(beta + 0.2) == (lmax + 1)));
  if (hit_the_ceiling) {
    /** Take care of special case lmax = beta-1.
        The routine below will try to compute
        Phi_{lmax+1} which is not allowed. However,
        the purpose is to calculate the derivative
        Phi'_{lmax}, and the formula is correct if we set Phi_{lmax+1} = 0.
        Since PhiL uses a chunked layout PhiL[l*chunk + index_x], we
        cannot simply set PhiL[lmax+1] = 0 (that was a scalar index).
        Instead we substitute 0.0 at the point of use in the dphi formula.
    */
    lmax--;
  }

  // Chunks of nodes: backwards recurrence up to node xfwdidx, forwards from there. They are
  // independent of each other, so the threads take the next one when they are done with one.
  std::vector<int> chunk_starts;
  for (int j = 0; j < nx;) {
    chunk_starts.push_back(j);
    j = std::min(j + _HYPER_CHUNK_, (j < xfwdidx) ? xfwdidx : nx);
  }
  // Below chi_at_phimin a function is smaller than phiminabs, and neglected. A chunk of the
  // backwards recurrence therefore starts at the first multipole that is negligible at all its
  // nodes, and the functions above that one stay zero there. The continued fraction holds at any
  // l, so the others do not change. The extra node in compute_chunks keeps the lower end of the
  // interval that contains chi_at_phimin. A few values further below are read all the same, in
  // closed models beyond the equator, where chi is folded back: kMargin makes the zeros there
  // stand for values far below phiminabs.
  // docs/superpowers/specs/2026-12-30-bessel-table-build-design.md
  constexpr double kMargin = 1e-10;
  std::vector<double> x_negligible(index_recurrence_max + 1);
  for (int k = 0; k <= index_recurrence_max; k++) {
    x_negligible[k] =
        hyperspherical_get_xmin_from_approx(K, lvec[k], beta, 0., kMargin * phiminabs);
  }
  std::atomic<size_t> next_chunk{0};
  auto compute_chunks = [&]() {
    std::vector<double> PhiL((l_recurrence_max + 3) * _HYPER_CHUNK_);
    for (size_t c = next_chunk++; c < chunk_starts.size(); c = next_chunk++) {
      const int j             = chunk_starts[c];
      const bool backwards    = j < xfwdidx;
      const auto recurrence   = backwards ? BackwardsRecurrence : ForwardsRecurrence;
      const int current_chunk = std::min(_HYPER_CHUNK_, (backwards ? xfwdidx : nx) - j);
      int index_top           = index_recurrence_max;
      if (backwards) {
        const double x_end = this->x[j + current_chunk - 1] + deltax;
        while (index_top > 0 && x_negligible[index_top - 1] > x_end) {
          index_top--;
        }
      }
      recurrence(K,
                 std::min({l_recurrence_max, lmax, lvec[index_top]}) + 1,
                 beta,
                 this->x.data() + j,
                 this->sinK.data() + j,
                 this->cotK.data() + j,
                 current_chunk,
                 sqrtK.data(),
                 one_over_sqrtK.data(),
                 PhiL.data());
      //We have now populated PhiL at x, assign Phi and dPhi for all l in lvec:
      for (int k = 0; k <= index_top; k++) {
        const int l = lvec[k];
        for (int index_x = 0; index_x < current_chunk; index_x++) {
          this->phi[k * nx + j + index_x] = PhiL[l * current_chunk + index_x];
          const double PhiL_plus_one =
              ((hit_the_ceiling && l > lmax) ? 0.0 : PhiL[(l + 1) * current_chunk + index_x]);
          this->dphi[k * nx + j + index_x] = l * this->cotK[j + index_x] *
                                                 PhiL[l * current_chunk + index_x] -
                                             sqrtK[l + 1] * PhiL_plus_one;
        }
      }
    }
  };
  const int num_tasks = std::min(num_threads, static_cast<int>(chunk_starts.size()));
  if (num_tasks <= 1) {
    compute_chunks();
  }
  else {
    Tools::TaskSystem task_system(num_tasks);
    std::vector<std::future<void>> done;
    for (int i = 0; i < num_tasks; i++) {
      done.push_back(task_system.AsyncTask(compute_chunks));
    }
    for (std::future<void>& future : done) {
      future.get();
    }
  }

  for (int k = 0; k < nl; k++) {
    this->chi_at_phimin[k] = hyperspherical_get_xmin_from_approx(K, lvec[k], beta, 0., phiminabs);
  }
}

bool hyperspherical_WKB(int K, int l, double beta, double y, double* Phi) {
  if (K == 0) {
    return false;
  }

  int phisign  = 1;
  int dphisign = 1;
  if (K == 1) {
    //Limit range to [0; pi/2]:
    const int intbeta = static_cast<int>(beta + 0.4);  //Round to nearest integer (just to be sure)
    ClosedModY(l, intbeta, &y, &phisign, &dphisign);
  }
  const double e      = 1.0 / sqrt(l * (l + 1.0));
  const double alpha  = beta * e;
  const double alpha2 = alpha * alpha;
  const double CscK   = 1.0 / SinK(K, y);
  const double ytp    = (K == 1) ? asin(1.0 / alpha) : asinh(1.0 / alpha);
  const double w      = alpha / CscK;
  const double w2     = w * w;
  double S;
  if (K == -1) {
    if (y > ytp) {
      S = alpha * log((sqrt(w2 - 1.0) + sqrt(w2 + alpha2)) / sqrt(1.0 + alpha2)) +
          atan(1.0 / alpha * sqrt((w2 + alpha2) / (w2 - 1.0))) - 0.5 * _PI_;
    }
    else {
      const double t = sqrt(1.0 - w2) / sqrt(1.0 + w2 / alpha2);
      S              = atanh(t) - alpha * atan(t / alpha);
    }
  }
  else {
    if (y > ytp) {
      const double t = sqrt(1 - w2 / alpha2) / sqrt(w2 - 1.0);
      S              = atan(t) + alpha * atan(1.0 / (t * alpha)) - 0.5 * _PI_;
    }
    else {
      S = atanh(sqrt(1.0 - w2) / sqrt(1.0 - w2 / alpha2)) -
          alpha * log((sqrt(alpha2 - w2) + sqrt(1.0 - w2)) / sqrt(alpha2 - 1.0));
    }
  }
  const double argu      = 3.0 * S / (2.0 * e);
  const double Q         = CscK * CscK - alpha2;
  const double C         = 0.5 * sqrt(alpha) / beta;
  const double airy_sign = (y > ytp) ? -1. : 1.;
  const double Ai        = airy_cheb_approx(airy_sign * pow(argu, 2.0 / 3.0));
  *Phi = phisign * 2.0 * sqrt(_PI_) * C * pow(argu, 1.0 / 6.0) * pow(fabs(Q), -0.25) * Ai * CscK;
  return true;
}

double hyperspherical_get_xmin_from_Airy(int K, int l, double beta, double xtol, double phiminabs) {
  constexpr double AIRY_SAFETY = 1e-6;
  //Start searching from turning point:
  const double xtp                   = TurningPoint(K, beta, l);
  const auto phi_wkb_minus_phiminabs = [&](double x) {
    double phi = 0.;
    hyperspherical_WKB(K, l, beta, x, &phi);
    return fabs(phi) - phiminabs;
  };

  double xnew = 0.99 * xtp;
  double Fnew = phi_wkb_minus_phiminabs(xnew);
  double xold;
  double Fold;

  const double lambda = 2 * _PI_ / (beta + 5.0);
  const double delx   = (Fnew > 0) ? -lambda : 0.25 * lambda;

  do {
    xold  = xnew;
    Fold  = Fnew;
    xnew += delx;
    if (xnew < AIRY_SAFETY) {
      xnew = AIRY_SAFETY;
      Fnew = phi_wkb_minus_phiminabs(xnew);
      if (Fnew >= 0.0) {
        return xnew;
      }
      break;
    }
    Fnew = phi_wkb_minus_phiminabs(xnew);
  } while (std::copysign(1.0, Fnew) == std::copysign(1.0, Fold));

  double xleft  = xnew;
  double Fleft  = Fnew;
  double xright = xold;
  double Fright = Fold;
  if (Fnew > 0.0) {
    std::swap(xleft, xright);
    std::swap(Fleft, Fright);
  }

  int fevals = 0;
  return fzero_Brent(phi_wkb_minus_phiminabs, xleft, Fleft, xright, Fright, 0., xtol, &fevals);
}

double hyperspherical_get_xmin_from_approx(
    int K, int l, double nu, double /*xtol*/, double phiminabs) {
  const double ldbl        = l;
  const double l_plus_half = l + 0.5;
  const double lhs         = 1.0 / l_plus_half * log(2 * phiminabs * l_plus_half);
  //Using Chebyshev cubic root, much cleaner:
  const double alpha = -2.0 * lhs / 5.0 *
                       (1.0 + 2.0 * cosh(1.0 / 3.0 * acosh(1.0 + 375.0 / (16.0 * lhs * lhs))));
  double x           = l_plus_half / cosh(alpha) / nu;
  if (K == -1) {
    //%Correct for open case:
    x *= asinh(ldbl / nu) / (ldbl / nu);
    //...and fudge for small nu:
    x *= ((nu + 0.4567) / (nu + 1.24) - 2.209e-3);
  }
  else if (K == 1) {
    //Correct for closed case if possible
    x *= asin(ldbl / nu) / (ldbl / nu);
  }
  return x;
}

void hyperspherical_bessel_direct_vector(
    int K, double beta, int* lvec, int nl, const double* xvec, int nx, double* Phi) {
  /** Evaluate Phi_l^beta(x) by direct forwards/backwards recurrence at each
      requested x, for every requested l. Keeps the numerical considerations
      that are otherwise spread across hyperspherical_HIS_create:
        - closed-case (K=1) symmetry fold into [0, pi/2] via ClosedModY,
        - turning-point stability (backwards below xfwd, forwards above),
        - maximum l in the closed case (l < beta).
      Phi is row-major: Phi[il*nx + ix]. */
  class_test((K != 0) && (K != 1) && (K != -1), "K must be -1, 0, or 1 (got %d)", K);
  class_test(beta <= 0.0, "beta must be positive (got %g)", beta);

  int lmax = 0;
  for (int il = 0; il < nl; il++) {
    class_test(lvec[il] < 0, "l must be non-negative (got %d)", lvec[il]);
    lmax = std::max(lmax, lvec[il]);
  }

  int intbeta = 0;
  if (K == 1) {
    intbeta = static_cast<int>(beta + 0.2);
    class_test(fabs(beta - intbeta) > 1e-6,
               "closed case (K=1) requires integer beta (got %g)",
               beta);
    class_test(lmax >= intbeta,
               "closed case requires l < beta; got max l=%d, beta=%d",
               lmax,
               intbeta);
  }

  // The forwards recurrence unconditionally computes PhiL[1] (using
  // one_over_sqrtK[1]) even when lmax == 0, so the arrays need at least 2
  // entries. Beyond that, only sqrtK[0..lmax] are read. Sizing to
  // max(lmax,1)+1 (rather than lmax+2/+3) keeps the fill loop below beta in the
  // closed case (lmax = beta-1), avoiding sqrt(beta^2 - l^2) for l >= beta which
  // would be a NaN.
  const int nsqrtK = std::max(lmax, 1);
  std::vector<double> sqrtK(nsqrtK + 1);
  std::vector<double> one_over_sqrtK(nsqrtK + 1);
  for (int l = 0; l <= nsqrtK; l++) {
    sqrtK[l]          = SqrtK(K, beta, l);
    one_over_sqrtK[l] = 1.0 / sqrtK[l];
  }

  const double xfwd = TurningPoint(K, beta, lmax);

  std::vector<double> PhiL(lmax + 2);

  for (int ix = 0; ix < nx; ix++) {
    double folded_y = xvec[ix];
    int phisign;
    int dphisign;
    if (K == 1) {
      /* Fold y into [0, pi/2]. The geometric fold is l-independent; the l
         argument to ClosedModY only controls its sign outputs, which are
         discarded here and recomputed per-l below. */
      ClosedModY(0, intbeta, &folded_y, &phisign, &dphisign);
    }

    double sinK = SinK(K, folded_y);
    double cotK = CotK(K, folded_y);

    /* phi_0 alone needs no recurrence, and the backwards one starts from two values. */
    if (lmax > 0 && folded_y < xfwd) {
      BackwardsRecurrence(K,
                          lmax,
                          beta,
                          &folded_y,
                          &sinK,
                          &cotK,
                          1,
                          sqrtK.data(),
                          one_over_sqrtK.data(),
                          PhiL.data());
    }
    else {
      ForwardsRecurrence(K,
                         lmax,
                         beta,
                         &folded_y,
                         &sinK,
                         &cotK,
                         1,
                         sqrtK.data(),
                         one_over_sqrtK.data(),
                         PhiL.data());
    }

    for (int il = 0; il < nl; il++) {
      const int l = lvec[il];
      double sign = 1.0;
      if (K == 1) {
        double tmp = xvec[ix];
        ClosedModY(l, intbeta, &tmp, &phisign, &dphisign);
        sign = phisign;
      }
      Phi[il * nx + ix] = sign * PhiL[l];
    }
  }
}

template <int Order, bool DoPhi, bool DoDPhi, bool DoD2Phi>
void hyperspherical_Hermite_interpolation(const HyperInterpStruct* pHIS,
                                          int nxi,
                                          int lnum,
                                          const double* xinterp,
                                          double* Phi,
                                          double* dPhi,
                                          double* d2Phi) {
  static_assert(Order == 4 || Order == 6, "implemented interpolation orders");
  static_assert(DoPhi || DoDPhi || DoD2Phi, "at least one output required");
  // Highest derivative level of the tabulated function entering the fit.
  // Everything below stays in named scalars so the hot loop lives entirely in
  // registers; do not "simplify" to arrays or level-generic helpers (interior
  // pointers defeat scalar replacement and cost ~7% of Transfer).
  constexpr int kDepth = (DoD2Phi ? 2 : DoDPhi ? 1 : 0) + Order / 2 - 1;

  const double* xvec   = pHIS->x.data();
  const double* sinKv  = pHIS->sinK.data();
  const double* cotKv  = pHIS->cotK.data();
  const double beta    = pHIS->beta;
  const double beta2   = beta * beta;
  const double deltax  = pHIS->delta_x;
  const double deltax2 = deltax * deltax;
  const int K          = pHIS->K;
  const int nx         = pHIS->x_size;
  const double* Phi_l  = pHIS->phi.data() + lnum * nx;
  const double* dPhi_l = pHIS->dphi.data() + lnum * nx;
  const int l          = pHIS->l[lnum];
  const double lxlp1   = l * (l + 1.0);
  const double xmin    = xvec[0];
  const double xmax    = xvec[nx - 1];

  // Derivative levels 0..kDepth at the left (..m) and right (..p) border of
  // the current grid interval, and the Hermite coefficients per output
  // (a: Phi, b: dPhi, c: d2Phi). Unused ones are optimized away.
  double ym              = 0;
  double dym             = 0;
  double d2ym            = 0;
  double d3ym            = 0;
  double d4ym            = 0;
  double yp              = 0;
  double dyp             = 0;
  double d2yp            = 0;
  double d3yp            = 0;
  double d4yp            = 0;
  double a1              = 0;
  double a2              = 0;
  double a3              = 0;
  double a4              = 0;
  double a5              = 0;
  double b1              = 0;
  double b2              = 0;
  double b3              = 0;
  double b4              = 0;
  double b5              = 0;
  double c1              = 0;
  double c2              = 0;
  double c3              = 0;
  double c4              = 0;
  double c5              = 0;
  double left_border     = xmax;
  double right_border    = xmin;
  double next_border     = xmin;
  int current_border_idx = 0;
  int phisign            = 1;
  int dphisign           = 1;

  for (int j = 0; j < nxi; j++) {
    double x = xinterp[j];
    //take advantage of periodicity of functions in closed case
    if (pHIS->K == 1) {
      ClosedModY(l, static_cast<int>(pHIS->beta + 0.2), &x, &phisign, &dphisign);
    }
    if ((x < xmin) || (x > xmax)) {
      //Outside interpolation region, set to zero.
      if constexpr (DoPhi) {
        Phi[j] = 0.0;
      }
      if constexpr (DoDPhi) {
        dPhi[j] = 0.0;
      }
      if constexpr (DoD2Phi) {
        d2Phi[j] = 0.0;
      }
      continue;
    }
    if ((x > right_border) || (x < left_border)) {
      if ((x > next_border) || (x < left_border)) {
        //the bounds take care of the cases x = xmin and x = xmax.
        current_border_idx = std::clamp(static_cast<int>((x - xmin) / deltax) + 1, 1, nx - 1);
        //Calculate left derivatives via the differentiated radial equation:
        ym  = Phi_l[current_border_idx - 1];
        dym = dPhi_l[current_border_idx - 1];
        if constexpr (kDepth >= 2) {
          const double cotKm  = cotKv[current_border_idx - 1];
          const double sinKm  = sinKv[current_border_idx - 1];
          const double sinKm2 = sinKm * sinKm;
          d2ym                = -2 * dym * cotKm + ym * (lxlp1 / sinKm2 - beta2 + K);
          if constexpr (kDepth >= 3) {
            d3ym = -2 * cotKm * d2ym - 2 * ym * lxlp1 * cotKm / sinKm2 +
                   dym * (K - beta2 + (2 + lxlp1) / sinKm2);
          }
          if constexpr (kDepth >= 4) {
            d4ym = -2 * cotKm * d3ym + d2ym * (K - beta2 + (4 + lxlp1) / sinKm2) +
                   dym * (-4 * (1 + lxlp1) * cotKm / sinKm2) +
                   ym * (2 * lxlp1 / sinKm2 * (2 * cotKm * cotKm + 1 / sinKm2));
          }
        }
      }
      else {
        //x>current_border but not next border: I have moved to next block.
        current_border_idx++;
        //Copy former right derivatives to left derivatives.
        ym  = yp;
        dym = dyp;
        if constexpr (kDepth >= 2) {
          d2ym = d2yp;
        }
        if constexpr (kDepth >= 3) {
          d3ym = d3yp;
        }
        if constexpr (kDepth >= 4) {
          d4ym = d4yp;
        }
      }
      left_border  = xvec[std::max(0, current_border_idx - 1)];
      right_border = xvec[current_border_idx];
      next_border  = xvec[std::min(nx - 1, current_border_idx + 1)];
      //Evaluate right derivatives:
      yp  = Phi_l[current_border_idx];
      dyp = dPhi_l[current_border_idx];
      if constexpr (kDepth >= 2) {
        const double cotKp  = cotKv[current_border_idx];
        const double sinKp  = sinKv[current_border_idx];
        const double sinKp2 = sinKp * sinKp;
        d2yp                = -2 * dyp * cotKp + yp * (lxlp1 / sinKp2 - beta2 + K);
        if constexpr (kDepth >= 3) {
          d3yp = -2 * cotKp * d2yp - 2 * yp * lxlp1 * cotKp / sinKp2 +
                 dyp * (K - beta2 + (2 + lxlp1) / sinKp2);
        }
        if constexpr (kDepth >= 4) {
          d4yp = -2 * cotKp * d3yp + d2yp * (K - beta2 + (4 + lxlp1) / sinKp2) +
                 dyp * (-4 * (1 + lxlp1) * cotKp / sinKp2) +
                 yp * (2 * lxlp1 / sinKp2 * (2 * cotKp * cotKp + 1 / sinKp2));
        }
      }
      //Calculate coefficients:
      if constexpr (Order == 4) {
        if constexpr (DoPhi) {
          a1 = dym * deltax;
          a2 = -2 * dym * deltax - dyp * deltax - 3 * ym + 3 * yp;
          a3 = dym * deltax + dyp * deltax + 2 * ym - 2 * yp;
        }
        if constexpr (DoDPhi) {
          b1 = d2ym * deltax;
          b2 = -2 * d2ym * deltax - d2yp * deltax - 3 * dym + 3 * dyp;
          b3 = d2ym * deltax + d2yp * deltax + 2 * dym - 2 * dyp;
        }
        if constexpr (DoD2Phi) {
          c1 = d3ym * deltax;
          c2 = -2 * d3ym * deltax - d3yp * deltax - 3 * d2ym + 3 * d2yp;
          c3 = d3ym * deltax + d3yp * deltax + 2 * d2ym - 2 * d2yp;
        }
      }
      else {
        if constexpr (DoPhi) {
          a1 = dym * deltax;
          a2 = 0.5 * d2ym * deltax2;
          a3 = (-1.5 * d2ym + 0.5 * d2yp) * deltax2 - (6 * dym + 4 * dyp) * deltax - 10 * (ym - yp);
          a4 = (1.5 * d2ym - d2yp) * deltax2 + (8 * dym + 7 * dyp) * deltax + 15 * (ym - yp);
          a5 = (-0.5 * d2ym + 0.5 * d2yp) * deltax2 - 3 * (dym + dyp) * deltax - 6 * (ym - yp);
        }
        if constexpr (DoDPhi) {
          b1 = d2ym * deltax;
          b2 = 0.5 * d3ym * deltax2;
          b3 = (-1.5 * d3ym + 0.5 * d3yp) * deltax2 - (6 * d2ym + 4 * d2yp) * deltax -
               10 * (dym - dyp);
          b4 = (1.5 * d3ym - d3yp) * deltax2 + (8 * d2ym + 7 * d2yp) * deltax + 15 * (dym - dyp);
          b5 = (-0.5 * d3ym + 0.5 * d3yp) * deltax2 - 3 * (d2ym + d2yp) * deltax - 6 * (dym - dyp);
        }
        if constexpr (DoD2Phi) {
          c1 = d3ym * deltax;
          c2 = 0.5 * d4ym * deltax2;
          c3 = (-1.5 * d4ym + 0.5 * d4yp) * deltax2 - (6 * d3ym + 4 * d3yp) * deltax -
               10 * (d2ym - d2yp);
          c4 = (1.5 * d4ym - d4yp) * deltax2 + (8 * d3ym + 7 * d3yp) * deltax + 15 * (d2ym - d2yp);
          c5 = (-0.5 * d4ym + 0.5 * d4yp) * deltax2 - 3 * (d3ym + d3yp) * deltax -
               6 * (d2ym - d2yp);
        }
      }
    }
    //Evaluate polynomial:
    const double z  = (x - left_border) / deltax;
    const double z2 = z * z;
    const double z3 = z2 * z;
    if constexpr (Order == 4) {
      if constexpr (DoPhi) {
        Phi[j] = (ym + a1 * z + a2 * z2 + a3 * z3) * phisign;
      }
      if constexpr (DoDPhi) {
        dPhi[j] = (dym + b1 * z + b2 * z2 + b3 * z3) * dphisign;
      }
      if constexpr (DoD2Phi) {
        d2Phi[j] = (d2ym + c1 * z + c2 * z2 + c3 * z3) * phisign;
      }
    }
    else {
      const double z4 = z2 * z2;
      const double z5 = z2 * z3;
      if constexpr (DoPhi) {
        Phi[j] = (ym + a1 * z + a2 * z2 + a3 * z3 + a4 * z4 + a5 * z5) * phisign;
      }
      if constexpr (DoDPhi) {
        dPhi[j] = (dym + b1 * z + b2 * z2 + b3 * z3 + b4 * z4 + b5 * z5) * dphisign;
      }
      if constexpr (DoD2Phi) {
        d2Phi[j] = (d2ym + c1 * z + c2 * z2 + c3 * z3 + c4 * z4 + c5 * z5) * phisign;
      }
    }
  }
}

template void hyperspherical_Hermite_interpolation<4, true, false, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<4, false, true, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<4, true, true, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<4, true, false, true>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<4, true, true, true>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<6, true, false, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<6, false, true, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<6, true, true, false>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<6, true, false, true>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
template void hyperspherical_Hermite_interpolation<6, true, true, true>(
    const HyperInterpStruct*, int, int, const double*, double*, double*, double*);
