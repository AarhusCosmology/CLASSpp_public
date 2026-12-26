/**
 * Module with tools for trigonometric integrals
 * Samuel Brieden, 2018
 */

#include "trigonometric_integrals.h"

namespace {

/** The auxiliary functions of Si and Ci for |x| > 4: Ci = f sin(x) - g cos(x),
 *  Si = pi/2 - f cos(x) - g sin(x). */
void auxiliary_functions(double x, double* f, double* g) {
  const double y = 1. / (x * x);

  *f = (1.e0 +
        y * (7.44437068161936700618e2 +
             y * (1.96396372895146869801e5 +
                  y * (2.37750310125431834034e7 +
                       y * (1.43073403821274636888e9 +
                            y * (4.33736238870432522765e10 +
                                 y * (6.40533830574022022911e11 +
                                      y * (4.20968180571076940208e12 +
                                           y * (1.00795182980368574617e13 +
                                                y * (4.94816688199951963482e12 +
                                                     y * (-4.94701168645415959931e11))))))))))) /
       (x * (1. + y * (7.46437068161927678031e2 +
                       y * (1.97865247031583951450e5 +
                            y * (2.41535670165126845144e7 +
                                 y * (1.47478952192985464958e9 +
                                      y * (4.58595115847765779830e10 +
                                           y * (7.08501308149515401563e11 +
                                                y * (5.06084464593475076774e12 +
                                                     y * (1.43468549171581016479e13 +
                                                          y * 1.11535493509914254097e13))))))))));

  *g = y *
       (1.e0 +
        y * (8.1359520115168615e2 +
             y * (2.35239181626478200e5 +
                  y * (3.12557570795778731e7 +
                       y * (2.06297595146763354e9 +
                            y * (6.83052205423625007e10 +
                                 y * (1.09049528450362786e12 +
                                      y * (7.57664583257834349e12 +
                                           y * (1.81004487464664575e13 +
                                                y * (6.43291613143049485e12 +
                                                     y * (-1.36517137670871689e12))))))))))) /
       (1. + y * (8.19595201151451564e2 +
                  y * (2.40036752835578777e5 +
                       y * (3.26026661647090822e7 +
                            y * (2.23355543278099360e9 +
                                 y * (7.87465017341829930e10 +
                                      y * (1.39866710696414565e12 +
                                           y * (1.17164723371736605e13 +
                                                y * (4.01839087307656620e13 +
                                                     y * 3.99653257887490811e13)))))))));
}

/** Ci(x) - ln x - Euler's constant for |x| <= 4, x2 = x^2 */
double small_cosine_integral(double x2) {
  return x2 *
         (-0.25e0 + x2 * (7.51851524438898291e-3 +
                          x2 * (-1.27528342240267686e-4 +
                                x2 * (1.05297363846239184e-6 +
                                      x2 * (-4.68889508144848019e-9 +
                                            x2 * (1.06480802891189243e-11 +
                                                  x2 * (-9.93728488857585407e-15))))))) /
         (1. + x2 * (1.1592605689110735e-2 +
                     x2 * (6.72126800814254432e-5 +
                           x2 * (2.55533277086129636e-7 +
                                 x2 * (6.97071295760958946e-10 +
                                       x2 * (1.38536352772778619e-12 +
                                             x2 * (1.89106054713059759e-15 +
                                                   x2 * 1.39759616731376855e-18)))))));
}

/** Si(x) / x for |x| <= 4, x2 = x^2 */
double small_sine_integral(double x2) {
  return (1.e0 + x2 * (-4.54393409816329991e-2 +
                       x2 * (1.15457225751016682e-3 +
                             x2 * (-1.41018536821330254e-5 +
                                   x2 * (9.43280809438713025e-8 +
                                         x2 * (-3.53201978997168357e-10 +
                                               x2 * (7.08240282274875911e-13 +
                                                     x2 * (-6.05338212010422477e-16)))))))) /
         (1. +
          x2 * (1.01162145739225565e-2 +
                x2 * (4.99175116169755106e-5 +
                      x2 * (1.55654986308745614e-7 +
                            x2 * (3.28067571055789734e-10 +
                                  x2 * (4.5049097575386581e-13 + x2 * 3.21107051193712168e-16))))));
}

constexpr double euler_gamma = 0.577215664901532861e0;

}  // namespace

/** this is the Cosine Integral function Ci(x) */
void cosine_integral(double x, double* Ci) {
  if (fabs(x) <= 4.) {
    *Ci = euler_gamma + log(x) + small_cosine_integral(x * x);
  }
  else {
    double f;
    double g;
    auxiliary_functions(x, &f, &g);
    *Ci = f * sin(x) - g * cos(x);
  }
}

/** this is the Sine Integral function Si(x) */
void sine_integral(double x, double* Si) {
  if (fabs(x) <= 4.) {
    *Si = x * small_sine_integral(x * x);
  }
  else {
    double f;
    double g;
    auxiliary_functions(x, &f, &g);
    *Si = _PI_ / 2. - f * cos(x) - g * sin(x);
  }
}

double nfw_window_integral(double x, double ln_x, double c, double ln_1_plus_c) {
  const double y     = x * (1. + c);
  const double sin_d = sin(x * c);
  const double cos_d = cos(x * c);
  double f;
  double g;

  /* with y = x + d, the parts of Ci and Si beyond 4 that oscillate combine:
       cos(x) Ci(y) + sin(x) Si(y) = pi/2 sin(x) + f(y) sin(d) - g(y) cos(d),
     and with d = 0 for the terms at x, where pi/2 sin(x) then cancels */
  if (x > 4.) {
    double f_x;
    double g_x;
    auxiliary_functions(x, &f_x, &g_x);
    auxiliary_functions(y, &f, &g);
    return (f - 1. / y) * sin_d - g * cos_d + g_x;
  }

  const double sin_x = sin(x);
  const double cos_x = cos(x);
  const double Si_x  = x * small_sine_integral(x * x);
  const double Ci_x  = small_cosine_integral(x * x); /* the constant and ln x are added below */
  if (y > 4.) {
    auxiliary_functions(y, &f, &g);
    return (f - 1. / y) * sin_d - g * cos_d + (_PI_ / 2. - Si_x) * sin_x -
           (euler_gamma + ln_x + Ci_x) * cos_x;
  }
  return cos_x * (ln_1_plus_c + small_cosine_integral(y * y) - Ci_x) +
         sin_x * (y * small_sine_integral(y * y) - Si_x) - sin_d / y;
}
