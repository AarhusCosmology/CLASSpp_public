/**
 * definitions for module trigonometric_integrals.c
 */

#ifndef __TRIGONOMETRIC_INTEGRALS__
#define __TRIGONOMETRIC_INTEGRALS__

#include "common.h"

void cosine_integral(double x, double* Ci);

void sine_integral(double x, double* Si);

/**
 * The Fourier transform of an NFW profile cut at the virial radius r_v = c r_s, at x = k r_s, times
 * ln(1 + c) - c/(1 + c):
 *
 *   cos(x) [Ci(x + xc) - Ci(x)] + sin(x) [Si(x + xc) - Si(x)] - sin(xc) / (x + xc).
 *
 * At large arguments the oscillating parts of Ci and Si are combined, which takes one sine and
 * cosine instead of five and loses no digits to their cancellation. ln x and ln(1 + c) come
 * from the caller, who needs this for many x and few c.
 */
double nfw_window_integral(double x, double ln_x, double c, double ln_1_plus_c);

#endif
