#pragma once

#include "function_ref.h"

/**
 * The root of func near x_guess, for one unknown: the shooting's 1D path (DoShooting) and
 * the non-linear scale of HMcode.
 *
 * First a sign change is hunted from the guess, as class_public's input_find_root does. The
 * first trial lies 1.5 Newton steps of the seed slope away (x_guess - 1.5 dxdF F(x_guess)),
 * so that it overshoots the root. A trial whose residual has the guess's sign becomes the
 * new end and the step doubles; one whose |residual| grew more than fivefold turns the hunt
 * around (the seed's slope had the wrong sign, or a local minimum is in the way); one the
 * model refuses (a computation error) or that returns a non-finite residual halves the step.
 * Brent's method then closes the bracket: inverse quadratic or secant steps where they make
 * progress, bisection where they do not, so a residual that wiggles across the bracket, which
 * sends Newton bouncing between its slopes, still converges.
 *
 * Converged means |F(x)| <= tolF and nothing else, and the last evaluation is at the returned
 * x. A sign change between two adjacent doubles with |F| above tolF at both is a jump of the
 * residual, not a root, and is refused rather than returned; any wider bracket is closed further,
 * however steep the residual or close to 0 the root.
 *
 * Every failure is a computation error (std::runtime_error, a rejected point for a sampler):
 * no sign change within the hunt's evaluations, a jump, a non-finite residual at the guess or
 * inside the bracket, or no convergence. fevals counts every call of func, refused ones too.
 */
double fzero_Brent(
    FunctionRef<double(double x)> func, double x_guess, double dxdF, double tolF, int* fevals);
