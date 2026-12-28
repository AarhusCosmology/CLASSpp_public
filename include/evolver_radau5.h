#ifndef CLASS_EVOLVER_RADAU5_H
#define CLASS_EVOLVER_RADAU5_H

/** @file evolver_radau5.h Radau IIA of order 5: implicit, L-stable and stiffly accurate.
 *
 *  Design: docs/superpowers/specs/2026-12-18-radau5-evolver-design.md
 *
 *  The three-stage collocation method of Hairer and Wanner (Solving Ordinary Differential
 *  Equations II, section IV.8, and their code RADAU5): simplified Newton iterations on the
 *  stages, transformed so that the 3n x 3n system splits into one real n x n system at
 *  gamma/h and one complex one at (alpha + i beta)/h; the embedded error estimate, with
 *  the second, non-linear estimate after a rejected step; and the collocation polynomial
 *  as dense output and as the starting guess of the next step's Newton iteration.
 *
 *  WHY IT IS HERE. It was first ported (from LASAGNA's evolver_radau5.c, by Thomas Tram)
 *  for the decaying-neutrino background, where ndf15 settles at order 3 and etd at its
 *  stiff order 2. Its use now is the neutrino density matrices after a low reheating:
 *  fortepiano-opt replaced FortEPiaNO's DLSODA by a Radau IIA solver after DLSODA stalled
 *  at tight tolerances and left 2e-4 in N_eff at 1e-6, where Radau's N_eff moved by 3e-6
 *  between tolerances of 1e-4 and 1e-6 (its report of 17 December 2026).
 *
 *  THE JACOBIAN. EvolverOptions::jacobian, when given, is called for it. Otherwise it is
 *  differenced (NumericalJacobian), at y_size right-hand sides each. It is reused across
 *  steps while Newton converges quickly (rate below 0.1), recomputed after a step on
 *  which it did not, and recomputed on a Newton failure, but not on an error-test failure:
 *  Newton converged there, which is the evidence that the Jacobian is still good.
 *
 *  THE LINEAR ALGEBRA is dense_lu.h, which ndf15 uses too: a dense LU with partial
 *  pivoting, after the rows are equilibrated, for the real and the complex system.
 *  Equilibration matters when the variables are carried at very different scales: partial
 *  pivoting then picks the pivot by the units of a row rather than by its size. A
 *  factorisation costs n^3/3 real and 4 n^3/3 real operations for the complex one.
 *  There is no LAPACK on master, and fortepiano-opt measured its factorisations as
 *  negligible next to the right-hand side; the spec says when LAPACK would come back.
 *
 *  ERROR WEIGHTS are ndf15's: a component is measured against max(|y_old|, |y_new|,
 *  abstol), and the step is accepted when the largest weighted error is below rtol, or with
 *  EvolverOptions::error_norm = rms_norm their root mean square, as in Hairer and Wanner's
 *  RADAU5. The same norm gives the first step.
 *
 *  THE STEP is kept, with its factorisation, while the proposed one is between 1 and 1.2
 *  times as long (Hairer and Wanner's QUOT1, QUOT2).
 *
 *  Honours the jacobian, stats, abstol, exact_sample_every and error_norm fields of
 *  EvolverOptions, besides what every evolver honours. A right-hand side that turns
 *  non-finite inside a step makes Newton fail and the step shrink; one that stays non-finite
 *  stops the run at the step-size floor. */

#include "evolver_options.h"

void evolver_radau5(EvolverDerivs derivs,
                    double x_ini,
                    double x_end,
                    double* y_inout,
                    int y_size,
                    const EvolverOptions& options);

#endif  // CLASS_EVOLVER_RADAU5_H
