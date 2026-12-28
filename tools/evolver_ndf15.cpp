/****************************************/
/* Stiff ODE evolver for CLASS					*/
/* 19/11 2010 													*/
/* Thomas Tram													*/
/****************************************/
/*	This is an variable order, adaptive stepsize ODE evolver for CLASS.
	It is based on the Numerical Differentiaion Formulas	of order 1-5,
	and can be used to solve stiff problems. The algorithm is described in
	[The MATLAB ODE Suite, L. F. Shampine and M. W. Reichelt, SIAM Journal
	on Scientific Computing, 18-1, 1997].

	The code will call the (*output) routine at x-values in t_vec[]. It
	will interpolate to get the y-value aswell as (optionally) the first and
	second derivative at points returned by the routine relevant_indices.
	Since the transfer function only depends on a few of these values, there
	is no need to interpolate all of them.

	Every time there is a stepsize change, we need to rebuild **dif, the matrix
	which holds the backward differences, to reflect the new stepsize. This is done
	in "adjust_stepsize" and is essentially a matrix multiplication. Every times
	there is either a stepsize change, the method order k is changed, or we compute
	a new Jacobian, we must factorise the iteration matrix again.

	The method will not recompute the Jacobian in every step, but only when the
	Newton iterations fail to converge fast enough. This feature makes the
	solver competitive even for non-stiff problems.

Statistics accumulate into a named EvolverStats and are handed back
	through EvolverOptions::stats, which is how the explicit evolvers
	report as well.
	If ppt->perturbations_verbose > 2, this statistic is printed at the end of
	each call to evolver.

	Sparsity:
	When the number of equations becomes high, too much times is spent on solving
	linear equations. Since the ODE-functions are not very coupled, one would normally
	supply a sparsity pattern of the jacobian, which would encode the couplings of the
	equations. However, this would be of some inconvenience to the users who just want
	to add some new physics without thinking too much about how the code work. So we
	pay a few more function evaluations, and calculate the full jacobian every time.

	The Jacobian and the iteration matrix are sparse as long as few enough of their entries are
	non-zero (numerical_jacobian.h). A caller with an analytic Jacobian can supply it through
	EvolverOptions::jacobian; it is then dense.

	In the sparse case, we also do partial pivoting, but with diagonal preference. The
	structure of the equations are nearly optimal for the LU decomposition, so we don't
	want to mess it up by too many row permutations if we can avoid it.
*/
#include "evolver_ndf15.h"

#include <algorithm>
#include <limits>
#include <vector>

#include "common.h"
#include "nonfinite.h"
#include "numerical_jacobian.h"

void evolver_ndf15(EvolverDerivs derivs,
                   double x_ini,
                   double x_final,
                   double* y_inout,
                   int neq,
                   const EvolverOptions& options) {
  EvolverOptionsCheck(options,
                      "evolver_ndf15",
                      x_ini,
                      {EvolverFeature::MaxOrder,
                       EvolverFeature::Stats,
                       EvolverFeature::AbsTol,
                       EvolverFeature::Jacobian,
                       EvolverFeature::ErrorNorm});

  const double rtol           = options.rtol;
  const double* t_vec         = options.x_sampling;
  const int tres              = options.x_sampling_size;
  const int* used_in_output   = options.used_in_output;
  const EvolverOutput output  = options.output.value();
  const auto& print_variables = options.print_variables;

  /* Constants: */
  double G[5]     = {1.0, 3.0 / 2.0, 11.0 / 6.0, 25.0 / 12.0, 137.0 / 60.0};
  double alpha[5] = {-37.0 / 200, -1.0 / 9.0, -8.23e-2, -4.15e-2, 0};
  double invGa[5];
  double erconst[5];
  const double abstol = options.abstol; /* the floor of the error weights, but see relax_weights */
  const double eps    = 1e-16;
  const int maxit     = 4;
  /* 0 means "the evolver's own default", which keeps "the caller asked for 5"
     distinguishable from "the caller said nothing". */
  const int maxk = options.max_order > 0 ? options.max_order : 5;

  const double t0     = x_ini;
  const double tfinal = x_final;
  const int neqp      = neq + 1;
  EvolverStats counters;

  /** Allocate memory . */

  std::vector<double> buffer(15 * neqp, 0.0);
  std::vector<double> dif_data(7 * neq + 1, 0.0);
  std::vector<double*> dif_ptrs(neqp);
  std::vector<int> interpidx_vec(neqp);

  double* f0       = buffer.data();
  double* wt       = f0 + neqp;
  double* ddfddt   = wt + neqp;
  double* pred     = ddfddt + neqp;
  double* y        = pred + neqp;
  double* invwt    = y + neqp;
  double* rhs      = invwt + neqp;
  double* psi      = rhs + neqp;
  double* difkp1   = psi + neqp;
  double* del      = difkp1 + neqp;
  double* yinterp  = del + neqp;
  double* ypinterp = yinterp + neqp;
  double* tempvec1 = ypinterp + neqp;
  double* floor_wt = tempvec1 + neqp; /* the floor of each component's weight */

  double** dif = dif_ptrs.data();
  dif[1]       = dif_data.data();
  for (int j = 2; j <= neq; j++) {
    dif[j] = dif[j - 1] + 7; /* Set row pointers... */
  }
  dif[0]         = nullptr;
  int* interpidx = interpidx_vec.data();
  double* ynew   = y_inout - 1; /* This way y_inout is always up to date. */

  /* Initialize some method parameters:*/
  for (int ii = 0; ii < 5; ii++) {
    invGa[ii]   = 1.0 / (G[ii] * (1.0 - alpha[ii]));
    erconst[ii] = alpha[ii] * G[ii] + 1.0 / (2.0 + ii);
  }

  /* Set the relevant indices which needs to be found by interpolation. */
  /* But if we want to print variables for testing purposes, just interpolate everything.. */
  for (int ii = 1; ii <= neq; ii++) {
    y[ii]         = y_inout[ii - 1];
    interpidx[ii] = print_variables.has_value() ? 1 : used_in_output[ii - 1];
  }

  /* Some CLASS-specific stuff:*/
  int next = 0;
  while (t_vec[next] < t0) {
    next++;
  }

  const double htspan = fabs(tfinal - t0);

  derivs(t0, y + 1, f0 + 1);
  counters.derivs_evaluations += 1;
  const int tdir               = (tfinal - t0) < 0.0 ? -1 : 1;
  const double hmax            = (tfinal - t0) / 10.0;
  double t                     = t0;

  const auto& analytic = options.jacobian;
  JacobianMatrix jac(neq,
                     analytic.has_value() ? JacobianMatrix::Storage::dense
                                          : JacobianMatrix::Storage::sparse_if_possible);
  NumericalJacobian numerical(neq);
  IterationMatrix iteration_matrix;
  /* The Jacobian at (t, y), whose right-hand side is f0. */
  const auto refresh_jacobian = [&]() {
    counters.jacobians += 1;
    if (analytic.has_value()) {
      (*analytic)(t, y + 1, f0 + 1, jac.FillDense());
    }
    else {
      counters.derivs_evaluations += numerical.Evaluate(derivs, t, y + 1, f0 + 1, abstol, &jac);
    }
  };
  refresh_jacobian();

  /* The norm of the errors, which component(1..neq) gives relative to their weights: the largest,
     or their root mean square (EvolverOptions::error_norm). */
  const bool rms_norm = options.error_norm.value_or(EvolverErrorNorm::max_norm) ==
                        EvolverErrorNorm::rms_norm;
  const auto norm     = [&](const auto& component) {
    if (rms_norm) {
      double sum_squares = 0.0;
      for (int jj = 1; jj <= neq; jj++) {
        const double e  = component(jj);
        sum_squares    += e * e;
      }
      return sqrt(sum_squares / neq);
    }
    double largest = 0.0;
    for (int jj = 1; jj <= neq; jj++) {
      largest = std::max(largest, fabs(component(jj)));
    }
    return largest;
  };

  bool Jcurrent = true;

  double hmin = 16.0 * eps * fabs(t);
  /*Calculate initial step */
  double rh = 0.0;

  /* wt is the error weight and keeps the absolute floor -- it is used throughout the
     integration. The INITIAL-STEP estimate below does not: a component at or below
     abstol has no relative scale yet, so max(|y|,abstol) is a constant
     unrelated to the magnitude it is about to acquire, and it would drive h0 to zero.
     See the corresponding comment in evolver_etd.cpp for the case that motivated
     this (a decay-sourced radiation density starting at exactly 0). */
  for (int jj = 1; jj <= neq; jj++) {
    wt[jj] = std::max(fabs(y[jj]), abstol);
    if (fabs(y[jj]) <= abstol) {
      continue;
    }
    rh = std::max(rh, 1.25 / sqrt(rtol) * fabs(f0[jj]) / fabs(y[jj]));
  }

  double absh = std::min(hmax, htspan);
  if (absh * rh > 1.0) {
    absh = 1.0 / rh;
  }

  absh              = std::max(absh, hmin);
  double h          = tdir * absh;
  const double tdel = (t + tdir * std::min(sqrt(eps) * std::max(fabs(t), fabs(t + h)), absh)) - t;

  derivs(t + tdel, y + 1, tempvec1 + 1);
  counters.derivs_evaluations += 1;

  jac.Multiply(f0 + 1, ddfddt + 1);

  rh = 0.0;
  for (int ii = 1; ii <= neq; ii++) {
    ddfddt[ii] += (tempvec1[ii] - f0[ii]) / tdel;
    if (fabs(y[ii]) <= abstol) {
      continue; /* same exclusion as above: no relative scale yet */
    }
    rh = std::max(rh, 1.25 * sqrt(0.5 * fabs(ddfddt[ii] / wt[ii]) / rtol));
  }
  absh = std::min(hmax, htspan);
  if (absh * rh > 1.0) {
    absh = 1.0 / rh;
  }

  absh = std::max(absh, hmin);
  h    = tdir * absh;
  /* Done calculating initial step
     Get ready to do the loop:*/
  int k           = 1; /*start at order 1 with BDF1	*/
  int klast       = k;
  double abshlast = absh;

  for (int ii = 1; ii <= neq; ii++) {
    dif[ii][1] = h * f0[ii];
  }

  double hinvGak = h * invGa[k - 1];
  int nconhk     = 0;     /* steps taken with the current h and k */
  double rate    = 0.;    /* convergence rate of Newton's iterations */
  bool havrate   = false; /* is it known for the current linearisation? */

  /* Factorises the iteration matrix 1 - hinvGak J. */
  const auto linearise = [&]() {
    iteration_matrix.Factorise(jac, hinvGak);
    counters.lu_decompositions += 1;
    havrate                     = false;
  };
  /* Takes the backward differences and the iteration matrix from the step abshlast to absh. */
  const auto change_step = [&]() {
    adjust_stepsize(dif, (absh / abshlast), neq, k);
    hinvGak = h * invGa[k - 1];
    nconhk  = 0;
    linearise();
  };
  linearise();

  /* A component that starts from zero or crosses it may need a step that t cannot resolve before its
     relative error is below rtol. When the step is about to get there, the components that fail the
     test while they are small are let off with an absolute error of kEvolverDefaultAbsTol, which is what
     the explicit evolvers ask for by default (their floor is abstol/rtol), until they have
     grown past that floor. Not from the start: with that floor throughout, P(k) of the
     perturbations is 1e-2 off instead of 1e-4 at the default tolerance. Returns whether any
     component was let off. */
  const double relaxed_floor = std::max(abstol, kEvolverDefaultAbsTol / rtol);
  std::fill(floor_wt + 1, floor_wt + neqp, abstol);
  const auto relax_weights = [&](double error_constant) {
    bool relaxed = false;
    for (int j = 1; j <= neq; j++) {
      if (std::max(fabs(y[j]), fabs(ynew[j])) < relaxed_floor && floor_wt[j] < relaxed_floor &&
          fabs(difkp1[j] * invwt[j]) * error_constant > rtol) {
        floor_wt[j] = relaxed_floor;
        relaxed     = true;
      }
    }
    return relaxed;
  };

  /* Doing main loop: */
  bool done    = false;
  bool at_hmin = false;
  double tnew  = 0.;
  while (!done) {
    hmin = std::numeric_limits<double>::epsilon();
    absh = std::min(hmax, std::max(hmin, absh));
    if (fabs(absh - hmin) < 100 * eps) {
      /* If the stepsize has not changed */
      if (at_hmin) {
        absh = abshlast; /*required by stepsize recovery */
      }
      at_hmin = true;
    }
    else {
      at_hmin = false;
    }
    h = tdir * absh;
    /* NO-PROGRESS GUARD. If h has shrunk below the floating-point resolution of t then
       t + h == t exactly and the integration cannot advance, however many steps it
       takes. This is NOT caught by the "Step size too small" test further down: that
       one sits inside the `err > rtol` branch, and in this failure mode the steps are
       ACCEPTED (h is tiny, so the local error is ~1e-12 against an rtol of 1e-5). The
       run therefore spins forever at one t, silently, looking like a slow run rather
       than a hung one.

       Measured on the decaying-NCDM sector at Gamma=1e8 (dr_N_q=20, inverse decays):
       an exponentially growing mode in the parent's l=5, bin 0 perturbation reaches
       ~1e25 at tau=6422.97 (a~0.15); the controller chases it down through
       h = 2.9e-4 -> 5.3e-14 -> 7.08e-16 against eps*t = 1.4e-12, and then 93% of all
       4.87M attempted steps land on that single t. Same class of defect as the rkdp45
       Inf-rejection grind fixed in da5d874a, and fixed the same way: turn a hang into
       an error that names where and what.

       Neither existing floor catches it, and NOT because of -ffast-math: ndf15's own
       `absh <= hmin` test uses hmin = minimum_variation = DBL_EPSILON = 2.2e-16, an
       ABSOLUTE bound, while h = 7.08e-16 at t = 6.4e3 -- above the floor yet 2000x
       too small to move t. It also sits inside the `err > rtol` branch, and these
       steps are accepted. StepMakesNoProgress is the relative test, and lives in the
       -fno-fast-math TU because `t + h == t` is algebraically `h == 0` and the
       optimiser is entitled to substitute one for the other. */
    class_test(StepMakesNoProgress(t, h),
               "ndf15: step size %e underflows the resolution of x=%e (t+h==t), so the "
               "integration cannot advance. The step controller is being driven to zero "
               "by something upstream.",
               h,
               t);
    /* Stretch the step if within 10% of tfinal-t. */
    if (1.1 * absh >= fabs(tfinal - t)) {
      h    = tfinal - t;
      absh = fabs(h);
      done = true;
    }
    if (((fabs(absh - abshlast) / absh) > 1e-6) || (k != klast)) {
      change_step();
    }
    /*		Loop for advancing one step */
    bool nofailed = true;
    double err    = 0.;
    for (;;) {
      bool gotynew = false; /* is ynew evaluated yet?*/
      while (!gotynew) {
        /* Predict a solution at t+h. */
        tnew = t + h;
        if (done) {
          tnew = tfinal; /*Hit end point exactly. */
        }
        h = tnew - t; /* Purify h. */
        /* One pass over each dif row for psi = matmul(dif(:,1:k), G(1:k)*invGa(k)),
           pred = y + sum_j dif(:,j) and ynew = pred. */
        for (int ii = 1; ii <= neq; ii++) {
          double pred_ii = y[ii];
          double psi_ii  = 0.0;
          for (int jj = 1; jj <= k; jj++) {
            double d  = dif[ii][jj];
            pred_ii  += d;
            psi_ii   += d * G[jj - 1] * invGa[k - 1];
          }
          pred[ii] = pred_ii;
          psi[ii]  = psi_ii;
          ynew[ii] = pred_ii;
        }

        /*The difference, difkp1, between pred and the final accepted
	  ynew is equal to the backward difference of ynew of order
	  k+1. Initialize to zero for the iteration to compute ynew.
	*/

        double minnrm = 0.0;
        for (int j = 1; j <= neq; j++) {
          difkp1[j] = 0.0;
          invwt[j]  = 1.0 / std::max({fabs(ynew[j]), fabs(y[j]), floor_wt[j]});
          minnrm    = std::max(minnrm, 100 * eps * fabs(ynew[j] * invwt[j]));
        }
        /* Iterate with simplified Newton method. */
        bool tooslow  = false;
        double oldnrm = 0.;
        for (int iter = 1; iter <= maxit; iter++) {
          derivs(tnew, ynew + 1, f0 + 1);
          counters.derivs_evaluations += 1;
          for (int j = 1; j <= neq; j++) {
            rhs[j] = hinvGak * f0[j] - (psi[j] + difkp1[j]);
          }

          iteration_matrix.Solve(rhs + 1, del + 1);
          counters.linear_solves += 1;
          const double newnrm     = norm([&](int j) { return del[j] * invwt[j]; });
          for (int j = 1; j <= neq; j++) {
            difkp1[j] += del[j];
            ynew[j]    = pred[j] + difkp1[j];
          }
          if (newnrm <= minnrm) {
            gotynew = true;
            break; /* Break Newton loop */
          }
          if (iter == 1) {
            if (havrate) {
              const double errit = newnrm * rate / (1.0 - rate);
              if (errit <= 0.05 * rtol) {
                gotynew = true;
                break; /* Break Newton Loop*/
              }
            }
            else {
              rate = 0.0;
            }
          }
          else if (newnrm > 0.9 * oldnrm) {
            tooslow = true;
            break; /*Break Newton lop */
          }
          else {
            rate               = std::max(0.9 * rate, newnrm / oldnrm);
            havrate            = true;
            const double errit = newnrm * rate / (1.0 - rate);
            if (errit <= 0.5 * rtol) {
              gotynew = true;
              break; /* exit newton */
            }
            if (iter == maxit) {
              tooslow = true;
              break; /*exit newton */
            }
            if (0.5 * rtol < errit * pow(rate, (maxit - iter))) {
              tooslow = true;
              break; /*exit Newton */
            }
          }
          oldnrm = newnrm;
        }
        /* A non-finite Newton iterate is a failed iteration, whatever the norms said.
           ndf15's norms are std::max reductions, and how they treat a NaN depends on
           the compiler: std::max(a, NaN) returns a as written, so on arm64 (clang) a
           NaN component "converged" and the step was ACCEPTED with a poisoned state,
           while on x86-64 (GCC, maxsd) the NaN reached newnrm and the iteration
           failed. Testing ynew here makes both take the second path: h shrinks, a NaN
           from an oversized trial step is recovered from, and a NaN that persists
           down to the step-size floor stops the run with its index below. One O(neq)
           scan per Newton attempt, against at least one derivs call and one LU solve.
           FirstNonFinite, not std::isnan, because of -ffast-math (nonfinite.h). */
        const int nonfinite = FirstNonFinite(ynew + 1, neq);
        if (nonfinite >= 0) {
          gotynew = false;
          tooslow = true;
        }
        if (tooslow) {
          counters.steps_rejected += 1;
          /*	! Speed up the iteration by forming new linearization or reducing h. */
          if (!Jcurrent) {
            derivs(t, y + 1, f0 + 1);
            counters.derivs_evaluations += 1;
            refresh_jacobian();
            Jcurrent = true;
            linearise();
          }
          else if (absh <= hmin) {
            if (nonfinite >= 0) {
              class_stop(
                  "ndf15: non-finite state at x=%e, also at the smallest step "
                  "h=%e: y[%d]=%e. Something upstream produced NaN/Inf.",
                  tnew,
                  h,
                  nonfinite,
                  ynew[nonfinite + 1]);
            }
            class_stop("Step size too small: step:%g, minimum:%g, in interval: [%g:%g]\n",
                       absh,
                       hmin,
                       t0,
                       tfinal);
          }
          else {
            abshlast = absh;
            absh     = std::max(0.3 * absh, hmin);
            h        = tdir * absh;
            done     = false;
            change_step();
          }
        }
      }
      /*end of while loop for getting ynew
	difkp1 is now the backward difference of ynew of order k+1. */

      err = norm([&](int jj) { return difkp1[jj] * invwt[jj]; }) * erconst[k - 1];
      if (err > rtol) {
        /*Step failed */
        counters.steps_rejected += 1;
        /* The next step may be ten times smaller. */
        if (StepMakesNoProgress(t, 0.1 * h) && relax_weights(erconst[k - 1])) {
          continue;
        }
        class_test(absh <= hmin,
                   "Step size too small: step:%g, minimum:%g, in interval: [%g:%g]\n",
                   absh,
                   hmin,
                   t0,
                   tfinal);
        abshlast = absh;
        if (nofailed) {
          nofailed    = false;
          double hopt = absh * std::max(0.1, 0.833 * pow((rtol / err), (1.0 / (k + 1))));
          if (k > 1) {
            const double errkm1 = norm([&](int jj) {
                                    return (dif[jj][k] + difkp1[jj]) * invwt[jj];
                                  }) *
                                  erconst[k - 2];
            const double hkm1   = absh * std::max(0.1, 0.769 * pow((rtol / errkm1), (1.0 / k)));
            if (hkm1 > hopt) {
              hopt = std::min(absh, hkm1); /* don't allow step size increase */
              k    = k - 1;
            }
          }
          absh = std::max(hmin, hopt);
        }
        else {
          absh = std::max(hmin, 0.5 * absh);
        }
        h = tdir * absh;
        if (absh < abshlast) {
          done = false;
        }
        change_step();
      }
      else {
        break; /* Succesfull step */
      }
    }
    /* End of conditionless FOR loop */
    counters.steps_accepted += 1;

    /* Update dif, row by row (dif is row-major): set k+2 and k+1, then the recurrence
       j = k..1. */
    for (int ii = 1; ii <= neq; ii++) {
      double* difi = dif[ii];
      difi[k + 2]  = difkp1[ii] - difi[k + 1];
      difi[k + 1]  = difkp1[ii];
      for (int j = k; j >= 1; j--) {
        difi[j] += difi[j + 1];
      }
    }
    /** Output **/
    while ((next < tres) && (tdir * (tnew - t_vec[next]) >= 0.0)) {
      /* Do we need to write output? */
      if (tnew == t_vec[next]) {
        output(t_vec[next], ynew + 1, f0 + 1, next);
      }
      else {
        /*Interpolate if we have overshot sample values*/
        interp_from_dif(t_vec[next], tnew, ynew, h, dif, k, yinterp, ypinterp, interpidx, neq);

        output(t_vec[next], yinterp + 1, ypinterp + 1, next);
      }
      next++;
    }
    /** End of output **/
    if (done) {
      break;
    }
    klast    = k;
    abshlast = absh;
    nconhk   = std::min(nconhk + 1, maxk + 2);
    if (nconhk >= k + 2) {
      /* The step that the error estimate of an order allows, at most ten times this one. */
      const auto allowed_step = [&](double safety, double error, int order) {
        const double shrink = safety * pow((error / rtol), (1.0 / (order + 1.0)));
        return shrink > 0.1 ? absh / shrink : 10 * absh;
      };
      double hopt = allowed_step(1.2, err, k);
      int kopt    = k;
      if (k > 1) {
        const double errkm1 = norm([&](int jj) { return dif[jj][k] * invwt[jj]; });
        const double hkm1   = allowed_step(1.3, errkm1 * erconst[k - 2], k - 1);
        if (hkm1 > hopt) {
          hopt = hkm1;
          kopt = k - 1;
        }
      }
      if (k < maxk) {
        const double errkp1 = norm([&](int jj) { return dif[jj][k + 2] * invwt[jj]; });
        const double hkp1   = allowed_step(1.4, errkp1 * erconst[k], k + 1);
        if (hkp1 > hopt) {
          hopt = hkp1;
          kopt = k + 1;
        }
      }
      if (hopt > absh) {
        absh = hopt;
        k    = kopt;
      }
    }
    /* Advance the integration one step. */
    t = tnew;
    std::copy(ynew + 1, ynew + neqp, y + 1);
    for (int j = 1; j <= neq; j++) {
      if (fabs(y[j]) >= relaxed_floor) {
        floor_wt[j] = abstol;
      }
    }
    Jcurrent = false;

    if (print_variables.has_value()) {
      derivs(tnew, ynew + 1, f0 + 1);

      (*print_variables)(tnew, ynew + 1, f0 + 1);
    }
  }

  /* a last call is compulsory to ensure that all quantitites in
     y, dy and the workspace behind derivs are updated to the
     last point in the covered range */
  derivs(tnew, ynew + 1, f0 + 1);

  if (print_variables.has_value()) {
    /** If we are printing variables, we must store the final point */
    (*print_variables)(tnew, ynew + 1, f0 + 1);
  }

  if (options.stats != nullptr) {
    *options.stats = counters;
  }
}

/**********************************************************************/
/* Here are some small routines used in evolver_ndf15:                */
/* "interp_from_dif" and "adjust_stepsize".                           */
/**********************************************************************/

/* Interpolates y and its derivative at tinterp from the backward differences in dif. */
void interp_from_dif(double tinterp,
                     double tnew,
                     const double* ynew,
                     double h,
                     double** dif,
                     int k,
                     double* yinterp,
                     double* ypinterp,
                     const int* mask,
                     int neq) {
  double fact;
  double prod;
  double sumfrac;
  double vecy[5]  = {0., 0., 0., 0., 0.};
  double vecdy[5] = {0., 0., 0., 0., 0.};
  double s;
  double sumtmp;
  double sumtmp2;

  s = (tinterp - tnew) / h;

  prod    = 1.0;
  sumfrac = 0.;
  fact    = 1.0;
  for (int j = 0; j < k; j++) {
    prod     *= (s + j);
    fact     *= (j + 1);
    sumfrac  += 1.0 / (s + j);
    vecy[j]   = prod / fact;
    vecdy[j]  = prod * sumfrac / (h * fact);
  }

  for (int index_x = 1; index_x <= neq; index_x++) {
    if (mask[index_x]) {
      sumtmp  = 0;
      sumtmp2 = 0;
      for (int j = 0; j < k; j++) {
        sumtmp  += vecy[j] * dif[index_x][j + 1];
        sumtmp2 += vecdy[j] * dif[index_x][j + 1];
      }
      yinterp[index_x]  = ynew[index_x] + sumtmp;
      ypinterp[index_x] = sumtmp2;
    }
  }
}

void adjust_stepsize(double** dif, double abshdivabshlast, int neq, int k) {
  double mydifU[5][5] = {{-1, -2, -3, -4, -5},
                         {0, 1, 3, 6, 10},
                         {0, 0, -1, -4, -10},
                         {0, 0, 0, 1, 5},
                         {0, 0, 0, 0, -1}};
  double tempvec[5];
  double mydifRU[5][5];
  int ii;
  int jj;
  int kk;

  for (ii = 1; ii <= 5; ii++) {
    mydifRU[0][ii - 1] = -ii * abshdivabshlast;
  }
  for (jj = 2; jj <= 5; jj++) {
    for (ii = 1; ii <= 5; ii++) {
      mydifRU[jj - 1][ii - 1] = mydifRU[jj - 2][ii - 1] * (1.0 - (1.0 + ii * abshdivabshlast) / jj);
    }
  }
  for (ii = 0; ii < 5; ii++) {
    for (kk = 0; kk < 5; kk++) {
      /* Save the i'th row of mydifRU */
      tempvec[kk] = mydifRU[ii][kk];
    }
    for (jj = 0; jj < 5; jj++) {
      /* Now do the matrix multiplication: */
      mydifRU[ii][jj] = 0.0;
      for (kk = 0; kk < 5; kk++) {
        mydifRU[ii][jj] += tempvec[kk] * mydifU[kk][jj];
      }
    }
  }

  for (ii = 0; ii < neq; ii++) {
    for (kk = 0; kk < k; kk++) {
      /* Save the k first values of the i'th row of dif */
      tempvec[kk] = dif[ii + 1][kk + 1];
    }
    for (jj = 0; jj < k; jj++) {
      /* Now do the matrix multiplication: */
      dif[ii + 1][jj + 1] = 0.0;
      for (kk = 0; kk < k; kk++) {
        dif[ii + 1][jj + 1] += tempvec[kk] * mydifRU[kk][jj];
      }
    }
  }
}

void fzero_Newton(FunctionRef<void(double* x, int x_size, double* F)> func,
                  double* x_inout,
                  const double* dxdF,
                  int x_size,
                  double tolx,
                  double tolF,
                  int* fevals) {
  /**Given an initial guess x[1..n] for a root in n dimensions,
     take ntrial Newton-Raphson steps to improve the root.
     Stop if the root converges in either summed absolute
     variable increments tolx or summed absolute function values tolf.*/
  int i;
  int ntrial = 20;
  double errx;
  double errf;
  bool has_converged = false;
  double toljac      = 1e-1;

  /* All arrays are indexed from 0. The Jacobian is factorised by dense_lu.h. */
  DenseLu<double> Fjac(x_size);
  std::vector<double> p_vec(x_size);
  std::vector<double> F0_vec(x_size);
  std::vector<double> delx_vec(x_size);
  std::vector<double> Fdel_vec(x_size);
  double* p    = p_vec.data();
  double* F0   = F0_vec.data();
  double* delx = delx_vec.data();
  double* Fdel = Fdel_vec.data();

  for (int k = 1; k <= ntrial; k++) {
    func(x_inout, x_size, F0);
    *fevals = *fevals + 1;

    errf = 0.0;  //fvec and Jacobian matrix in fjac.
    for (i = 1; i <= x_size; i++) {
      errf += fabs(F0[i - 1]);  //Check function convergence.
    }
    if (errf <= tolF) {
      has_converged = true;
      break;
    }

    for (int i = 0; i < x_size; ++i) {
      if (k == 1) {
        delx[i] = -dxdF[i] * F0[i];
      }
      else {
        delx[i] = -toljac * p[i];
      }
      // A residual exactly zero at the seed (or a zero Newton step in one unknown) gives a
      // zero probe, which doubling below keeps zero, and a 0/0 Jacobian column. Probe on
      // the scale the step criterion measures the unknown on instead.
      if (delx[i] == 0.) {
        delx[i] = tolx * std::max(std::fabs(x_inout[i]), 1.);
      }
    }
    /** Compute the jacobian of F: */
    std::vector<double> x_inout_backup;
    for (int j = 0; j < x_size; ++j) {
      x_inout_backup.push_back(x_inout[j]);
    }
    for (i = 1; i <= x_size; i++) {
      bool func_succeeded = false;
      for (int func_iter = 0; func_iter < 10; ++func_iter) {
        x_inout[i - 1] = x_inout_backup[i - 1] + delx[i - 1];
        try {
          func(x_inout, x_size, Fdel);
          func_succeeded = true;
          (*fevals)++;
        }
        catch (const std::exception& e) {
          // A computation error at the perturbed x is retried with another step. Anything
          // else (a bug, bad_alloc, the machine) is not about this x, and a retry would turn
          // it into the computation error below.
          if (!IsComputationError(e)) {
            throw;
          }
          func_succeeded = false;
        }
        if (func_succeeded) {
          double max_y_diff = 0.;
          for (int j = 0; j < x_size; ++j) {
            double yscal = std::max(1e-50, 0.5 * (fabs(Fdel[j]) + fabs(F0[j])));
            max_y_diff   = std::max(max_y_diff, fabs((Fdel[j] - F0[j]) / yscal));
          }
          if (max_y_diff > tolF * tolF) {
            //Significant difference
            break;
          }
          delx[i - 1] *= 2;
        }
        else {
          delx[i - 1] *= -0.5;
        }
      }
      if (!func_succeeded) {
        throw(std::runtime_error("Jacobian computation in Newtons method failed during shooting"));
      }
      for (int j = 0; j < x_size; j++) {
        Fjac(j, i - 1) = (Fdel[j] - F0[j]) / delx[i - 1];
      }
      x_inout[i - 1] -= delx[i - 1];
    }

    for (i = 0; i < x_size; i++) {
      p[i] = -F0[i];  // the Newton step solves J p = -F
    }
    class_test(!Fjac.Factorise(),
               "Newton's method: the Jacobian of the shooting is singular, so the step is "
               "undefined. Try another initial guess.");
    Fjac.Solve(p);
    errx = 0.0;                     // Check root convergence.
    for (i = 0; i < x_size; i++) {  // Update solution.
      errx       += fabs(p[i]);
      x_inout[i] += p[i];
    }
    if (errx <= tolx) {
      has_converged = true;
      break;
    }
  }

  if (!has_converged) {
    class_stop(
        "Newton's method failed to converge. Try improving initial guess on the parameters, "
        "decrease the tolerance requirements to Newtons method or increase the precision of "
        "the input function.\n");
  }
}
