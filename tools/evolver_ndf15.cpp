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
	a new Jacobian, we must call "new_linearisation" to calculate a new LU
	decomposition of a matrix.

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

	If jac->use_sparse, numjac writes the non-zero entries of each column straight to a sparse
	matrix, in the compressed column format (see sparse.h). If there are too many of them, it
	goes over to the dense matrix and sets jac->use_sparse=0.

	In the sparse case, we also do partial pivoting, but with diagonal preference. The
	structure of the equations are nearly optimal for the LU decomposition, so we don't
	want to mess it up by too many row permutations if we can avoid it. This is also why
	do not use any column permutation to pre-order the matrix.

	Every column costs one evaluation. Until 2026-12-28 columns that seemed to have no row in
	common were perturbed together. What seemed so could be wrong: a coupling below the
	rounding error of its row looked like a zero, and its effect was later charged to another
	column of the group, divided by an increment that could be many decades smaller. In a
	neutrino isocurvature mode ndf15 then never finished (#571), and in small test systems
	Newton's iterations converged to a wrong result. Without the groups the 95 runs that were
	compared (every model) take 0.4% more evaluations and no more time.
*/
#include "evolver_ndf15.h"

#include <algorithm>
#include <limits>
#include <vector>

#include "common.h"
#include "nonfinite.h"
#include "sparse.h"

void evolver_ndf15(EvolverDerivs derivs,
                   double x_ini,
                   double x_final,
                   double* y_inout,
                   int neq,
                   const EvolverOptions& options) {
  EvolverOptionsCheck(options,
                      "evolver_ndf15",
                      x_ini,
                      {EvolverFeature::MaxOrder, EvolverFeature::Stats, EvolverFeature::AbsTol});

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
  const double abstol = options.abstol; /* the floor of the error weights */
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

  std::vector<double> buffer(14 * neqp, 0.0);
  std::vector<double> dif_data(7 * neq + 1, 0.0);
  std::vector<double*> dif_ptrs(neqp);
  std::vector<int> interpidx_vec(neqp);
  struct jacobian jac;
  struct numjac_workspace nj_ws;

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

  double** dif = dif_ptrs.data();
  dif[1]       = dif_data.data();
  for (int j = 2; j <= neq; j++) {
    dif[j] = dif[j - 1] + 7; /* Set row pointers... */
  }
  dif[0]         = nullptr;
  int* interpidx = interpidx_vec.data();
  double* ynew   = y_inout - 1; /* This way y_inout is always up to date. */

  /*Initialize the jacobian:*/
  initialize_jacobian(&jac, neq);

  /* Initialize workspace for numjac: */
  initialize_numjac_workspace(&nj_ws, neq);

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

  int nfenj = 0;
  numjac(derivs, t, y, f0, &jac, &nj_ws, abstol, neq, &nfenj);
  counters.jacobians          += 1;
  counters.derivs_evaluations += nfenj;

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

  /* J f, the Jacobian being sparse or dense */
  std::fill(ddfddt + 1, ddfddt + neqp, 0.0);
  if (jac.use_sparse) {
    for (int jj = 1; jj <= neq; jj++) {
      for (int nz = jac.spJ->Ap[jj - 1]; nz < jac.spJ->Ap[jj]; nz++) {
        ddfddt[jac.spJ->Ai[nz] + 1] += jac.xjac[nz] * f0[jj];
      }
    }
  }
  else {
    for (int ii = 1; ii <= neq; ii++) {
      for (int jj = 1; jj <= neq; jj++) {
        ddfddt[ii] += (jac.dfdy[ii][jj]) * f0[jj];
      }
    }
  }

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
    new_linearisation(&jac, hinvGak, neq);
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
          invwt[j]  = 1.0 / std::max({fabs(ynew[j]), fabs(y[j]), abstol});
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

          /*Solve the linear system A*x=del by using the LU decomposition stored in jac.*/
          if (jac.use_sparse) {
            sp_lusolve(jac.Numerical.get(), rhs + 1, del + 1);
          }
          else {
            std::copy(rhs + 1, rhs + neqp, del + 1);
            jac.lu.Solve(del + 1);
          }

          counters.linear_solves += 1;
          double newnrm           = 0.0;
          for (int j = 1; j <= neq; j++) {
            newnrm     = std::max(newnrm, fabs(del[j] * invwt[j]));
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
            nfenj = 0;
            numjac(derivs, t, y, f0, &jac, &nj_ws, abstol, neq, &nfenj);
            counters.jacobians          += 1;
            counters.derivs_evaluations += (nfenj + 1);
            Jcurrent                     = true;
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

      err = 0.0;
      for (int jj = 1; jj <= neq; jj++) {
        err = std::max(err, fabs(difkp1[jj] * invwt[jj]));
      }
      err = err * erconst[k - 1];
      if (err > rtol) {
        /*Step failed */
        counters.steps_rejected += 1;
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
            double errkm1 = 0.0;
            for (int jj = 1; jj <= neq; jj++) {
              errkm1 = std::max(errkm1, fabs((dif[jj][k] + difkp1[jj]) * invwt[jj]));
            }
            errkm1            = errkm1 * erconst[k - 2];
            const double hkm1 = absh * std::max(0.1, 0.769 * pow((rtol / errkm1), (1.0 / k)));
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
        double errkm1 = 0.0;
        for (int jj = 1; jj <= neq; jj++) {
          errkm1 = std::max(errkm1, fabs(dif[jj][k] * invwt[jj]));
        }
        const double hkm1 = allowed_step(1.3, errkm1 * erconst[k - 2], k - 1);
        if (hkm1 > hopt) {
          hopt = hkm1;
          kopt = k - 1;
        }
      }
      if (k < maxk) {
        double errkp1 = 0.0;
        for (int jj = 1; jj <= neq; jj++) {
          errkp1 = std::max(errkp1, fabs(dif[jj][k + 2] * invwt[jj]));
        }
        const double hkp1 = allowed_step(1.4, errkp1 * erconst[k], k + 1);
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
/* "interp_from_dif", "adjust_stepsize", "calc_C",                    */
/* "new_linearisation".                                               */
/**********************************************************************/

namespace {

/** Appends row to rows[0..count-1] unless it is already there. */
void AppendIfAbsent(int row, int* rows, int& count) {
  if (std::find(rows, rows + count, row) == rows + count) {
    rows[count++] = row;
  }
}

}  // namespace

void calc_C(struct jacobian* jac) {
  const int n   = jac->Numerical->n;
  int* Ci       = jac->Ci.data();
  int* Cp       = jac->Cp.data();
  const int* Ai = jac->spJ->Ai.data();
  const int* Ap = jac->spJ->Ap.data();
  /* Calculate sparse pattern for C = J + J'. We can use jac->Numerical->xi as
     storage, since we can't refactor when jac->repeated_pattern = 0. xi[0..n][0..n].
     At first, Cp[i+1] holds the number of elements in w[i].*/
  std::fill(Cp, Cp + n + 1, 0);
  for (int j = 0; j < n; j++) {
    for (int i = Ap[j]; i < Ap[j + 1]; i++) {
      if (Ai[i] != j) {
        /* Off the diagonal, both (i,j) and (j,i) are in the pattern of C. */
        AppendIfAbsent(Ai[i], jac->Numerical->xi[j], Cp[j + 1]);
        AppendIfAbsent(j, jac->Numerical->xi[Ai[i]], Cp[Ai[i] + 1]);
      }
    }
  }
  /* wi prepared, write sparsity pattern in Ci and Cp:*/
  int nz = 0;
  for (int j = 0; j < n; j++) {
    for (int k = 0; k < Cp[j + 1]; k++) {
      Ci[nz] = jac->Numerical->xi[j][k];
      nz++;
    }
    Cp[j + 1] += Cp[j]; /* We can update Cp here. */
  }
}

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

void new_linearisation(struct jacobian* jac, double hinvGak, int neq) {
  double* Ax;
  int i;
  int j;
  int* Ap;
  int* Ai;
  if (jac->use_sparse == 1) {
    Ap = jac->spJ->Ap.data();
    Ai = jac->spJ->Ai.data();
    Ax = jac->spJ->Ax.data();
    /* Construct jac->spJ->Ax from jac->xjac, the jacobian:*/
    for (j = 0; j < neq; j++) {
      for (i = Ap[j]; i < Ap[j + 1]; i++) {
        if (Ai[i] == j) {
          /* I'm at the diagonal */
          Ax[i] = 1.0 - hinvGak * jac->xjac[i];
        }
        else {
          Ax[i] = -hinvGak * jac->xjac[i];
        }
      }
    }
    /* Matrix constructed... */
    if (jac->new_jacobian) {
      /*I have a new pattern, and I have not done a LU decomposition
	since the last jacobian calculation, so	I need to do a full
	sparse LU-decomposition: */
      /* Find the sparsity pattern C = J + J':*/
      calc_C(jac);
      /* Calculate the optimal ordering: */
      sp_amd(jac->Cp.data(),
             jac->Ci.data(),
             neq,
             jac->cnzmax,
             jac->Numerical->q.data(),
             jac->Numerical->wamd.data());
      class_test(!sp_ludcmp(jac->Numerical.get(), jac->spJ.get(), 1e-3),
                 "Failure in sp_ludcmp. Possibly singular matrix!");
      jac->new_jacobian = false;
    }
    else {
      /* I have a repeated pattern, so I can just refactor:*/
      sp_refactor(jac->Numerical.get(), jac->spJ.get());
    }
  }
  else {
    /* Normal calculation: 1 - hinvGak J, factorised densely (dense_lu.h). */
    for (i = 1; i <= neq; i++) {
      for (j = 1; j <= neq; j++) {
        jac->lu(i - 1, j - 1) = -hinvGak * jac->dfdy[i][j];
        if (i == j) {
          jac->lu(i - 1, j - 1) += 1.0;
        }
      }
    }
    class_test(!jac->lu.Factorise(),
               "ndf15: the iteration matrix 1 - h J is singular (hinvGak = %g)",
               hinvGak);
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

/**********************************************************************/
/* Here are some routines related to the calculation of the jacobian: */
/* "numjac", "initialize_jacobian", "initialize_numjac_workspace".    */
/**********************************************************************/
namespace {

/* Stops the run when v[1..neq] (1-based, as ndf15 holds its vectors) has a NaN or
   Inf; indices are reported 0-based, as the caller's y[] and dy[] see them. probed < 0
   means v is the state (what = "y") or its derivative (what = "dy"); otherwise v is
   the derivative at the finite-difference point y + del*e_probed.

   numjac needs this because its row-maximum search compares |Fdiff| >= the running
   maximum, which is false for NaN: a NaN column leaves Rowmax at 0, and absFdelRm then
   reads through the null row pointer ydel_Fdel[0] -- a segfault rather than an error
   (UBSan, PR #495 review). The scan is O(neq) per derivs call inside numjac, which
   runs once per Jacobian, not once per step. */
void NumjacStopIfNonFinite(
    const double* v, int neq, double t, const char* what, int probed, double del) {
  const int bad = FirstNonFinite(v + 1, neq);
  if (bad < 0) {
    return;
  }
  if (probed < 0) {
    class_stop(
        "ndf15 numjac: non-finite %s[%d]=%e at x=%e. Something upstream produced "
        "NaN/Inf.",
        what,
        bad,
        v[bad + 1],
        t);
  }
  class_stop(
      "ndf15 numjac: non-finite dy[%d]=%e at x=%e when probing the Jacobian column "
      "of y[%d] (step %e). The state and its derivative are finite; the right-hand "
      "side is not, one finite-difference step away from it.",
      bad,
      v[bad + 1],
      t,
      probed,
      del);
}

/* Differences up to this many units in the last place of a row count as zero. */
constexpr double kRoundingUnits = 4.;

/* One column of the differences F(y + del e_j) - F(y), and its largest entry. */
struct ColumnProbe {
  double del;     /* the increment */
  double size;    /* |largest difference| */
  double f_moved; /* |F(y + del e_j)| in its row */
  double f_here;  /* |F(y)| in its row */
};

}  // namespace

void numjac(EvolverDerivs derivs,
            double t,
            double* y,
            double* fval,
            struct jacobian* jac,
            struct numjac_workspace* nj_ws,
            double thresh,
            int neq,
            int* nfe) {
  /*	Routine that computes the jacobian numerically, one column at a time. It is based on
	the numjac implementation in MATLAB.
  */
  const double eps    = 1e-16;
  const double br     = pow(eps, 0.875);
  const double bl     = pow(eps, 0.75);
  const double bu     = pow(eps, 0.25);
  const double facmin = pow(eps, 0.78);
  const double facmax = 0.1;

  /* Set new_jacobian flag: */
  jac->new_jacobian = true;

  NumjacStopIfNonFinite(y, neq, t, "y", -1, 0.);
  NumjacStopIfNonFinite(fval, neq, t, "dy", -1, 0.);

  double* yydel  = nj_ws->yydel.data();
  double* ffdel  = nj_ws->ffdel.data();
  double* column = nj_ws->column.data();
  std::copy(y + 1, y + neq + 1, yydel + 1);

  /* Evaluates the function at y + del e_j, into ffdel. The increment points into the region. */
  const auto probe = [&](int j, double del) {
    del      = fval[j] >= 0.0 ? fabs(del) : -fabs(del);
    yydel[j] = y[j] + del;
    derivs(t, yydel + 1, ffdel + 1);
    *nfe     += 1;
    yydel[j]  = y[j];
    NumjacStopIfNonFinite(ffdel, neq, t, "dy", j - 1, del);
    int row     = 1;
    double size = 0.0;
    for (int i = 1; i <= neq; i++) {
      const double difference = fabs(ffdel[i] - fval[i]);
      if (difference >= size) {
        size = difference;
        row  = i;
      }
    }
    return ColumnProbe{del, size, fabs(ffdel[row]), fabs(fval[row])};
  };
  /* A difference within the rounding error of its row says nothing about the entry, and divided by
     a tiny increment it can be anything: one bit of a row of size 1e30 over an increment of 1e-18
     was an entry of -2e32, which threw the state away when its column first needed a correction,
     1193 steps later (dcdm_wdm at 32 momenta). */
  const auto fill_column = [&](double del) {
    for (int i = 1; i <= neq; i++) {
      const double difference = ffdel[i] - fval[i];
      const double rounding   = kRoundingUnits * std::numeric_limits<double>::epsilon() *
                                std::max(fabs(ffdel[i]), fabs(fval[i]));
      column[i]               = fabs(difference) <= rounding ? 0.0 : difference / del;
    }
  };

  int nz = 0; /* Number of non-zeros in the sparse matrix */
  for (int j = 1; j <= neq; j++) {
    /* Select an increment del for the difference. The vector fac accounts for experience
       gained in previous calls to numjac. */
    double& fac         = jac->jacvec[j];
    const double yscale = std::max(fabs(y[j]), thresh);
    double del          = (y[j] + fac * yscale) - y[j];
    while (del == 0.0) {
      if (fac >= facmax) {
        del = thresh;
        break;
      }
      fac = std::min(100 * fac, facmax);
      del = (y[j] + fac * yscale) - y[j];
    }
    const ColumnProbe first = probe(j, del);
    fill_column(first.del);

    /* If the difference in f values is so small that the column might be just
       roundoff error, try a bigger increment. */
    if ((first.size < TINY) && (first.size <= br * std::max(first.f_moved, first.f_here))) {
      const double tmpfac = std::min(sqrt(fac), facmax);
      const double del2   = (y[j] + tmpfac * yscale) - y[j];
      if ((tmpfac != fac) && (del2 != 0.0)) {
        const ColumnProbe second = probe(j, del2);
        if (second.size * fabs(second.del) * tmpfac >= first.size * fabs(first.del)) {
          /* The new difference is more significant, so use the column computed with it, and
             adjust fac for the next call to numjac. */
          fill_column(second.del);
          const double ffscale = std::max(second.f_moved, second.f_here);
          if (second.size <= bl * ffscale) {
            /* The difference is small, so increase the increment. */
            fac = std::min(10 * tmpfac, facmax);
          }
          else if (second.size > bu * ffscale) {
            /* The difference is large, so reduce the increment. */
            fac = std::max(0.1 * tmpfac, facmin);
          }
          else {
            fac = tmpfac;
          }
        }
      }
    }

    if (jac->use_sparse) {
      int* Ap = jac->spJ->Ap.data();
      int* Ai = jac->spJ->Ai.data();
      Ap[0]   = 0;
      for (int i = 1; i <= neq; i++) {
        if ((i != j) && (column[i] == 0.0)) {
          continue;
        }
        if (nz >= jac->max_nonzero) {
          /* Too many non-zero points to take advantage of sparsity: go over to the dense
             matrix, with the columns so far. */
          jac->use_sparse = 0;
          std::fill(jac->dfdy_data_vec.begin(), jac->dfdy_data_vec.end(), 0.0);
          for (int col = 1; col < j; col++) {
            for (int k = Ap[col - 1]; k < Ap[col]; k++) {
              jac->dfdy[Ai[k] + 1][col] = jac->xjac[k];
            }
          }
          break;
        }
        Ai[nz]        = i - 1;
        jac->xjac[nz] = column[i];
        nz++;
      }
      Ap[j] = nz;
    }
    if (!jac->use_sparse) {
      for (int i = 1; i <= neq; i++) {
        jac->dfdy[i][j] = column[i];
      }
    }
  }
} /* End of numjac */

void initialize_jacobian(struct jacobian* jac, int neq) {
  int i;

  if (neq > 15) {
    jac->use_sparse = 1;
  }
  else {
    jac->use_sparse = 0;
  }
  jac->max_nonzero = static_cast<int>(std::max(3.0 * neq, 0.20 * neq * neq));
  jac->cnzmax      = 12 * jac->max_nonzero / 5;

  /*Maximal number of non-zero entries to be considered sparse */

  /*Setup memory for the pointers of the dense method:*/

  jac->dfdy_data_vec.assign(neq * neq + 1, 0.0);
  jac->dfdy.resize(neq + 1);
  jac->dfdy[0] = nullptr;
  jac->dfdy[1] = jac->dfdy_data_vec.data();
  for (i = 2; i <= neq; i++) {
    jac->dfdy[i] = jac->dfdy[i - 1] + neq; /* Set row pointers... */
  }

  jac->lu.Resize(neq);
  jac->jacvec.resize(neq + 1);

  /*Setup memory for the sparse method, if used: */
  if (jac->use_sparse) {
    jac->xjac.resize(jac->max_nonzero);
    jac->Cp.resize(neq + 1);
    jac->Ci.resize(jac->cnzmax);

    jac->Numerical = std::make_unique<sp_num>(neq);

    jac->spJ = std::make_unique<sp_mat>(neq, neq, jac->max_nonzero);
  }

  /* Initialize jacvec to sqrt(eps):*/
  for (i = 1; i <= neq; i++) {
    jac->jacvec[i] = 1.490116119384765597872e-8;
  }
}

void initialize_numjac_workspace(struct numjac_workspace* nj_ws, int neq) {
  int neqp = neq + 1;
  nj_ws->ffdel.resize(neqp);
  nj_ws->yydel.resize(neqp);
  nj_ws->column.resize(neqp);
}
