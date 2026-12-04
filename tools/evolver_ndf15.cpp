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

	Then, if jac->use_sparse, numjac will try to construct a sparse matrix from
	the dense matrix. If there are too many nonzero elements in the dense matrix, numjac
	will stop constructing the sparse matrix and set jac->use_sparse=false. The sparse
	matrix is stored in the compressed column format. (See sparse.h).

	In the sparse case, we also do partial pivoting, but with diagonal preference. The
	structure of the equations are nearly optimal for the LU decomposition, so we don't
	want to mess it up by too many row permutations if we can avoid it. This is also why
	do not use any column permutation to pre-order the matrix.
*/
#include "evolver_ndf15.h"

#include <limits>

#include "common.h"
#include "nonfinite.h"
//#include "perturbations.h"
#include <algorithm>
#include <vector>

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
  /* abstol was hardwired here; it is the error-weight floor, so it decides which
     variables are resolved relatively at all, and the default preserves the old
     value exactly. */
  const double abstol = options.abstol;
  double eps          = 1e-16;
  double threshold    = abstol;
  int maxit           = 4;
  /* 0 means "the evolver's own default", which keeps "the caller asked for 5"
     distinguishable from "the caller said nothing". */
  const int maxk = options.max_order > 0 ? options.max_order : 5;

  /* Logicals: */
  bool Jcurrent;
  bool havrate;
  bool done;
  bool at_hmin;
  bool nofailed;
  bool gotynew;
  bool tooslow;
  int* interpidx;

  /* Storage: */
  double* f0;
  double* y;
  double* wt;
  double* ddfddt;
  double* pred;
  double* ynew;
  double* invwt;
  double* rhs;
  double* psi;
  double* difkp1;
  double* del;
  double* yinterp;
  double* tempvec1;
  double* ypinterp;
  double* yppinterp;
  double** dif;
  struct jacobian jac;
  struct numjac_workspace nj_ws;

  /* Method variables: */
  double t;
  double t0;
  double tfinal;
  double tnew = 0;
  double rh;
  double htspan;
  double absh;
  double hmin;
  double hmax;
  double h;
  double tdel;
  double abshlast;
  double hinvGak;
  double minnrm;
  double oldnrm = 0.;
  double newnrm;
  double err;
  double hopt;
  double errkm1;
  double hkm1;
  double errit;
  double rate = 0.;
  double temp;
  double errkp1;
  double hkp1;
  double maxtmp;
  int k;
  int klast;
  int nconhk;
  int iter;
  int next;
  int kopt;
  int tdir;

  /* Misc: */
  int nfenj;
  int j;
  int ii;
  int jj;
  int numidx;
  int neqp = neq + 1;
  /* Named, rather than a six-slot int array whose meaning lived in a comment
     nearly two hundred lines above every use of it. */
  EvolverStats counters;
  int verbose = 0;

  /** Allocate memory . */

  std::vector<double> buffer(15 * neqp, 0.0);
  std::vector<double> dif_data(7 * neq + 1, 0.0);
  std::vector<double*> dif_ptrs(neqp);

  f0        = buffer.data();
  wt        = f0 + neqp;
  ddfddt    = wt + neqp;
  pred      = ddfddt + neqp;
  y         = pred + neqp;
  invwt     = y + neqp;
  rhs       = invwt + neqp;
  psi       = rhs + neqp;
  difkp1    = psi + neqp;
  del       = difkp1 + neqp;
  yinterp   = del + neqp;
  ypinterp  = yinterp + neqp;
  yppinterp = ypinterp + neqp;
  tempvec1  = yppinterp + neqp;

  dif    = dif_ptrs.data();
  dif[1] = dif_data.data();
  for (j = 2; j <= neq; j++) {
    dif[j] = dif[j - 1] + 7; /* Set row pointers... */
  }
  dif[0] = nullptr;
  for (j = 1; j <= neq; j++) {
    for (ii = 1; ii <= 7; ii++) {
      dif[j][ii] = 0.;
    }
  }

  std::vector<int> interpidx_vec(neqp);
  interpidx = interpidx_vec.data();

  /*Set pointers:*/
  ynew = y_inout - 1; /* This way y_inout is always up to date. */

  /*Initialize the jacobian:*/
  initialize_jacobian(&jac, neq);

  /* Initialize workspace for numjac: */
  initialize_numjac_workspace(&nj_ws, neq);

  /* Initialize some method parameters:*/
  for (ii = 0; ii < 5; ii++) {
    invGa[ii]   = 1.0 / (G[ii] * (1.0 - alpha[ii]));
    erconst[ii] = alpha[ii] * G[ii] + 1.0 / (2.0 + ii);
  }

  /* Set the relevant indices which needs to be found by interpolation. */
  /* But if we want to print variables for testing purposes, just interpolate everything.. */
  for (ii = 1; ii <= neq; ii++) {
    y[ii] = y_inout[ii - 1];
    if (!print_variables.has_value()) {
      interpidx[ii] = used_in_output[ii - 1];
    }
    else {
      interpidx[ii] = 1;
    }
  }
  t0     = x_ini;
  tfinal = x_final;

  /* Some CLASS-specific stuff:*/
  next = 0;
  while (t_vec[next] < t0) {
    next++;
  }

  if (verbose > 1) {
    numidx = 0;
    for (ii = 1; ii <= neq; ii++) {
      if (interpidx[ii]) {
        numidx++;
      }
    }
    printf("%d/%d ", numidx, neq);
  }

  htspan = fabs(tfinal - t0);

  derivs(t0, y + 1, f0 + 1);
  counters.derivs_evaluations += 1;
  if ((tfinal - t0) < 0.0) {
    tdir = -1;
  }
  else {
    tdir = 1;
  }
  hmax = (tfinal - t0) / 10.0;
  t    = t0;

  nfenj = 0;
  numjac(derivs, t, y, f0, &jac, &nj_ws, abstol, neq, &nfenj);
  counters.jacobians          += 1;
  counters.derivs_evaluations += nfenj;
  Jcurrent                     = true; /* True */

  hmin = 16.0 * eps * fabs(t);
  /*Calculate initial step */
  rh = 0.0;

  /* wt is the error weight and keeps the absolute floor -- it is used throughout the
     integration. The INITIAL-STEP estimate below does not: a component at or below
     `threshold` has no relative scale yet, so max(|y|,threshold) is a constant
     unrelated to the magnitude it is about to acquire, and it would drive h0 to zero.
     See the corresponding comment in evolver_etd.cpp for the case that motivated
     this (a decay-sourced radiation density starting at exactly 0). */
  for (jj = 1; jj <= neq; jj++) {
    wt[jj] = std::max(fabs(y[jj]), threshold);
    if (fabs(y[jj]) <= threshold) {
      continue;
    }
    rh = std::max(rh, 1.25 / sqrt(rtol) * fabs(f0[jj]) / fabs(y[jj]));
  }

  absh = std::min(hmax, htspan);
  if (absh * rh > 1.0) {
    absh = 1.0 / rh;
  }

  absh = std::max(absh, hmin);
  h    = tdir * absh;
  tdel = (t + tdir * std::min(sqrt(eps) * std::max(fabs(t), fabs(t + h)), absh)) - t;

  derivs(t + tdel, y + 1, tempvec1 + 1);
  counters.derivs_evaluations += 1;

  /*I assume that a full jacobi matrix is always calculated in the beginning...*/
  for (ii = 1; ii <= neq; ii++) {
    ddfddt[ii] = 0.0;
    for (jj = 1; jj <= neq; jj++) {
      ddfddt[ii] += (jac.dfdy[ii][jj]) * f0[jj];
    }
  }

  rh = 0.0;
  for (ii = 1; ii <= neq; ii++) {
    ddfddt[ii] += (tempvec1[ii] - f0[ii]) / tdel;
    if (fabs(y[ii]) <= threshold) {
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
  k        = 1; /*start at order 1 with BDF1	*/
  klast    = k;
  abshlast = absh;

  for (ii = 1; ii <= neq; ii++) {
    dif[ii][1] = h * f0[ii];
  }

  hinvGak = h * invGa[k - 1];
  nconhk  = 0; /*steps taken with current h and k*/
  new_linearisation(&jac, hinvGak, neq);
  counters.lu_decompositions += 1;
  havrate                     = false; /*false*/

  /* Doing main loop: */
  done    = false;
  at_hmin = false;
  while (!done) {
    //class_test(counters.derivs_evaluations > 1e7,
    //     "Too many steps in evolver! Current stepsize:%g, in interval: [%g:%g]\n",
    //     absh,t0,tfinal);
    /* Was threaded in as `minimum_variation`, which every caller filled with
       ppr->smallest_allowed_variation -- a parameter never read from the input
       file, so always DBL_EPSILON. Taken directly rather than passed. */
    hmin   = std::numeric_limits<double>::epsilon();
    maxtmp = std::max(hmin, absh);
    absh   = std::min(hmax, maxtmp);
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
      adjust_stepsize(dif, (absh / abshlast), neq, k);
      hinvGak = h * invGa[k - 1];
      nconhk  = 0;
      new_linearisation(&jac, hinvGak, neq);
      counters.lu_decompositions += 1;
      havrate                     = false;
    }
    /*		Loop for advancing one step */
    nofailed = true;
    for (;;) {
      gotynew = false; /* is ynew evaluated yet?*/
      while (!gotynew) {
        /* Predict a solution at t+h. */
        tnew = t + h;
        if (done) {
          tnew = tfinal; /*Hit end point exactly. */
        }
        h = tnew - t; /* Purify h. */
        /* Fused single pass over each dif row. Previously three separate reads of
           every dif row: psi = matmul(dif(:,1:k), G(1:k)*invGa(k)),
           pred = y + sum_j dif(:,j), and eqvec(pred -> ynew). The per-element
           operation order is preserved, so this is bit-identical. */
        for (ii = 1; ii <= neq; ii++) {
          double pred_ii = y[ii];
          double psi_ii  = 0.0;
          for (jj = 1; jj <= k; jj++) {
            double d  = dif[ii][jj];
            pred_ii  += d;
            psi_ii   += d * G[jj - 1] * invGa[k - 1];
          }
          pred[ii] = pred_ii;
          psi[ii]  = psi_ii;
          ynew[ii] = pred_ii; /* former eqvec(pred, ynew, neq) */
        }

        /*The difference, difkp1, between pred and the final accepted
	  ynew is equal to the backward difference of ynew of order
	  k+1. Initialize to zero for the iteration to compute ynew.
	*/

        minnrm = 0.0;
        for (j = 1; j <= neq; j++) {
          difkp1[j] = 0.0;
          maxtmp    = std::max(fabs(ynew[j]), fabs(y[j]));
          invwt[j]  = 1.0 / std::max(maxtmp, threshold);
          maxtmp    = 100 * eps * fabs(ynew[j] * invwt[j]);
          minnrm    = std::max(minnrm, maxtmp);
        }
        /* Iterate with simplified Newton method. */
        tooslow = false;
        for (iter = 1; iter <= maxit; iter++) {
          /* derivs touches only f0; psi and difkp1 are unchanged across the call,
             so the old tempvec1 = psi + difkp1 prepass is unnecessary. Folded into
             rhs below, keeping the (psi + difkp1) grouping => bit-identical. */
          derivs(tnew, ynew + 1, f0 + 1);
          counters.derivs_evaluations += 1;
          for (j = 1; j <= neq; j++) {
            rhs[j] = hinvGak * f0[j] - (psi[j] + difkp1[j]);
          }

          /*Solve the linear system A*x=del by using the LU decomposition stored in jac.*/
          if (jac.use_sparse) {
            sp_lusolve(jac.Numerical.get(), rhs + 1, del + 1);
          }
          else {
            eqvec(rhs, del, neq);
            lubksb(jac.LU.data(), neq, jac.luidx.data(), del);
          }

          counters.linear_solves += 1;
          newnrm                  = 0.0;
          /* Fused: the newnrm reduction (over del) and the difkp1/ynew update are
             independent per element, so one pass suffices. Bit-identical. */
          for (j = 1; j <= neq; j++) {
            maxtmp     = fabs(del[j] * invwt[j]);
            newnrm     = std::max(newnrm, maxtmp);
            difkp1[j] += del[j];
            ynew[j]    = pred[j] + difkp1[j];
          }
          if (newnrm <= minnrm) {
            gotynew = true;
            break; /* Break Newton loop */
          }
          if (iter == 1) {
            if (havrate) {
              errit = newnrm * rate / (1.0 - rate);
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
            rate    = std::max(0.9 * rate, newnrm / oldnrm);
            havrate = true;
            errit   = newnrm * rate / (1.0 - rate);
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
            class_test(absh <= hmin,
                       "Step size too small: step:%g, minimum:%g, in interval: [%g:%g]\n",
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
            adjust_stepsize(dif, (absh / abshlast), neq, k);
            hinvGak = h * invGa[k - 1];
            nconhk  = 0;
          }
          /* A new linearisation is needed in both cases */
          new_linearisation(&jac, hinvGak, neq);
          counters.lu_decompositions += 1;
          havrate                     = false;
        }
      }
      /*end of while loop for getting ynew
	difkp1 is now the backward difference of ynew of order k+1. */

      err = 0.0;
      for (jj = 1; jj <= neq; jj++) {
        err = std::max(err, fabs(difkp1[jj] * invwt[jj]));
      }
      err = err * erconst[k - 1];
      if (err > rtol) {
        /*Step failed */
        counters.steps_rejected += 1;
        if (absh <= hmin) {
          class_test(absh <= hmin,
                     "Step size too small: step:%g, minimum:%g, in interval: [%g:%g]\n",
                     absh,
                     hmin,
                     t0,
                     tfinal);
        }
        abshlast = absh;
        if (nofailed) {
          nofailed = false;
          hopt     = absh * std::max(0.1, 0.833 * pow((rtol / err), (1.0 / (k + 1))));
          if (k > 1) {
            errkm1 = 0.0;
            for (jj = 1; jj <= neq; jj++) {
              errkm1 = std::max(errkm1, fabs((dif[jj][k] + difkp1[jj]) * invwt[jj]));
            }
            errkm1 = errkm1 * erconst[k - 2];
            hkm1   = absh * std::max(0.1, 0.769 * pow((rtol / errkm1), (1.0 / k)));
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
        adjust_stepsize(dif, (absh / abshlast), neq, k);
        hinvGak = h * invGa[k - 1];
        nconhk  = 0;
        new_linearisation(&jac, hinvGak, neq);
        counters.lu_decompositions += 1;
        havrate                     = false;
      }
      else {
        break; /* Succesfull step */
      }
    }
    /* End of conditionless FOR loop */
    counters.steps_accepted += 1;

    /* Update dif: one row-local pass. Previously two passes, the second of which
       (j outer, ii inner) strode through memory by one full row per element since
       dif is row-major -- it touched every row's cache line k separate times. There
       is no cross-row dependency and the per-row order (set k+2, k+1, then the
       j=k..1 recurrence) is preserved, so this is bit-identical. */
    for (ii = 1; ii <= neq; ii++) {
      double* difi = dif[ii];
      difi[k + 2]  = difkp1[ii] - difi[k + 1];
      difi[k + 1]  = difkp1[ii];
      for (j = k; j >= 1; j--) {
        difi[j] += difi[j + 1];
      }
    }
    /** Output **/
    while ((next < tres) && (tdir * (tnew - t_vec[next]) >= 0.0)) {
      /* Do we need to write output? */
      if (tnew == t_vec[next]) {
        output(t_vec[next], ynew + 1, f0 + 1, next);
        // MODIFICATION BY LUC
        // All print_variables have been moved to the end of time step
        /*
	if (print_variables.has_value()){
	  (*print_variables)(t_vec[next],ynew+1,f0+1);
	}
*/
      }
      else {
        /*Interpolate if we have overshot sample values*/
        interp_from_dif(t_vec[next],
                        tnew,
                        ynew,
                        h,
                        dif,
                        k,
                        yinterp,
                        ypinterp,
                        yppinterp,
                        interpidx,
                        neq,
                        2);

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
      temp = 1.2 * pow((err / rtol), (1.0 / (k + 1.0)));
      if (temp > 0.1) {
        hopt = absh / temp;
      }
      else {
        hopt = 10 * absh;
      }
      kopt = k;
      if (k > 1) {
        errkm1 = 0.0;
        for (jj = 1; jj <= neq; jj++) {
          errkm1 = std::max(errkm1, fabs(dif[jj][k] * invwt[jj]));
        }
        errkm1 = errkm1 * erconst[k - 2];
        temp   = 1.3 * pow((errkm1 / rtol), (1.0 / k));
        if (temp > 0.1) {
          hkm1 = absh / temp;
        }
        else {
          hkm1 = 10 * absh;
        }
        if (hkm1 > hopt) {
          hopt = hkm1;
          kopt = k - 1;
        }
      }
      if (k < maxk) {
        errkp1 = 0.0;
        for (jj = 1; jj <= neq; jj++) {
          errkp1 = std::max(errkp1, fabs(dif[jj][k + 2] * invwt[jj]));
        }
        errkp1 = errkp1 * erconst[k];
        temp   = 1.4 * pow((errkp1 / rtol), (1.0 / (k + 2.0)));
        if (temp > 0.1) {
          hkp1 = absh / temp;
        }
        else {
          hkp1 = 10 * absh;
        }
        if (hkp1 > hopt) {
          hopt = hkp1;
          kopt = k + 1;
        }
      }
      if (hopt > absh) {
        absh = hopt;
        if (k != kopt) {
          k = kopt;
        }
      }
    }
    /* Advance the integration one step. */
    t = tnew;
    eqvec(ynew, y, neq);
    Jcurrent = false;

    // MODIFICATION BY LUC
    if (print_variables.has_value()) {
      derivs(tnew, ynew + 1, f0 + 1);

      (*print_variables)(tnew, ynew + 1, f0 + 1);
    }
    // end of modification
  }

  /* a last call is compulsory to ensure that all quantitites in
     y, dy and the workspace behind derivs are updated to the
     last point in the covered range */
  derivs(tnew, ynew + 1, f0 + 1);

  if (print_variables.has_value()) {
    /** If we are printing variables, we must store the final point */
    (*print_variables)(tnew, ynew + 1, f0 + 1);
  }

  if (verbose > 0) {
    printf("\n End of evolver. Next=%d, t=%e and tnew=%e.", next, t, tnew);
    printf(
        "\n Statistics: %lld accepted, %lld rejected, %lld derivs, %lld jacobians, "
        "%lld LU, %lld solves\n",
        counters.steps_accepted,
        counters.steps_rejected,
        counters.derivs_evaluations,
        counters.jacobians,
        counters.lu_decompositions,
        counters.linear_solves);
  }

  /* These six counters have been collected and discarded since this evolver was
     written; EvolverOptions::stats is how they get out. */
  if (options.stats != nullptr) {
    *options.stats = counters;
  }

  /** Deallocate memory */

  /* buffer, dif_data, dif_ptrs, interpidx_vec freed by RAII */

  uninitialize_jacobian(&jac);
  uninitialize_numjac_workspace(&nj_ws);

} /*End of program*/

/**********************************************************************/
/* Here are some small routines used in evolver_ndf15:                */
/* "interp_from_dif", "eqvec", "adjust_stepsize", "calc_C",           */
/* "new_linearisation", "relevant_indices", "ludcmp", "lubksb".       */
/**********************************************************************/

void eqvec(const double* datavec, double* emptyvec, int n) {
  for (int i = 1; i <= n; i++) {
    emptyvec[i] = datavec[i];
  }
}

void calc_C(struct jacobian* jac) {
  int nz;
  int j;
  int k;
  int n;
  int col;
  int row;
  bool duplicate;
  int* Ci;
  int* Cp;
  int* Ai;
  int* Ap;
  n  = jac->Numerical->n;
  Ci = jac->Ci.data();
  Cp = jac->Cp.data();
  Ai = jac->spJ->Ai.data();
  Ap = jac->spJ->Ap.data();
  /* Calculate sparse pattern for C = J + J'. We can use jac->Numerical->xi as
     storage, since we can't refactor when jac->repeated_pattern = 0. xi[0..n][0..n].
     At first, Cp[i+1] holds the number of elements in w[i].*/
  for (j = 0; j <= n; j++) {
    Cp[j] = 0; /* Clear Cp */
  }
  for (j = 0; j < n; j++) {
    /* Loop over columns */
    for (int i = Ap[j]; i < Ap[j + 1]; i++) {
      /* Loop over rows */
      if (Ai[i] != j) {
        /*Don't consider diagonal entries..*/
        /* Add (i,j) to sparsity pattern of C, if it does not exist: */
        duplicate = false;
        col       = j;
        row       = Ai[i];
        for (k = 0; k < Cp[col + 1]; k++) {
          /* Check for duplicates in column col:*/
          if (jac->Numerical->xi[col][k] == row) {
            duplicate = true;
            break;
          }
        }
        if (!duplicate) {
          jac->Numerical->xi[col][Cp[col + 1]] = row;
          Cp[col + 1]++;
        }
        /* Add (j,i) to sparsity pattern if it does not exist: */
        duplicate = false;
        col       = Ai[i];
        row       = j;
        for (k = 0; k < Cp[col + 1]; k++) {
          /* Check for dublicates in the Ai[i]'th column: */
          if (jac->Numerical->xi[col][k] == row) {
            duplicate = true;
            break;
          }
        }
        if (!duplicate) {
          jac->Numerical->xi[col][Cp[col + 1]] = row;
          Cp[col + 1]++;
        }
      }
    }
  }
  /* wi prepared, write sparsity pattern in Ci and Cp:*/
  nz = 0;
  for (j = 0; j < n; j++) {
    for (k = 0; k < Cp[j + 1]; k++) {
      Ci[nz] = jac->Numerical->xi[j][k];
      nz++;
    }
    Cp[j + 1] += Cp[j]; /* We can update Cp here. */
  }
}

/* Subroutine that interpolates from information stored in dif */
void interp_from_dif(double tinterp,
                     double tnew,
                     const double* ynew,
                     double h,
                     double** dif,
                     int k,
                     double* yinterp,
                     double* ypinterp,
                     double* yppinterp,
                     const int* mask,
                     int neq,
                     int output) {
  /* Output=1: only y_vector. Output=2: y and y prime. Output=3: y, yp and ypp*/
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
  double luparity;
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
      /* AMD ordering is used here. The old q = NULL natural-ordering
	 example is no longer valid now that q is a std::vector<int>. */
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
    /* Normal calculation: */
    for (i = 1; i <= neq; i++) {
      for (j = 1; j <= neq; j++) {
        jac->LU[i][j] = -hinvGak * jac->dfdy[i][j];
        if (i == j) {
          jac->LU[i][j] += 1.0;
        }
      }
    }
    /*Dense LU decomposition: */
    class_test(!ludcmp(jac->LU.data(), neq, jac->luidx.data(), &luparity, jac->LUw.data()),
               "Failure in ludcmp. Possibly singular matrix!");
  }
}

/** Helper functions */
void lubksb(double** a, int n, const int* indx, double b[]) {
  int i;
  int ii = 0;
  int ip;
  double sum;
  for (i = 1; i <= n; i++) {
    ip    = indx[i];
    sum   = b[ip];
    b[ip] = b[i];
    if (ii) {
      for (int j = ii; j <= i - 1; j++) {
        sum -= a[i][j] * b[j];
      }
    }
    else if (sum != 0.) {
      ii = i;
    }
    b[i] = sum;
  }
  for (i = n; i >= 1; i--) {
    sum = b[i];
    for (int j = i + 1; j <= n; j++) {
      sum -= a[i][j] * b[j];
    }
    b[i] = sum / a[i][i];
  }
}

bool ludcmp(double** a, int n, int* indx, double* d, double* vv) {
  int i;
  int imax = 0;
  int j;
  int k;
  double big;
  double dum;
  double sum;
  double temp;
  *d = 1.0;
  for (i = 1; i <= n; i++) {
    big = 0.0;
    for (j = 1; j <= n; j++) {
      if ((temp = fabs(a[i][j])) > big) {
        big = temp;
      }
    }
    if (big == 0.0) {
      return false;
    }
    vv[i] = 1.0 / big;
  }
  for (j = 1; j <= n; j++) {
    for (i = 1; i < j; i++) {
      sum = a[i][j];
      for (k = 1; k < i; k++) {
        sum -= a[i][k] * a[k][j];
      }
      a[i][j] = sum;
    }
    big = 0.0;
    for (i = j; i <= n; i++) {
      sum = a[i][j];
      for (k = 1; k < j; k++) {
        sum -= a[i][k] * a[k][j];
      }
      a[i][j] = sum;
      if ((dum = vv[i] * fabs(sum)) >= big) {
        big  = dum;
        imax = i;
      }
    }
    if (j != imax) {
      for (k = 1; k <= n; k++) {
        dum        = a[imax][k];
        a[imax][k] = a[j][k];
        a[j][k]    = dum;
      }
      *d       = -(*d);
      vv[imax] = vv[j];
    }
    indx[j] = imax;
    if (a[j][j] == 0.0) {
      a[j][j] = TINY;
    }
    if (j != n) {
      dum = 1.0 / (a[j][j]);
      for (i = j + 1; i <= n; i++) {
        a[i][j] *= dum;
      }
    }
  }
  return true;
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
  int* indx;
  int ntrial = 20;
  double errx;
  double errf;
  double d;
  double* F0;
  double* Fdel;
  double** Fjac;
  double* p;
  double* lu_work;
  bool has_converged = false;
  double toljac      = 1e-1;
  double* delx;

  /** All arrays are indexed as [0, n-1] with the exception of p, indx,
      lu_work and Fjac, since they are passed to ludcmp and lubksb. */
  std::vector<int> indx_vec(x_size + 1);
  std::vector<double> p_vec(x_size + 1);
  std::vector<double> lu_work_vec(x_size + 1);
  std::vector<double> Fjac_data(x_size * x_size + 1);
  std::vector<double*> Fjac_ptrs(x_size + 1);
  Fjac_ptrs[0] = nullptr;
  Fjac_ptrs[1] = Fjac_data.data();
  for (i = 2; i <= x_size; i++) {
    Fjac_ptrs[i] = Fjac_ptrs[i - 1] + x_size;
  }

  std::vector<double> F0_vec(x_size);
  std::vector<double> delx_vec(x_size);
  std::vector<double> Fdel_vec(x_size);

  indx    = indx_vec.data();
  p       = p_vec.data();
  lu_work = lu_work_vec.data();
  Fjac    = Fjac_ptrs.data();
  F0      = F0_vec.data();
  delx    = delx_vec.data();
  Fdel    = Fdel_vec.data();

  for (int k = 1; k <= ntrial; k++) {
    //printf("x = [%f, %f], delx = [%e, %e]\n", x_inout[0],x_inout[1],delx[0],delx[1]);
    func(x_inout, x_size, F0);
    //printf("F0 = [%f, %f]\n",F0[0],F0[1]);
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
        delx[i] = -toljac * p[i + 1];
      }
      // A residual exactly zero at the seed (or a zero Newton step in one unknown) gives a
      // zero probe, which doubling below keeps zero, and a 0/0 Jacobian column. Probe on
      // the scale the step criterion measures the unknown on instead.
      if (delx[i] == 0.) {
        delx[i] = tolx * std::max(std::fabs(x_inout[i]), 1.);
      }
    }
    /** Compute the jacobian of F: */
    //printf("Jacobian computation: \n ======================== \n");
    std::vector<double> x_inout_backup;
    for (int j = 0; j < x_size; ++j) {
      x_inout_backup.push_back(x_inout[j]);
    }
    for (i = 1; i <= x_size; i++) {
      //printf("x = [%f, %f], delx = [%e, %e]\n",x_inout[0],x_inout[1],delx[0],delx[1]);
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
      //printf("F = [%f, %f]\n",Fdel[0],Fdel[1]);
      for (int j = 1; j <= x_size; j++) {
        Fjac[j][i] = (Fdel[j - 1] - F0[j - 1]) / delx[i - 1];
      }
      x_inout[i - 1] -= delx[i - 1];
    }
    //printf(" ======================== \n");

    for (i = 1; i <= x_size; i++) {
      p[i] = -F0[i - 1];  //Right-hand side of linear equations.
    }
    ludcmp(Fjac, x_size, indx, &d, lu_work);  //Solve linear equations using LU decomposition.
    lubksb(Fjac, x_size, indx, p);
    errx = 0.0;                      //Check root convergence.
    for (i = 1; i <= x_size; i++) {  //Update solution.
      errx           += fabs(p[i]);
      x_inout[i - 1] += p[i];
    }
    if (errx <= tolx) {
      has_converged = true;
      break;
    }
  }

  /* Memory freed by RAII (vectors go out of scope) */

  if (!has_converged) {
    class_stop(
        "Newton's method failed to converge. Try improving initial guess on the parameters, "
        "decrease the tolerance requirements to Newtons method or increase the precision of "
        "the input function.\n");
  }
}

/**********************************************************************/
/* Here are some routines related to the calculation of the jacobian: */
/* "numjac", "initialize_jacobian", "uninitialize_jacobian",					*/
/* "initialize_numjac_workspace", "uninitialize_numjac_workspace".		*/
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
  /*	Routine that computes the jacobian numerically. It is based on the numjac
	implementation in MATLAB, but a feature for recognising sparsity in the
	jacobian and taking advantage of that has been added.
  */
  double eps    = 1e-16;
  double br     = pow(eps, 0.875);
  double bl     = pow(eps, 0.75);
  double bu     = pow(eps, 0.25);
  double facmin = pow(eps, 0.78);
  double facmax = 0.1;
  int logjpos;
  bool pattern_broken;
  double tmpfac;
  double difmax2 = 0.;
  double del2;
  double ffscale;
  int i;
  int j;
  double maxval1;
  double maxval2;
  int colmax;
  int group;
  int row;
  int nz;
  int nz2;
  double Fdiff_absrm;
  double Fdiff_new;
  double** dFdy;
  double* fac;
  int* Ap = nullptr;
  int* Ai = nullptr;

  dFdy = jac->dfdy.data(); /* Assign pointer to dfdy directly for easier notation. */
  fac  = jac->jacvec.data();
  if (jac->use_sparse) {
    Ap = jac->spJ->Ap.data();
    Ai = jac->spJ->Ai.data();
  }

  /* Set new_jacobian flag: */
  jac->new_jacobian = true;

  NumjacStopIfNonFinite(y, neq, t, "y", -1, 0.);
  NumjacStopIfNonFinite(fval, neq, t, "dy", -1, 0.);

  for (j = 1; j <= neq; j++) {
    nj_ws->yscale[j] = std::max(fabs(y[j]), thresh);
    nj_ws->del[j]    = (y[j] + fac[j] * nj_ws->yscale[j]) - y[j];
  }

  /*Select an increment del for a difference approximation to
    column j of dFdy.  The vector fac accounts for experience
    gained in previous calls to numjac.
  */
  for (j = 1; j <= neq; j++) {
    if (nj_ws->del[j] == 0.0) {
      for (;;) {
        if (fac[j] < facmax) {
          fac[j]        = std::min(100 * fac[j], facmax);
          nj_ws->del[j] = (y[j] + fac[j] * nj_ws->yscale[j]) - y[j];
          if (nj_ws->del[j] == 0.0) {
            break;
          }
        }
        else {
          nj_ws->del[j] = thresh;
          break;
        }
      }
    }
  }

  /* keep del pointing into region: */
  for (j = 1; j <= neq; j++) {
    if (fval[j] >= 0.0) {
      nj_ws->del[j] = fabs(nj_ws->del[j]);
    }
    else {
      nj_ws->del[j] = -fabs(nj_ws->del[j]);
    }
  }

  /* Sparse calculation?*/
  if ((jac->use_sparse) && (jac->repeated_pattern >= jac->trust_sparse)) {
    /* printf("\n Sparse calculation..neq=%d, has grouping=%d",neq,jac->has_grouping);*/
    /* Everything done sparse'ly. Do we have a grouping? */
    if (jac->has_grouping == 0) {
      jac->max_group = column_grouping(jac->spJ.get(), jac->col_group.data(), jac->col_wi.data());
      jac->has_grouping = 1;
    }
    colmax = jac->max_group + 1;
    /*	printf("\n				->groups=%d/%d.",colmax,neq);  */
    for (j = 1; j <= colmax; j++) {
      /*loop over groups */
      group = j - 1;
      for (i = 1; i <= neq; i++) {
        /*Add y-vector.. */
        nj_ws->ydel_Fdel[i][j] = y[i];
        /*Add del of all groupmembers:*/
        if (jac->col_group[i - 1] == group) {
          nj_ws->ydel_Fdel[i][j] += nj_ws->del[i];
        }
      }
    }
  }
  else {
    /*printf("\n Normal calculation..."); */
    /*Normal calculation: */
    colmax = neq;
    for (j = 1; j <= neq; j++) {
      for (i = 1; i <= neq; i++) {
        nj_ws->ydel_Fdel[i][j] = y[i];
      }
      nj_ws->ydel_Fdel[j][j] += nj_ws->del[j];
    }
  }

  /* The next section should work regardless of sparse...*/
  /* Evaluate the function at y+delta vectors:*/
  for (j = 1; j <= colmax; j++) {
    for (i = 1; i <= neq; i++) {
      nj_ws->yydel[i] = nj_ws->ydel_Fdel[i][j];
    }
    derivs(t, nj_ws->yydel.data() + 1, nj_ws->ffdel.data() + 1);

    *nfe += 1;
    if (FirstNonFinite(nj_ws->ffdel.data() + 1, neq) >= 0) {
      /* Name the first state entry this probe perturbed: column j when dense, the
         first member of column group j-1 when grouped. */
      int probed = j;
      if ((jac->use_sparse) && (jac->repeated_pattern >= jac->trust_sparse)) {
        for (i = 1; i <= neq; i++) {
          if (jac->col_group[i - 1] == j - 1) {
            probed = i;
            break;
          }
        }
      }
      NumjacStopIfNonFinite(nj_ws->ffdel.data(), neq, t, "dy", probed - 1, nj_ws->del[probed]);
    }
    for (i = 1; i <= neq; i++) {
      nj_ws->ydel_Fdel[i][j] = nj_ws->ffdel[i];
    }
  }

  /*Using the Fdel array, form the jacobian and construct max-value arrays.
    First we do it for the sparse case, then for the normal case:*/
  if ((jac->use_sparse) && (jac->repeated_pattern >= jac->trust_sparse)) {
    /* Sparse case:*/
    for (j = 0; j < neq; j++) {
      /*Loop over columns, and assign corresponding group:*/
      group       = jac->col_group[j];
      Fdiff_new   = 0.0;
      Fdiff_absrm = 0.0;
      for (i = Ap[j]; i < Ap[j + 1]; i++) {
        /* Loop over rows in the sparse matrix */
        row = Ai[i] + 1;
        /* Do I want to construct the full jacobian? No, that is ugly..*/
        Fdiff_absrm = std::max(Fdiff_absrm, fabs(Fdiff_new));
        Fdiff_new   = nj_ws->ydel_Fdel[row][group + 1] -
                      fval[row]; /*Remember to access the column of the corresponding group */
        if (fabs(Fdiff_new) >= Fdiff_absrm) {
          nj_ws->Rowmax[j + 1] = row;
          nj_ws->Difmax[j + 1] = Fdiff_new;
        }
        /* Assign value to sparse rep of jacobian: */
        jac->xjac[i] = Fdiff_new / nj_ws->del[j + 1];
      }
      /* The maximum numerical value of Fdel in true column j+1*/
      nj_ws->absFdelRm[j + 1] = fabs(nj_ws->ydel_Fdel[nj_ws->Rowmax[j + 1]][group + 1]);
    }
  }
  else {
    /*Normal case:*/
    for (j = 1; j <= neq; j++) {
      Fdiff_new   = 0.0;
      Fdiff_absrm = 0.0;
      for (i = 1; i <= neq; i++) {
        Fdiff_absrm = std::max(fabs(Fdiff_new), Fdiff_absrm);
        Fdiff_new   = nj_ws->ydel_Fdel[i][j] - fval[i];
        dFdy[i][j]  = Fdiff_new / nj_ws->del[j];
        /*Find row maximums:*/
        if (fabs(Fdiff_new) >= Fdiff_absrm) {
          /* Found new max location in column */
          nj_ws->Rowmax[j] = i;
          nj_ws->Difmax[j] = fabs(Fdiff_new);
        }
      }
      nj_ws->absFdelRm[j] = fabs(nj_ws->ydel_Fdel[nj_ws->Rowmax[j]][j]);
    }
  }

  /* Adjust fac for next call to numjac. */
  for (i = 1; i <= neq; i++) {
    nj_ws->absFvalue[i] = fabs(fval[i]);
  }
  for (j = 1; j <= neq; j++) {
    nj_ws->absFvalueRm[j] = nj_ws->absFvalue[nj_ws->Rowmax[j]];
  }

  logjpos = 0;
  for (j = 1; j <= neq; j++) {
    if (((nj_ws->absFdelRm[j] < TINY) && (nj_ws->absFvalueRm[j] < TINY)) ||
        (fabs(nj_ws->Difmax[j]) < TINY)) {
      nj_ws->logj[j] = 1; /*.true.*/
      logjpos        = 1;
    }
    else {
      nj_ws->logj[j] = 0;
    }
  }

  if (logjpos == 1) {
    for (i = 1; i <= neq; i++) {
      nj_ws->yydel[i]  = y[i];
      nj_ws->Fscale[i] = std::max(nj_ws->absFdelRm[i], nj_ws->absFvalueRm[i]);
    }
    /* If the difference in f values is so small that the column might be just
       ! roundoff error, try a bigger increment. */
    for (j = 1; j <= neq; j++) {
      if ((nj_ws->logj[j] == 1) && (nj_ws->Difmax[j] <= (br * nj_ws->Fscale[j]))) {
        tmpfac = std::min(sqrt(fac[j]), facmax);
        del2   = (y[j] + tmpfac * nj_ws->yscale[j]) - y[j];
        if ((tmpfac != fac[j]) && (del2 != 0.0)) {
          if (fval[j] >= 0.0) {
            /*! keep del pointing into region */
            del2 = fabs(del2);
          }
          else {
            del2 = -fabs(del2);
          }
          nj_ws->yydel[j] = y[j] + del2;
          derivs(t, nj_ws->yydel.data() + 1, nj_ws->ffdel.data() + 1);
          *nfe            += 1;
          nj_ws->yydel[j]  = y[j];
          NumjacStopIfNonFinite(nj_ws->ffdel.data(), neq, t, "dy", j - 1, del2);
          int rowmax2 = 1;
          Fdiff_new   = 0.0;
          Fdiff_absrm = 0.0;
          for (i = 1; i <= neq; i++) {
            Fdiff_absrm   = std::max(Fdiff_absrm, fabs(Fdiff_new));
            Fdiff_new     = nj_ws->ffdel[i] - fval[i];
            nj_ws->tmp[i] = Fdiff_new / del2;
            if (fabs(Fdiff_new) >= Fdiff_absrm) {
              rowmax2 = i;
              difmax2 = fabs(Fdiff_new);
            }
          }
          maxval1 = difmax2 * fabs(del2) * tmpfac;
          maxval2 = nj_ws->Difmax[j] * fabs(nj_ws->del[j]);
          if (maxval1 >= maxval2) {
            /* The new difference is more significant, so
	       use the column computed with this increment.
	       This depends on wether we are in sparse mode or not: */
            if ((jac->use_sparse) && (jac->repeated_pattern >= jac->trust_sparse)) {
              for (i = Ap[j - 1]; i < Ap[j]; i++) {
                jac->xjac[i] = nj_ws->tmp[Ai[i] + 1];
              }
            }
            else {
              for (i = 1; i <= neq; i++) {
                dFdy[i][j] = nj_ws->tmp[i];
              }
            }
            /* Adjust fac for the next call to numjac. */
            ffscale = std::max(fabs(nj_ws->ffdel[rowmax2]), nj_ws->absFvalue[rowmax2]);
            if (difmax2 <= bl * ffscale) {
              /* The difference is small, so increase the increment. */
              fac[j] = std::min(10 * tmpfac, facmax);
            }
            else if (difmax2 > bu * ffscale) {
              /* The difference is large, so reduce the increment. */
              fac[j] = std::max(0.1 * tmpfac, facmin);
            }
            else {
              fac[j] = tmpfac;
            }
          }
        }
      }
    }
  }
  /* If use_sparse is true but I still don't trust the sparsity pattern, go through the full calculated jacobi-
     matrix, deduce the sparsity pattern, compare with the old pattern, and write the new sparse Jacobi matrix.
     If I do this cleverly, I only have to walk through the jacobian once, and I don't need any local storage.*/

  if ((jac->use_sparse) && (jac->repeated_pattern < jac->trust_sparse)) {
    nz             = 0; /*Number of non-zeros */
    Ap[0]          = 0;
    pattern_broken = false;
    for (j = 1; j <= neq; j++) {
      for (i = 1; i <= neq; i++) {
        if ((i == j) || (fabs(dFdy[i][j]) != 0.0)) {
          /* Diagonal or non-zero index found. */
          if (nz >= jac->max_nonzero) {
            /* Too many non-zero points to take advantage of sparsity.*/
            jac->use_sparse = 0;
            break;
          }
          /* Test pattern if it is still unbroken: */
          /* Two conditions must be met if the pattern is intact: Ap[j-1]<=nz<Ap[j],
	     so that we are in the right column, and (i-1) must exist in column. Ai[nz]*/
          /* We should first test if nz is in the column, otherwise pattern is dead:*/
          if ((!pattern_broken) && (jac->has_pattern)) {
            if ((nz < Ap[j - 1]) || (nz >= Ap[j])) {
              /* If we are no longer in the right column, pattern is broken for sure. */
              pattern_broken = true;
            }
          }
          if ((!pattern_broken) && (jac->has_pattern)) {
            /* Up to this point, the new jacobian has managed to fit in the old
	       sparsity pattern..*/
            if (Ai[nz] != (i - 1)) {
              /* The current non-zero rownumber does not fit the current entry in the
		 sparse matrix. Pattern MIGHT be broken. Scan ahead in the sparse matrix
		 to search for the row entry: (Remember: the indices are sorted..)*/
              pattern_broken = true;
              for (nz2 = nz; (nz2 < Ap[j]) && (Ai[nz2] <= (i - 1)); nz2++) {
                /* Go through the rest of the column with the added constraint that
		   the row index in the sparse matrix should be smaller than the current
		   row index i-1:*/
                if (Ai[nz2] == (i - 1)) {
                  /* sparsity pattern recovered.. */
                  pattern_broken = false;
                  nz             = nz2;
                  break;
                }
                /* Write a zero entry in the sparse matrix, in case we recover pattern. */
                jac->xjac[nz2] = 0.0;
              }
            }
          }
          /* The following works no matter the status of the pattern: */
          /* Write row_number: */
          Ai[nz] = i - 1;
          /* Write value: */
          jac->xjac[nz] = dFdy[i][j];
          nz++;
        }
      }
      /* Break this loop too if I have hit max non-zero points: */
      if (!jac->use_sparse) {
        break;
      }
      Ap[j] = nz;
    }
    if (jac->use_sparse) {
      if ((jac->has_pattern) && (!pattern_broken)) {
        /*New jacobian fitted into the current sparsity pattern:*/
        jac->repeated_pattern++;
        /* printf("\n Found repeated pattern. nz=%d/%d and
	   rep.pat=%d.",nz,neq*neq,jac->repeated_pattern); */
      }
      else {
        /*Something has changed (or first run), better still do the full calculation..*/
        jac->repeated_pattern = 0;
      }
      jac->has_pattern = 1;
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
  jac->repeated_pattern = 0;
  jac->trust_sparse     = 4;
  /* Number of times a pattern is repeated before we trust it. */
  jac->has_grouping             = 0;
  jac->has_pattern              = 0;
  jac->sparse_stuff_initialized = 0;

  /*Setup memory for the pointers of the dense method:*/

  jac->dfdy_data_vec.assign(neq * neq + 1, 0.0);
  jac->dfdy.resize(neq + 1);
  jac->dfdy[0] = nullptr;
  jac->dfdy[1] = jac->dfdy_data_vec.data();
  for (i = 2; i <= neq; i++) {
    jac->dfdy[i] = jac->dfdy[i - 1] + neq; /* Set row pointers... */
  }

  jac->LU_data_vec.assign(neq * neq + 1, 0.0);
  jac->LU.resize(neq + 1);
  jac->LU[0] = nullptr;
  jac->LU[1] = jac->LU_data_vec.data();
  for (i = 2; i <= neq; i++) {
    jac->LU[i] = jac->LU[i - 1] + neq; /* Set row pointers... */
  }

  jac->LUw.resize(neq + 1);
  jac->jacvec.resize(neq + 1);
  jac->luidx.resize(neq + 1);

  /*Setup memory for the sparse method, if used: */
  if (jac->use_sparse) {
    jac->sparse_stuff_initialized = 1;

    jac->xjac.resize(jac->max_nonzero);
    jac->col_group.resize(neq);
    jac->col_wi.resize(neq);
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

void uninitialize_jacobian(struct jacobian* jac) {
  /* Dense method memory freed by RAII (backing vectors) */

  if (jac->sparse_stuff_initialized) {
    /* Sparse backing vectors freed by RAII */
    jac->spJ.reset();
    jac->Numerical.reset();
  }
}

void initialize_numjac_workspace(struct numjac_workspace* nj_ws, int neq) {
  int neqp = neq + 1;
  /* Allocate vectors and matrices using RAII backing storage: */

  nj_ws->yscale.resize(neqp);
  nj_ws->del.resize(neqp);
  nj_ws->Difmax.resize(neqp);
  nj_ws->absFdelRm.resize(neqp);
  nj_ws->absFvalue.resize(neqp);
  nj_ws->absFvalueRm.resize(neqp);
  nj_ws->Fscale.resize(neqp);
  nj_ws->ffdel.resize(neqp);
  nj_ws->yydel.resize(neqp);
  nj_ws->tmp.resize(neqp);

  nj_ws->ydel_Fdel_data_vec.assign(neq * neq + 1, 0.0);
  nj_ws->ydel_Fdel.resize(neq + 1);
  nj_ws->ydel_Fdel[0] = nullptr;
  nj_ws->ydel_Fdel[1] = nj_ws->ydel_Fdel_data_vec.data();
  for (int i = 2; i <= neq; i++) {
    nj_ws->ydel_Fdel[i] = nj_ws->ydel_Fdel[i - 1] + neq; /* Set row pointers... */
  }

  nj_ws->logj.resize(neqp);
  nj_ws->Rowmax.resize(neqp);

  /* Done allocating stuff */
}

void uninitialize_numjac_workspace(struct numjac_workspace* nj_ws) {
  /* All memory freed by RAII (backing vectors destroyed with struct) */
}
