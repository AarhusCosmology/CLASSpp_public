#ifndef __EVO__
#define __EVO__
#include <vector>

#include "common.h"
#include "evolver_options.h"
void interp_from_dif(double tinterp,
                     double tnew,
                     const double* ynew,
                     double h,
                     double** dif,
                     int k,
                     double* yinterp,
                     double* ypinterp,
                     const int* mask,
                     int neq);
void adjust_stepsize(double** dif, double abshdivabshlast, int neq, int k);
void fzero_Newton(FunctionRef<void(double* x, int x_size, double* F)> func,
                  double* x_inout,
                  const double* dxdF,
                  int x_size,
                  double tolx,
                  double tolF,
                  int* fevals);

/** Variable-order (1-5) BDF evolver with an adaptive step, for stiff systems.
 *
 *  Honours EvolverOptions::max_order, ::stats, ::abstol, ::jacobian and ::error_norm in
 *  addition to the fields every evolver honours. Setting anything else is an error rather than an ignore --
 *  see evolver_options.h. */
void evolver_ndf15(EvolverDerivs derivs,
                   double x_ini,
                   double x_final,
                   double* y_inout,
                   int neq,
                   const EvolverOptions& options);

/**************************************************************/

#endif
