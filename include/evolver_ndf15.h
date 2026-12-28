#ifndef __EVO__
#define __EVO__
#include <memory>
#include <vector>

#include "common.h"
#include "dense_lu.h"
#include "evolver_options.h"
#include "sparse.h"
#define TINY 1e-50
/**************************************************************/

struct jacobian {
  /*Stuff for normal method: */
  std::vector<double*> dfdy;  /* row pointers into dfdy_data_vec */
  std::vector<double> jacvec; /*Stores experience gained from subsequent calls */
  DenseLu<double> lu;         /* 1 - hinvGak J and its factors, dense method */
  /*Sparse stuff:*/
  int use_sparse    = 0;
  int max_nonzero   = 0;     /*Maximal number of non-zero entries to be considered sparse */
  bool new_jacobian = false; /* True if sp_ludcmp has not been run on the current jacobian. */
  int cnzmax        = 0;
  std::unique_ptr<sp_mat> spJ; /* Stores the matrix we want to decompose */
  std::vector<double> xjac;    /*Stores the values of the sparse jacobian. (Same pattern as spJ) */
  std::unique_ptr<sp_num> Numerical; /*Stores the LU decomposition.*/
  std::vector<int> Cp; /* Stores the column pointers of the spJ+spJ' sparsity pattern. */
  std::vector<int> Ci; /* Stores the row indices of the  spJ+spJ' sparsity pattern. */

  /* Contiguous flat backing for the row pointers of dfdy */
  std::vector<double> dfdy_data_vec;
};

struct numjac_workspace {
  std::vector<double> ffdel;  /* f at the perturbed state */
  std::vector<double> yydel;  /* the perturbed state */
  std::vector<double> column; /* the column of the jacobian */
};

void initialize_jacobian(struct jacobian* jac, int neq);
void initialize_numjac_workspace(struct numjac_workspace* nj_ws, int neq);
void calc_C(struct jacobian* jac);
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
void new_linearisation(struct jacobian* jac, double hinvGak, int neq);
void adjust_stepsize(double** dif, double abshdivabshlast, int neq, int k);
void fzero_Newton(FunctionRef<void(double* x, int x_size, double* F)> func,
                  double* x_inout,
                  const double* dxdF,
                  int x_size,
                  double tolx,
                  double tolF,
                  int* fevals);

void numjac(EvolverDerivs derivs,
            double t,
            double* y,
            double* fval,
            struct jacobian* jac,
            struct numjac_workspace* nj_ws,
            double thresh,
            int neq,
            int* nfe);

/** Variable-order (1-5) BDF evolver with an adaptive step, for stiff systems.
 *
 *  Honours EvolverOptions::max_order and ::stats in addition to the fields every
 *  evolver honours. Setting anything else is an error rather than an ignore --
 *  see evolver_options.h. */
void evolver_ndf15(EvolverDerivs derivs,
                   double x_ini,
                   double x_final,
                   double* y_inout,
                   int neq,
                   const EvolverOptions& options);

/**************************************************************/

#endif
