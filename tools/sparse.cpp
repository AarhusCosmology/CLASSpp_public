/****************************************/
/* Sparse Matrix algorithms for CLASS   */
/* 15/11 2010                           */
/* Thomas Tram                          */
/****************************************/
/*	This module is used for solving sparse linear systems, arising
	when doing Newton iterations in evolver_ndf15 with a sparse Jacobian.
	The LU factorization is a left-looking algorithm based on the algorithms
	presented in "Direct Methods for Sparse Linear Systems", ISBN 978-0-898716-13-9.
	The primary modification is the ability to refactor a matrix, based on an
	earlier factorization.*/

#include "sparse.h"

#include <algorithm>

#include "common.h"

sparse_matrix::sparse_matrix(int ncols, int nrows, int maxnz)
    : ncols(ncols), nrows(nrows), maxnz(maxnz) {
  Ap.resize(ncols + 1);
  Ai.resize(maxnz);
  Ax.resize(maxnz);
}

sparse_numerical::sparse_numerical(int n) : n(n) {
  const int maxnz = n * (n + 1) / 2;
  L               = std::make_unique<sp_mat>(n, n, maxnz);
  U               = std::make_unique<sp_mat>(n, n, maxnz);
  xi.resize(n);
  xi_data.resize(n * n);
  for (int k = 0; k < n; k++) {
    xi[k] = xi_data.data() + k * n;
  }
  topvec.resize(n);
  pinv.resize(n);
  p.resize(n);
  q.resize(n + 1);
  w.resize(n);
  wamd.resize(8 * (n + 1));
}

int reachr(sp_mat* G, sp_mat* B, int k, int* xik, int* pinv) {
  const int n   = G->ncols;
  const int* Bp = B->Ap.data();
  const int* Bi = B->Ai.data();
  int* Gp       = G->Ap.data();
  int top       = n;
  for (int p = Bp[k]; p < Bp[k + 1]; p++) { /* For each entry in the k'th column of B */
    if (!SPMARKED(Gp, Bi[p])) {             /* If node is not marked... */
      dfsr(Bi[p], G, &top, xik, pinv);      /* ...start a depth first search at this entry.*/
    }
  }
  for (int p = top; p < n; p++) {
    SPMARK(Gp, xik[p]);
  }
  return top;
}

void dfsr(int j, sp_mat* G, int* top, int* xik, int* pinv) {
  int* Gp        = G->Ap.data();
  const int* Gi  = G->Ai.data();
  const int jnew = pinv[j];
  SPMARK(Gp, j);
  if (jnew >= 0) { /*We should consider the jnew column.*/
    /*Get true column pointers of neighbours:*/
    const int p1 = SPUNFLIP(Gp[jnew]);
    const int p2 = SPUNFLIP(Gp[jnew + 1]);
    for (int p = p1; p < p2; p++) {     /* Iterate over neighboors */
      if (!SPMARKED(Gp, Gi[p])) {       /* If any unmarked neighboors are found... */
        dfsr(Gi[p], G, top, xik, pinv); /*... do depth first search from that node. */
      }
    }
  }
  xik[--(*top)] = j; /*Put column value on stack. */
}

void sp_splsolve(sp_mat* G, sp_mat* B, int k, const int* xik, int top, double* x, const int* pinv) {
  const int* Gp    = G->Ap.data();
  const int* Gi    = G->Ai.data();
  const double* Gx = G->Ax.data();
  const int* Bp    = B->Ap.data();
  const int* Bi    = B->Ai.data();
  const double* Bx = B->Ax.data();
  const int n      = G->ncols;

  for (int p = top; p < n; p++) {
    x[xik[p]] = 0;
  }
  for (int p = Bp[k]; p < Bp[k + 1]; p++) {
    x[Bi[p]] = Bx[p];
  }
  for (int px = top; px < n; px++) {
    const int j = xik[px];
    const int J = pinv[j];
    if (J < 0) {
      continue;
    }
    x[j] /= Gx[Gp[J]];
    for (int p = Gp[J] + 1; p < Gp[J + 1]; p++) {
      x[Gi[p]] -= Gx[p] * x[j];
    }
  }
}

bool sp_ludcmp(sp_num* N, sp_mat* A, double pivtol) {
  const int n  = A->ncols;
  const int* q = N->q.data();
  int* Li      = N->L->Ai.data();
  int* Lp      = N->L->Ap.data();
  double* Lx   = N->L->Ax.data();
  int* Ui      = N->U->Ai.data();
  int* Up      = N->U->Ap.data();
  double* Ux   = N->U->Ax.data();
  double* x    = N->w.data();
  int* pinv    = N->pinv.data();
  int lnz      = 0;
  int unz      = 0;
  std::ranges::fill_n(x, n, 0.);
  std::ranges::fill_n(pinv, n, -1);
  std::ranges::fill_n(Lp, n + 1, 0);

  for (int k = 0; k < n; k++) {
    /* Triangular solve: */
    Lp[k]         = lnz;
    Up[k]         = unz;
    const int col = q[k];

    const int top = reachr(N->L.get(), A, col, N->xi[k], pinv);
    N->topvec[k]  = top;
    sp_splsolve(N->L.get(), A, col, N->xi[k], top, x, pinv);
    /* Find pivot: */
    int ipiv = -1;
    double a = -1;
    for (int p = top; p < n; p++) {
      const int i = N->xi[k][p];
      if (pinv[i] < 0) {
        const double t = fabs(x[i]);
        if (t > a) {
          a    = t;
          ipiv = i;
        }
      }
      else {
        Ui[unz] = pinv[i];
        Ux[unz] = x[i];
        unz++;
      }
    }
    if ((ipiv == -1) || (a <= 0)) {
      return false;
    }
    if ((pinv[col] < 0) && (fabs(x[col]) >= a * pivtol)) {
      ipiv = col;
    }
    /* Divide by pivot: */
    const double pivot = x[ipiv];
    Ui[unz]            = k;
    Ux[unz]            = pivot;
    unz++;
    pinv[ipiv] = k;
    N->p[k]    = ipiv;
    Li[lnz]    = ipiv;
    Lx[lnz]    = 1.0;
    lnz++;
    for (int p = top; p < n; p++) {
      const int i = N->xi[k][p];
      if (pinv[i] < 0) {
        Li[lnz] = i;
        Lx[lnz] = x[i] / pivot;
        lnz++;
      }
      x[i] = 0;
    }
  }
  /* Finalize: */
  Lp[n] = lnz;
  Up[n] = unz;
  for (int p = 0; p < lnz; p++) {
    Li[p] = pinv[Li[p]];
  }
  return true;
}

void sp_lusolve(sp_num* N, const double* b, double* x) {
  const int n = N->n;
  /* permute b and initialize x:*/
  for (int j = 0; j < n; j++) {
    x[N->pinv[j]] = b[j];
  }
  /* lower solve: */
  const int* Ap    = N->L->Ap.data();
  const int* Ai    = N->L->Ai.data();
  const double* Ax = N->L->Ax.data();
  for (int j = 0; j < n; j++) {
    x[j] /= Ax[Ap[j]];
    for (int p = Ap[j] + 1; p < Ap[j + 1]; p++) {
      x[Ai[p]] -= Ax[p] * x[j];
    }
  }
  /* upper solve: */
  Ap = N->U->Ap.data();
  Ai = N->U->Ai.data();
  Ax = N->U->Ax.data();
  for (int j = n - 1; j >= 0; j--) {
    x[j] /= Ax[Ap[j + 1] - 1];
    for (int p = Ap[j]; p < Ap[j + 1] - 1; p++) {
      x[Ai[p]] -= Ax[p] * x[j];
    }
  }
  /* We must permute once more..*/
  double* w = N->w.data();
  std::ranges::copy_n(x, n, w);
  for (int j = 0; j < n; j++) {
    x[N->q[j]] = w[j];
  }
}

bool sp_refactor(sp_num* N, sp_mat* A, double pivtol) {
  const int n     = A->ncols;
  int* Li         = N->L->Ai.data();
  int* Lp         = N->L->Ap.data();
  double* Lx      = N->L->Ax.data();
  int* Ui         = N->U->Ai.data();
  int* Up         = N->U->Ap.data();
  double* Ux      = N->U->Ax.data();
  double* x       = N->w.data();
  const int* pinv = N->pinv.data();
  int lnz         = 0;
  int unz         = 0;
  std::ranges::fill_n(x, n, 0.);
  std::ranges::fill_n(Lp, n + 1, 0);
  for (int k = 0; k < n; k++) {
    /* Triangular solve: */
    Lp[k] = lnz;
    Up[k] = unz;

    const int top = N->topvec[k];
    sp_splsolve(N->L.get(), A, N->q[k], N->xi[k], top, x, pinv);
    /* Assign values to U and L: */
    const int ipiv     = N->p[k];
    const double pivot = x[ipiv];
    Li[lnz]            = ipiv;
    Lx[lnz]            = 1;
    double largest     = 0; /* below the pivot, in its column */
    lnz++;
    for (int p = top; p < n; p++) {
      const int i = N->xi[k][p];
      if (pinv[i] < k) {
        Ui[unz] = pinv[i];
        Ux[unz] = x[i];
        unz++;
      }
      if (pinv[i] > k) {
        Li[lnz] = i;
        Lx[lnz] = x[i] / pivot;
        largest = std::max(largest, fabs(x[i]));
        lnz++;
      }
      x[i] = 0;
    }
    Ui[unz] = k;
    Ux[unz] = pivot;
    unz++;
    if (pivot == 0 || fabs(pivot) < pivtol * largest) {
      return false;
    }
  }
  Lp[n] = lnz;
  Up[n] = unz;
  for (int p = 0; p < lnz; p++) {
    Li[p] = pinv[Li[p]];
  }
  return true;
}

void sp_amd(int* Cp, int* Ci, int n, int nzmax, int* P, int* W) {
  int* last;
  int* len;
  int* nv;
  int* next;
  int* head;
  int* elen;
  int* degree;
  int* w;
  int* hhead;
  int d;
  int dk;
  int dext;
  int lemax = 0;
  int e;
  int elenk;
  int eln;
  int i;
  int j;
  int k;
  int k1;
  int k2;
  int k3;
  int jlast;
  int ln;
  int dense;
  int mindeg = 0;
  int nvi;
  int nvj;
  int nvk;
  int mark;
  int wnvi;
  bool ok;
  int nel = 0;
  int p;
  int p1;
  int p2;
  int p3;
  int p4;
  int pj;
  int pk;
  int pk1;
  int pk2;
  int pn;
  int q;
  int cnz;
  unsigned int h;
  /*	I assume that the sparse matrix C is symmetrix (C = A + A' in our case)
		and that the diagonal elements has been removed. C must be large enough,
		C->max_nonzero >= (6/5)*(C->Ap[n]) + 2n. Work array W must be 8*(n+1).
	*/
  dense = static_cast<int>(std::max(16.0, 10 * sqrt(static_cast<double>(n))));
  dense = std::min(n - 2, dense);
  cnz   = Cp[n];
  /*	Assign pointers to positions in work array:*/
  len    = W;
  nv     = W + (n + 1);
  next   = W + 2 * (n + 1);
  head   = W + 3 * (n + 1);
  elen   = W + 4 * (n + 1);
  degree = W + 5 * (n + 1);
  w      = W + 6 * (n + 1);
  hhead  = W + 7 * (n + 1);
  last   = P;
  /* Initialise quotient graph: */
  for (k = 0; k < n; k++) {
    len[k] = Cp[k + 1] - Cp[k];
  }
  len[n] = 0;
  for (i = 0; i <= n; i++) {
    head[i]   = -1;
    last[i]   = -1;
    next[i]   = -1;
    hhead[i]  = -1;
    nv[i]     = 1;
    w[i]      = 1;
    elen[i]   = 0;
    degree[i] = len[i];
  }
  mark    = sp_wclear(0, 0, w, n);
  elen[n] = -2;
  Cp[n]   = -1;
  w[n]    = 0;
  /* Initialize degree lists */
  for (i = 0; i < n; i++) {
    d = degree[i];
    if (d == 0) {
      elen[i] = -2;
      nel++;
      Cp[i] = -1;
      w[i]  = 0;
    }
    else if (d > dense) {
      nv[i]   = 0;
      elen[i] = -1;
      nel++;
      Cp[i] = SPFLIP(n);
      nv[n]++;
    }
    else {
      if (head[d] != -1) {
        last[head[d]] = i;
      }
      next[i] = head[d];
      head[d] = i;
    }
  }
  while (nel < n) {
    /* Select node ofminimum degree: */
    for (k = -1; (mindeg < n) && ((k = head[mindeg]) == -1); mindeg++) {
      ;
    }
    if (next[k] != -1) {
      last[next[k]] = -1;
    }
    head[mindeg]  = next[k];
    elenk         = elen[k];
    nvk           = nv[k];
    nel          += nvk;
    /* Garbage collection */
    if ((elenk > 0) && (cnz + mindeg >= nzmax)) {
      for (j = 0; j < n; j++) {
        if ((p = Cp[j]) >= 0) {
          Cp[j] = Ci[p];
          Ci[p] = SPFLIP(j);
        }
      }
      for (q = 0, p = 0; p < cnz;) {
        if ((j = SPFLIP(Ci[p++])) >= 0) {
          Ci[q] = Cp[j];
          Cp[j] = q++;
          for (k3 = 0; k3 < len[j] - 1; k3++) {
            Ci[q++] = Ci[p++];
          }
        }
      }
      cnz = q;
    }
    /* Construct new element: */
    dk    = 0;
    nv[k] = -nvk;
    p     = Cp[k];
    pk1   = (elenk == 0) ? p : cnz;
    pk2   = pk1;
    for (k1 = 1; k1 <= elenk + 1; k1++) {
      if (k1 > elenk) {
        e  = k;
        pj = p;
        ln = len[k] - elenk;
      }
      else {
        e  = Ci[p++];
        pj = Cp[e];
        ln = len[e];
      }
      for (k2 = 1; k2 <= ln; k2++) {
        i = Ci[pj++];
        if ((nvi = nv[i]) <= 0) {
          continue;
        }
        dk        += nvi;
        nv[i]      = -nvi;
        Ci[pk2++]  = i;
        if (next[i] != -1) {
          last[next[i]] = last[i];
        }
        if (last[i] != -1) {
          next[last[i]] = next[i];
        }
        else {
          head[degree[i]] = next[i];
        }
      }
      if (e != k) {
        Cp[e] = SPFLIP(k);
        w[e]  = 0;
      }
    }
    if (elenk != 0) {
      cnz = pk2;
    }
    degree[k] = dk;
    Cp[k]     = pk1;
    len[k]    = pk2 - pk1;
    elen[k]   = -2;
    /* Find set differences: */
    mark = sp_wclear(mark, lemax, w, n);
    for (pk = pk1; pk < pk2; pk++) {
      i = Ci[pk];
      if ((eln = elen[i]) <= 0) {
        continue;
      }
      nvi  = -nv[i];
      wnvi = mark - nvi;
      for (p = Cp[i]; p <= Cp[i] + eln - 1; p++) {
        e = Ci[p];
        if (w[e] >= mark) {
          w[e] -= nvi;
        }
        else if (w[e] != 0) {
          w[e] = degree[e] + wnvi;
        }
      }
    }
    /* Degree update:*/
    for (pk = pk1; pk < pk2; pk++) {
      i  = Ci[pk];
      p1 = Cp[i];
      p2 = p1 + elen[i] - 1;
      pn = p1;
      for (h = 0, d = 0, p = p1; p <= p2; p++) {
        e = Ci[p];
        if (w[e] != 0) {
          dext = w[e] - mark;
          if (dext > 0) {
            d        += dext;
            Ci[pn++]  = e;
            h        += e;
          }
          else {
            Cp[e] = SPFLIP(k);
            w[e]  = 0;
          }
        }
      }
      elen[i] = pn - p1 + 1;
      p3      = pn;
      p4      = p1 + len[i];
      for (p = p2 + 1; p < p4; p++) {
        j = Ci[p];
        if ((nvj = nv[j]) <= 0) {
          continue;
        }
        d        += nvj;
        Ci[pn++]  = j;
        h        += j;
      }
      if (d == 0) {
        Cp[i]    = SPFLIP(k);
        nvi      = -nv[i];
        dk      -= nvi;
        nvk     += nvi;
        nel     += nvi;
        nv[i]    = 0;
        elen[i]  = -1;
      }
      else {
        degree[i]  = std::min(degree[i], d);
        Ci[pn]     = Ci[p3];
        Ci[p3]     = Ci[p1];
        Ci[p1]     = k;
        len[i]     = pn - p1 + 1;
        h         %= n;
        next[i]    = hhead[h];
        hhead[h]   = i;
        last[i]    = h;
      }
    }
    degree[k] = dk;
    lemax     = std::max(lemax, dk);
    mark      = sp_wclear(mark + lemax, lemax, w, n);
    /* Supernode detection: */
    for (pk = pk1; pk < pk2; pk++) {
      i = Ci[pk];
      if (nv[i] >= 0) {
        continue;
      }
      h        = last[i];
      i        = hhead[h];
      hhead[h] = -1;
      for (; (i != -1) && (next[i] != -1); i = next[i], mark++) {
        ln  = len[i];
        eln = elen[i];
        for (p = Cp[i] + 1; p <= Cp[i] + ln - 1; p++) {
          w[Ci[p]] = mark;
        }
        jlast = i;
        for (j = next[i]; j != -1;) {
          ok = (len[j] == ln) && (elen[j] == eln);
          for (p = Cp[j] + 1; ok && p <= Cp[j] + ln - 1; p++) {
            if (w[Ci[p]] != mark) {
              ok = false;
            }
          }
          if (ok) {
            Cp[j]        = SPFLIP(i);
            nv[i]       += nv[j];
            nv[j]        = 0;
            elen[j]      = -1;
            j            = next[j];
            next[jlast]  = j;
          }
          else {
            jlast = j;
            j     = next[j];
          }
        }
      }
    }
    /* Finalize new element: */
    for (p = pk1, pk = pk1; pk < pk2; pk++) {
      i = Ci[pk];
      if ((nvi = -nv[i]) <= 0) {
        continue;
      }
      nv[i] = nvi;
      d     = degree[i] + dk - nvi;
      d     = std::min(d, (n - nel - nvi));
      if (head[d] != -1) {
        last[head[d]] = i;
      }
      next[i]   = head[d];
      last[i]   = -1;
      head[d]   = i;
      mindeg    = std::min(mindeg, d);
      degree[i] = d;
      Ci[p++]   = i;
    }
    nv[k] = nvk;
    if ((len[k] = p - pk1) == 0) {
      Cp[k] = -1;
      w[k]  = 0;
    }
    if (elenk != 0) {
      cnz = p;
    }
  }
  /* Postordering */
  for (i = 0; i < n; i++) {
    Cp[i] = SPFLIP(Cp[i]);
  }
  std::ranges::fill_n(head, n + 1, -1);
  for (j = n; j >= 0; j--) {
    if (nv[j] > 0) {
      continue;
    }
    next[j]     = head[Cp[j]];
    head[Cp[j]] = j;
  }
  for (e = n; e >= 0; e--) {
    if (nv[e] <= 0) {
      continue;
    }
    if (Cp[e] != -1) {
      next[e]     = head[Cp[e]];
      head[Cp[e]] = e;
    }
  }
  for (k = 0, i = 0; i <= n; i++) {
    if (Cp[i] == -1) {
      k = sp_tdfs(i, k, head, next, P, w);
    }
  }
}

int sp_wclear(int mark, int lemax, int* w, int n) {
  if (mark < 2 || (mark + lemax < 0)) {
    for (int k = 0; k < n; k++) {
      if (w[k] != 0) {
        w[k] = 1;
      }
    }
    mark = 2;
  }
  return mark;
}

int sp_tdfs(int j, int k, int* head, const int* next, int* post, int* stack) {
  int top  = 0;
  stack[0] = j;
  while (top >= 0) {
    const int p = stack[top];
    const int i = head[p];
    if (i == -1) {
      top--;
      post[k++] = p;
    }
    else {
      head[p]      = next[i];
      stack[++top] = i;
    }
  }
  return k;
}
