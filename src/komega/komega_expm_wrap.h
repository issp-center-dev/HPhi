/*
ISSP Math Library - A library for solving linear systems in materials science
Copyright (C) 2016 Mitsuaki Kawamura

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

For more details, See 'COPYING.LESSER' in the root directory of this library.
*/
/*
 * komega_expm_wrap.h - convenience layer for C / C++ callers of the
 * Krylov-subspace time evolution (komega_expm_*, in libkomega_expm).
 *
 * Everything here is "static inline" and only calls the functions declared in
 * komega.h. It provides
 *
 *   - names and messages for the termination codes (status[1]),
 *   - komega_expm_apply(): psi <- exp(coef H) psi with the product H v given
 *     as a callback; the work arrays are allocated and released here,
 *   - komega_expm_set_comm(): takes an MPI_Comm (only when <mpi.h> has been
 *     included before this header).
 *
 * The library keeps no global state for these routines: they can be used
 * while one of the solvers is active, and from several threads.
 */

#ifndef KOMEGA_EXPM_WRAP_H
#define KOMEGA_EXPM_WRAP_H

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include "komega.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Termination codes. 0-6 are status[1] of komega_expm_update; the negative
 * one is produced by this wrapper only. */
enum komega_expm_code {
  KOMEGA_EXPM_ERR_NOMEM = -2,     /* memory allocation failed */
  KOMEGA_EXPM_FINISHED = 0,       /* psi = exp(coef H) psi_0 */
  KOMEGA_EXPM_ITERMAX = 1,        /* itermax products used: only a part was done */
  KOMEGA_EXPM_ERR_ARG = 2,        /* invalid argument; nothing was done */
  KOMEGA_EXPM_NO_STEP = 3,        /* no step within the tolerance in mmax dimensions */
  KOMEGA_EXPM_NOT_HERMITIAN = 4,  /* H is not Hermitian */
  KOMEGA_EXPM_NONFINITE = 5,      /* NaN or Inf, or the result overflows */
  KOMEGA_EXPM_LAPACK = 6          /* LAPACK failed */
};

static inline const char *komega_expm_status_message(int code) {
  switch (code) {
    case KOMEGA_EXPM_ERR_NOMEM: return "memory allocation failed";
    case KOMEGA_EXPM_FINISHED: return "finished";
    case KOMEGA_EXPM_ITERMAX:
      return "the maximum number of matrix-vector products was used; a part of the interval was done";
    case KOMEGA_EXPM_ERR_ARG: return "invalid argument";
    case KOMEGA_EXPM_NO_STEP:
      return "no step within the tolerance in the largest Krylov dimension";
    case KOMEGA_EXPM_NOT_HERMITIAN: return "the matrix is not Hermitian";
    case KOMEGA_EXPM_NONFINITE: return "NaN or Inf appeared, or the result overflows";
    case KOMEGA_EXPM_LAPACK: return "LAPACK failed";
    default: return "unknown status code";
  }
}

/* out = H v. With MPI, v and out are the local parts of the vectors. */
typedef void (*komega_expm_matvec_fn)(const double _Complex *v, double _Complex *out,
                                      void *ctx);

/* Problem description. Initialize with "= {0}" and fill in the members. */
typedef struct {
  long ndim;       /* (local) dimension of the vectors; must fit in int */
  int mmax;        /* largest dimension of the Krylov subspace (>= 2) */
  int itermax;     /* largest number of products H v in one call (>= 1) */
  double tol;      /* tolerance for the estimated relative error (> 0) */
  komega_expm_matvec_fn matvec;  /* H v */
  void *ctx;       /* passed to the callback */
  int has_comm;    /* non-zero: pass comm to the library */
  int comm;        /* Fortran communicator handle, MPI_Comm_c2f(comm) */
} komega_expm_problem;

/* What was done. */
typedef struct {
  double done;     /* part of the interval covered (1 when finished) */
  double error;    /* sum of the error estimates of the sub-steps */
  int nprod;       /* number of products H v */
  int nstep;       /* number of sub-steps */
} komega_expm_result;

#ifdef MPI_VERSION
/* Available when <mpi.h> is included before this header. */
static inline void komega_expm_set_comm(komega_expm_problem *p, MPI_Comm comm) {
  p->has_comm = 1;
  p->comm = (int)MPI_Comm_c2f(comm);
}
#endif

/* The largest value of "flag" over the processes: a local size or an
 * allocation can fail on one process only, and all of them must then stay
 * out of the library together. Without <mpi.h>, or without a communicator,
 * this is the identity. */
static inline int komega_expm_any_(const komega_expm_problem *p, int flag) {
#ifdef MPI_VERSION
  if (p->has_comm) {
    int all = flag;
    MPI_Allreduce(&flag, &all, 1, MPI_INT, MPI_MAX, MPI_Comm_f2c((MPI_Fint)p->comm));
    return all;
  }
#else
  (void)p;
#endif
  return flag;
}

/*
 * psi <- exp(coef * H) psi for a Hermitian H.
 *
 *   p    : problem description (see above).
 *   coef : -i dt for the real-time evolution, -tau for the imaginary time.
 *   psi  : [ndim] (may be NULL if ndim = 0) in: the vector; out: the result, or with
 *          KOMEGA_EXPM_ITERMAX (and KOMEGA_EXPM_NO_STEP, ...) the vector at
 *          the part res->done of the interval (with KOMEGA_EXPM_NO_STEP, ...,
 *          KOMEGA_EXPM_LAPACK unless its norm overflows: it then contains
 *          Inf). After KOMEGA_EXPM_ITERMAX, another call with
 *          (1 - res->done) * coef continues (res->done can be 0 if itermax
 *          is too small for one sub-step: increase it then). Unchanged with
 *          KOMEGA_EXPM_ERR_ARG and KOMEGA_EXPM_ERR_NOMEM.
 *   res  : what was done; may be NULL.
 *
 * Returns a komega_expm_code. In an MPI program all the processes must call
 * this together, with a non-NULL p and the same has_comm / comm; they get the
 * same code, also when an argument is invalid on one of them only, or when
 * mmax, itermax, tol or coef differ between them (KOMEGA_EXPM_ERR_ARG).
 * For this, <mpi.h> must be included before this header in an MPI program:
 * only then the checks which the wrapper makes before it calls the library
 * (matvec, psi, ndim, mmax, itermax, tol, the sizes of the work arrays and
 * their allocation: KOMEGA_EXPM_ERR_ARG / KOMEGA_EXPM_ERR_NOMEM) are decided
 * by all the processes together. Without it a process which fails one of
 * them returns alone, and the others wait for it in komega_expm_init.
 */
static inline int komega_expm_apply(const komega_expm_problem *p, double _Complex coef,
                                    double _Complex *psi, komega_expm_result *res) {
  int ndim, mmax, itermax, status[3] = {0, 0, 0}, iwork[16], bad;
  int *comm;
  double tol, est[2] = {0.0, 0.0};
  double _Complex *basis = NULL, *v = NULL, *hv = NULL;
  double _Complex none = 0.0;
  double *rwork = NULL;
  size_t n1;

  if (res) {
    res->done = 0.0;
    res->error = 0.0;
    res->nprod = 0;
    res->nstep = 0;
  }
  if (p == NULL) return KOMEGA_EXPM_ERR_ARG; /* no communicator to agree over */
  /* Everything else is decided by all the processes together, also what
   * only one of them can see (its pointers and its local size). A process
   * without elements may pass psi = NULL. */
  bad = (p->matvec == NULL || p->ndim < 0 || p->ndim > INT_MAX || p->mmax < 2 ||
         p->itermax < 1 || !(p->tol > 0.0) || p->mmax > (INT_MAX - 16) / 2 ||
         (psi == NULL && p->ndim != 0));
  if (!bad) {
    n1 = p->ndim > 0 ? (size_t)p->ndim : 1;
    if (n1 > SIZE_MAX / sizeof(double _Complex) / (size_t)p->mmax) bad = 1;
  }
  if (komega_expm_any_(p, bad)) return KOMEGA_EXPM_ERR_ARG;

  ndim = (int)p->ndim;
  mmax = p->mmax;
  itermax = p->itermax;
  tol = p->tol;
  comm = p->has_comm ? (int *)&p->comm : NULL;
  n1 = ndim > 0 ? (size_t)ndim : 1;
  basis = (double _Complex *)malloc(n1 * (size_t)mmax * sizeof(double _Complex));
  v = (double _Complex *)malloc(n1 * sizeof(double _Complex));
  hv = (double _Complex *)malloc(n1 * sizeof(double _Complex));
  rwork = (double *)malloc((2 * (size_t)mmax + 16) * sizeof(double));
  bad = (basis == NULL || v == NULL || hv == NULL || rwork == NULL);
  if (komega_expm_any_(p, bad)) {
    free(basis);
    free(v);
    free(hv);
    free(rwork);
    return KOMEGA_EXPM_ERR_NOMEM;
  }

  /* basis keeps the normalized copy of psi, so that psi can be the work
   * space and the result. */
  if (psi == NULL) psi = &none; /* ndim = 0: never read or written */
  komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork,
                   status, est, comm);
  while (status[0] > 0) {
    p->matvec(v, hv, p->ctx);
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
  }
  if (res) {
    res->done = est[0];
    res->error = est[1];
    res->nprod = -status[0];
    res->nstep = status[2];
  }
  free(basis);
  free(v);
  free(hv);
  free(rwork);
  return status[1];
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* KOMEGA_EXPM_WRAP_H */
