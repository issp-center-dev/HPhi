/* SPDX-License-Identifier: GPL-3.0-or-later */
/* Test-only linker wrappers. Production HPhi never links this file. */
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif

extern void __real_zheev_(char *, char *, int *, double complex *, int *,
                          double *, double complex *, int *, double *, int *);
extern void __real_zheevd_(char *, char *, int *, double complex *, int *,
                           double *, double complex *, int *, double *, int *,
                           int *, int *, int *);

static void corrupt(const char *solver, int n, double complex *a, double *w,
                    int *info)
{
  const char *fault = getenv("HPHI_TEST_BLAS_FAULT");
  const char *target = getenv("HPHI_TEST_BLAS_SOLVER");
  const char *target_rank = getenv("HPHI_TEST_BLAS_RANK");
  int rank = 0, i;
#ifdef MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
  if (!fault || (target && strcmp(target, solver)) ||
      (target_rank && rank != atoi(target_rank)) || n != 3 || *info != 0) return;
  if (!strcmp(fault, "eigenvalue")) w[0] += 0.02; /* INFO remains zero */
  else if (!strcmp(fault, "residual")) {
    /* Exchange two columns: still orthonormal, wrong association. */
    for (i=0; i<n; ++i) {
      double complex t=a[i]; a[i]=a[i+n]; a[i+n]=t;
    }
  } else if (!strcmp(fault, "orthogonality")) {
    /* Still an eigenvector, but no longer normalized. */
    for (i=0; i<n; ++i) a[i] *= 2.0;
  } else if (!strcmp(fault, "nan")) w[0]=NAN;
  else if (!strcmp(fault, "nan-vector")) a[0]=NAN+I*NAN;
  else if (!strcmp(fault, "info")) *info=1;
}

void __wrap_zheev_(char *jobz, char *uplo, int *n, double complex *a, int *lda,
                   double *w, double complex *work, int *lwork, double *rwork,
                   int *info)
{
  __real_zheev_(jobz,uplo,n,a,lda,w,work,lwork,rwork,info);
  corrupt("ZHEEV",*n,a,w,info);
}

void __wrap_zheevd_(char *jobz, char *uplo, int *n, double complex *a, int *lda,
                    double *w, double complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info)
{
  __real_zheevd_(jobz,uplo,n,a,lda,w,work,lwork,rwork,lrwork,iwork,liwork,info);
  corrupt("ZHEEVD",*n,a,w,info);
}
