/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "blas_check.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "The BLAS result checker requires IEEE finite-value checks (no fast-math)"
#endif

/* Same LP64 Fortran entry points used by matrixlapack.c and CalcByLOBPCG.c.
 * Do not call complex-return zdotc/zdotu from C: their ABI varies. */
extern void zheev_(char *, char *, int *, double complex *, int *, double *,
                   double complex *, int *, double *, int *);
extern void zheevd_(char *, char *, int *, double complex *, int *, double *,
                    double complex *, int *, double *, int *, int *, int *, int *);

enum { MAX_N = 64 };
/* Much larger than O(n * DBL_EPSILON), much smaller than the reported error. */
static const double tol = 1e-10;

static double lambda(int k, int n)
{
  const double t = (double)k / (n - 1);
  return -2.0 + 0.2*t + 5.0*t*t;
}

static int finite_complex(double complex z)
{
  return isfinite(creal(z)) && isfinite(cimag(z));
}

/* Construct H = U diag(lambda) U^H, U_ik = phase_i exp(2 pi i i k/n)/sqrt(n).
 * A phase-rotated circulant Hermitian matrix with distinct known eigenvalues.
 * Only scalar C arithmetic/libm is used to construct and verify it.
 * Both triangles are filled, with exact Hermitian symmetry. */
static void make_matrix(int n, double complex *h)
{
  double complex column[MAX_N], phase[MAX_N];
  const double two_pi = 2.0 * acos(-1.0);
  int d, k, i, j;
  for (d = 0; d < n; ++d) {
    double complex s = 0.0;
    for (k = 0; k < n; ++k) {
      double a = two_pi * d * k / n;
      s += lambda(k, n) * (cos(a) + I*sin(a));
    }
    column[d] = s / n;
  }
  for (i = 0; i < n; ++i) {
    const double a = 0.13*i + 0.17*i*i/n;
    phase[i] = cos(a) + I*sin(a);
  }
  for (j = 0; j < n; ++j) {
    h[j+n*j] = creal(column[0]);
    for (i = 0; i < j; ++i) {
      h[i+n*j] = phase[i]*column[(i-j+n)%n]*conj(phase[j]);
      h[j+n*i] = conj(h[i+n*j]);
    }
  }
}

/* Verify eigenvalues, normalized residual and V^H V - I independently.
 * Checking every eigenpair avoids accepting permutations or a bad subspace.
 * A finite check must precede comparisons (NaN can otherwise pass). */
static const char *verify(int n, const double complex *h,
                          const double complex *v, const double *w,
                          double *error)
{
  int i, j, k;
  double hnorm2 = 0.0;
  for (i = 0; i < n*n; ++i) {
    const double x = cabs(h[i]);
    hnorm2 += x*x;
    if (!finite_complex(v[i])) return "non-finite eigenvector";
  }
  for (j = 0; j < n; ++j) {
    double res2 = 0.0;
    if (!isfinite(w[j])) return "non-finite eigenvalue";
    *error = fabs(w[j] - lambda(j, n)) / fmax(1.0, fabs(lambda(n-1, n)));
    if (!isfinite(*error) || *error > tol) return "eigenvalue";
    for (i = 0; i < n; ++i) {
      double complex r = -w[j] * v[i+n*j];
      double x;
      for (k = 0; k < n; ++k) r += h[i+n*k] * v[k+n*j];
      x = cabs(r);
      res2 += x*x;
    }
    *error = sqrt(res2 / hnorm2);
    if (!isfinite(*error) || *error > tol) return "residual";
    for (k = 0; k <= j; ++k) {
      double complex dot = -(k == j);
      for (i = 0; i < n; ++i) dot += conj(v[i+n*k])*v[i+n*j];
      *error = cabs(dot);
      if (!isfinite(*error) || *error > tol) return "orthogonality";
    }
  }
  return NULL;
}

/* Fixed, documented workspace sufficient for JOBZ=V, N>=2 in both solvers.
 * Heap allocations keep rank/thread stacks small. No query of a bad library
 * is trusted to determine allocation sizes. */
static int check_solver(int n, int divide_conquer, int rank, const char *host)
{
  char jobz = 'V', uplo = 'U';
  int lda = n, info = -999;
  const int size = n;
  int lwork = n*n+2*n, lrwork = 1+5*n+2*n*n, liwork = 3+5*n;
  double complex *h = malloc((size_t)n*n*sizeof(*h));
  double complex *v = malloc((size_t)n*n*sizeof(*v));
  double complex *work = malloc((size_t)lwork*sizeof(*work));
  double *rwork = malloc((size_t)lrwork*sizeof(*rwork));
  int *iwork = malloc((size_t)liwork*sizeof(*iwork));
  double w[MAX_N], error = NAN;
  const char *solver = divide_conquer ? "ZHEEVD" : "ZHEEV";
  const char *failure = NULL;
  int j;
  if (!h || !v || !work || !rwork || !iwork) {
    failure = "allocation";
  } else {
    make_matrix(n, h);
    memcpy(v, h, (size_t)n*n*sizeof(*v));
    for (j = 0; j < n; ++j) w[j] = NAN;
    if (divide_conquer)
      zheevd_(&jobz, &uplo, &n, v, &lda, w, work, &lwork, rwork,
              &lrwork, iwork, &liwork, &info);
    else
      zheev_(&jobz, &uplo, &n, v, &lda, w, work, &lwork, rwork, &info);
    if (info != 0 || n != size || lda != size) failure = "LAPACK status/ABI";
    else failure = verify(size, h, v, w, &error);
  }
  if (failure) {
    fprintf(stderr,
            "[HPhi] BLAS/LAPACK self-check FAILED: rank=%d host=%s "
            "solver=%s n=%d INFO=%d check=%s error=%.6e tolerance=%.1e\n",
            rank, host, solver, size, info, failure, error, tol);
    fflush(stderr);
  }
  free(h);
  free(v);
  free(work);
  free(rwork);
  free(iwork);
  return failure != NULL;
}

int HPhiBlasCheckAllRanks(void)
{
  const int sizes[] = {3, 33, 64};
  int rank = 0, local_failure = 0, failures = 0, solver;
  unsigned int k;
#ifdef MPI
  char host[MPI_MAX_PROCESSOR_NAME+1];
  int hostlen;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Get_processor_name(host, &hostlen);
  host[hostlen] = '\0';
#else
  const char *host = "local";
#endif
  for (solver = 0; solver < 2 && !local_failure; ++solver)
    for (k = 0; k < sizeof(sizes)/sizeof(sizes[0]) && !local_failure; ++k)
      local_failure = check_solver(sizes[k], solver, rank, host);

#ifdef MPI
  /* All ranks enter this collective, including a rank with a bad result.
   * The caller can then abort the complete job using exitMPI. */
  MPI_Allreduce(&local_failure, &failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#else
  failures = local_failure;
#endif
  if (failures && rank == 0) {
    fprintf(stderr,
            "[HPhi] BLAS/LAPACK self-check rejected this run (%d failing rank(s)). "
            "Check the linked library and CPU kernel. For the known OpenBLAS "
            "armv8sve issue, use OpenBLAS >= 0.3.28 or set "
            "OPENBLAS_CORETYPE=ARMV8 before launching HPhi; rerun the tests.\n",
            failures);
    fflush(stderr);
  }
#ifdef MPI
  /* On failure let rank 0 flush the summary before all callers abort. */
  if (failures) MPI_Barrier(MPI_COMM_WORLD);
#endif
  return failures != 0;
}
