/* Unit test of the bundled shifted BiCG solver: komega_bicg_getresidual as
 * long as no residual vector has been computed since komega_bicg_init.
 *
 * The residual norm is a module variable that used to keep its value over
 * komega_bicg_finalize / komega_bicg_init. When the first update of a new
 * solve ended with an error, komega_bicg_getresidual returned the norm of
 * the solve before (that of a converged one: below the threshold) or 0 in a
 * fresh process, i.e. a failed solve looked converged.
 *  1. before the first update: DBL_MAX for every shift,
 *  2. after a completed update: the finite residual norms,
 *  3. a converged solve, then a new solve whose first update fails
 *     (non-finite vector): DBL_MAX again, not the norms of the solve before. */
#include "komega/komega.h"

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>

#ifdef MPI
#include <mpi.h>
#endif

#define NDIM 8
#define NZ 3
#define MAXIT 100

static const double threshold = 1.0e-10;
static double h[NDIM], phi[NDIM];
static double complex zs[NZ], x[NZ];
static double complex v2[NDIM], v12[NDIM], v4[NDIM], v14[NDIM];
static int comm = 0;
static int nfail = 0;

static void check(const char *name, int ok, const int *status, const double *res) {
  if (ok) return;
  nfail++;
  printf("FAILED: %s status=(%d,%d,%d) res=(%.3e,%.3e,%.3e)\n", name,
         status[0], status[1], status[2], res[0], res[1], res[2]);
  fflush(stdout);
}

static int all_unknown(const double *res) {
  int k;
  for (k = 0; k < NZ; k++) if (res[k] != DBL_MAX) return 0;
  return 1;
}

static void update(int *status) {
  double complex r_l = 0.0;
  int i;
  for (i = 0; i < NDIM; i++) {
    r_l += phi[i] * v2[i];
    v12[i] = h[i] * v2[i];
    v14[i] = h[i] * v4[i];
  }
  komega_bicg_update(v12, v2, v14, v4, x, &r_l, status);
}

int main(int argc, char **argv) {
  int ndim = NDIM, nl = 1, nz = NZ, itermax = MAXIT, i, k, status[3] = {0, 0, 0}, ok;
  double thr = threshold, norm = 0.0, res[NZ];

#ifdef MPI
  /* Every process solves the same system on its own. */
  int rank;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_SELF);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#else
  (void)argc;
  (void)argv;
#endif

  for (i = 0; i < NDIM; i++) {
    h[i] = 1.0 + i;
    phi[i] = 1.0 / (1.0 + i);
    norm += phi[i] * phi[i];
  }
  for (i = 0; i < NDIM; i++) phi[i] /= sqrt(norm);
  for (k = 0; k < NZ; k++) zs[k] = -1.0 - k + 0.5 * I;

  /* 1. no update yet */
  for (i = 0; i < NDIM; i++) v2[i] = v4[i] = phi[i];
  komega_bicg_init(&ndim, &nl, &nz, x, zs, &itermax, &thr, &comm);
  for (k = 0; k < NZ; k++) res[k] = -1.0;
  komega_bicg_getresidual(res);
  check("before the first update", all_unknown(res), status, res);

  /* 2. one completed update, then the whole solve */
  update(status);
  for (k = 0; k < NZ; k++) res[k] = -1.0;
  komega_bicg_getresidual(res);
  ok = status[1] == 0;
  for (k = 0; k < NZ; k++) if (!(res[k] >= 0.0 && res[k] < 10.0)) ok = 0;
  check("after a completed update", ok, status, res);
  while (status[0] >= 0) update(status);
  komega_bicg_getresidual(res);
  ok = status[0] < 0 && status[1] == 0;
  for (k = 0; k < NZ; k++) if (!(res[k] < threshold)) ok = 0;
  check("converged solve", ok, status, res);
  komega_bicg_finalize();

  /* 3. a new solve whose first update fails */
  for (i = 0; i < NDIM; i++) v2[i] = v4[i] = phi[i];
  komega_bicg_init(&ndim, &nl, &nz, x, zs, &itermax, &thr, &comm);
  v2[0] = NAN;
  update(status);
  for (k = 0; k < NZ; k++) res[k] = -1.0;
  komega_bicg_getresidual(res);
  check("the first update fails", status[0] < 0 && status[1] >= 2, status, res);
  check("no residual after a failed first update", all_unknown(res), status, res);
  komega_bicg_finalize();

#ifdef MPI
  {
    int nfail_all = 0;
    MPI_Allreduce(&nfail, &nfail_all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    nfail = nfail_all;
    MPI_Finalize();
    if (rank != 0) return nfail != 0;
  }
#endif
  if (nfail == 0) {
    printf("UNIT TEST PASSED\n");
    return 0;
  }
  printf("UNIT TEST FAILED: %d checks\n", nfail);
  return 1;
}
