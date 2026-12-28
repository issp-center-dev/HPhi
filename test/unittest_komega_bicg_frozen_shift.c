/* Unit test of the bundled shifted BiCG solver: shifts which have converged
 * must stay frozen while the iteration goes on for the others.
 *
 * H is diagonal with eigenvalues in [0, 30], and the frequencies cover the
 * range from below the spectrum (fast convergence) to its inside (slow).
 * pi of a converged shift used to be scaled up at every seed switch until it
 * overflowed, and the solver stopped with status 5 although the solution was
 * fine. The same overflow occurred in komega_bicg_restart, which replays all
 * the saved iterations.
 *  1. the solve converges and x agrees with the exact solution,
 *  2. the reported residual norm of every converged shift is finite, below
 *     the threshold, and does not change after the convergence,
 *  3. stop at itermax, restart, and converge to the same solution. */
#include "komega/komega.h"

#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef MPI
#include <mpi.h>
#endif

#define NDIM 2500
#define NZ 40
#define MAXIT 6000
#define NCUT 1500

static const double threshold = 1.0e-9;
static double h[NDIM], phi[NDIM];
static double complex zs[NZ], x[NZ];
static double complex v2[NDIM], v12[NDIM], v4[NDIM], v14[NDIM];
static double complex alpha[MAXIT], beta[MAXIT], r_l_save[MAXIT];
static int comm = 0;
static int nfail = 0;

static void check(const char *name, int ok, const int *status) {
  if (ok) return;
  nfail++;
  printf("FAILED: %s status=(%d,%d,%d)\n", name, status[0], status[1], status[2]);
  fflush(stdout);
}

/* Iterate until the solver stops. Returns 1 if the residual norms of the
 * converged shifts behave as described above. */
static int iterate(int *status) {
  double res[NZ], res_conv[NZ];
  int i, k, ok = 1;

  for (k = 0; k < NZ; k++) res_conv[k] = -1.0;
  do {
    double complex r_l = 0.0;
    for (i = 0; i < NDIM; i++) {
      r_l += phi[i] * v2[i];
      v12[i] = h[i] * v2[i];
      v14[i] = h[i] * v4[i];
    }
    komega_bicg_update(v12, v2, v14, v4, x, &r_l, status);
    if (status[1] >= 2) break;
    komega_bicg_getresidual(res);
    for (k = 0; k < NZ; k++) {
      if (!isfinite(res[k])) ok = 0;
      if (res_conv[k] >= 0.0) {
        if (res[k] != res_conv[k]) ok = 0;
      } else if (res[k] < threshold) {
        res_conv[k] = res[k];
      }
    }
  } while (status[0] >= 0);
  return ok;
}

static double max_error(void) {
  double err = 0.0;
  int i, k;
  for (k = 0; k < NZ; k++) {
    double complex exact = 0.0;
    double d;
    for (i = 0; i < NDIM; i++) exact += phi[i] * phi[i] / (zs[k] - h[i]);
    d = cabs(x[k] - exact);
    if (!(d <= err)) err = d; /* NaN counts as an error */
  }
  return err;
}

int main(int argc, char **argv) {
  int ndim = NDIM, nl = 1, nz = NZ, itermax, iter_old, i, status[3] = {0, 0, 0}, ok;
  double thr = threshold, norm = 0.0;
  double complex z_seed;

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
    h[i] = 30.0 * (i + 0.5) / NDIM;
    phi[i] = exp(-0.25 * h[i]);
    norm += phi[i] * phi[i];
  }
  for (i = 0; i < NDIM; i++) phi[i] /= sqrt(norm);
  for (i = 0; i < NZ; i++) zs[i] = -5.0 + 10.0 * i / NZ + 0.005 * I;

  /* 1, 2. full solve */
  for (i = 0; i < NDIM; i++) v2[i] = v4[i] = phi[i];
  itermax = MAXIT;
  komega_bicg_init(&ndim, &nl, &nz, x, zs, &itermax, &thr, &comm);
  ok = iterate(status);
  komega_bicg_finalize();
  check("converged", status[0] < 0 && status[1] == 0, status);
  check("the iteration is longer than the cut of the restart test", -status[0] > NCUT, status);
  check("residual norms of the converged shifts", ok, status);
  check("solution", max_error() < 1e-6, status);

  /* 3. stop at NCUT and restart */
  for (i = 0; i < NDIM; i++) v2[i] = v4[i] = phi[i];
  itermax = NCUT;
  komega_bicg_init(&ndim, &nl, &nz, x, zs, &itermax, &thr, &comm);
  iterate(status);
  check("stopped at itermax", status[0] == -NCUT && status[1] == 1, status);
  if (status[0] == -NCUT && status[1] == 1) {
    iter_old = NCUT;
    komega_bicg_getcoef(alpha, beta, &z_seed, r_l_save);
    komega_bicg_getvec(v12, v14);
    komega_bicg_finalize();
    itermax = MAXIT;
    komega_bicg_restart(&ndim, &nl, &nz, x, zs, &itermax, &thr, status, &iter_old,
                        v2, v12, v4, v14, alpha, beta, &z_seed, r_l_save, &comm);
    check("restart data are accepted", status[0] == NCUT && status[1] == 0, status);
    if (status[0] == NCUT) {
      ok = iterate(status);
      check("converged after the restart", status[0] < 0 && status[1] == 0, status);
      check("residual norms after the restart", ok, status);
      check("solution after the restart", max_error() < 1e-6, status);
    }
  }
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
