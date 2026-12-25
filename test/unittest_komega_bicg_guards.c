/* Unit tests for the guards of the bundled shifted BiCG solver which the
 * scalar checks of komega_bicg_update do not cover:
 *  1. NaN from the H^dagger product in the last iteration (the shadow
 *     residual is not used again, so no scalar becomes NaN),
 *  2. overflow of the projected solution x while all scalars stay finite,
 *  3. NaN/Inf in the data given to komega_bicg_restart,
 *  4. komega_bicg_restart with 0 < itermax < iter_old (the arrays for the
 *     restart data must hold iter_old entries).
 *  5. a well-conditioned system with a large scale (H ~ 1e60): alpha is tiny
 *     (~1e-61) but valid and must not be reported as breakdown 2,
 *  6. restart data with which the seed switch overflows: the failure must
 *     not be replaced by "itermax reached".
 * Without the guards, cases 1-3 report "converged" (status[1] == 0) and
 * case 4 writes beyond the allocated arrays.
 * With MPI every process holds a copy of the same small system and the bad
 * value is put on the last process only: all processes must stop together
 * (run with more than one process, under a timeout, to test this). */
#include "komega/komega.h"

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#ifdef MPI
#include <mpi.h>
#endif

#define NDIM 6
#define NZ 3
#define MAXIT 40

static int comm = 0;
static int bad_here = 1; /* the bad value is injected on this process */
static int nfail = 0;
static const double threshold = 1.0e-10;
static double complex hdiag[NDIM];
static double complex zs[NZ] = {-1.0 + 0.3 * I, 0.2 + 0.5 * I, 4.0 - 0.2 * I};

static void check(const char *name, int ok, const int *status) {
  if (!ok) {
    nfail++;
    printf("FAILED: %s status=(%d,%d,%d)\n", name, status[0], status[1], status[2]);
    fflush(stdout);
  }
}

/* Restart data of one run. */
typedef struct {
  int iter;
  double complex z_seed;
  double complex alpha[MAXIT], beta[MAXIT], r_l[NDIM * MAXIT];
  double complex v2[NDIM], v12[NDIM], v4[NDIM], v14[NDIM];
} saved_t;

/* Solve (z - H) x = b with H = diag(hdiag), nl = ndim (identity projection).
 * poison_dagger > 0: the H^dagger product of that iteration returns NaN.
 * Returns the number of iterations; fills status and (optionally) the restart data. */
static int run(int itermax, int poison_dagger, double complex *x, int *status, saved_t *save) {
  int ndim = NDIM, nl = NDIM, nz = NZ, i, it = 0;
  double thr = threshold;
  double complex v2[NDIM], v12[NDIM], v4[NDIM], v14[NDIM], r_l[NDIM];

  for (i = 0; i < NDIM; i++) {
    v2[i] = 1.0;
    v4[i] = 1.0;
  }
  status[0] = status[1] = status[2] = 0;
  komega_bicg_init(&ndim, &nl, &nz, x, zs, &itermax, &thr, &comm);
  while (status[0] >= 0) {
    it++;
    for (i = 0; i < NDIM; i++) {
      r_l[i] = v2[i];
      v12[i] = hdiag[i] * v2[i];
      v14[i] = conj(hdiag[i]) * v4[i];
    }
    if (it == poison_dagger && bad_here) v14[0] = NAN;
    komega_bicg_update(v12, v2, v14, v4, x, r_l, status);
  }
  if (save != NULL) {
    save->iter = it;
    komega_bicg_getcoef(save->alpha, save->beta, &save->z_seed, save->r_l);
    komega_bicg_getvec(save->v12, save->v14);
    memcpy(save->v2, v2, sizeof(v2));
    memcpy(save->v4, v4, sizeof(v4));
  }
  komega_bicg_finalize();
  return it;
}

static void restart(const saved_t *s, int itermax, double complex *x, int *status) {
  int ndim = NDIM, nl = NDIM, nz = NZ, iter_old = s->iter;
  double thr = threshold;
  saved_t w = *s;

  status[0] = status[1] = status[2] = 0;
  komega_bicg_restart(&ndim, &nl, &nz, x, zs, &itermax, &thr, status, &iter_old,
                      w.v2, w.v12, w.v4, w.v14, w.alpha, w.beta, &w.z_seed, w.r_l, &comm);
  komega_bicg_finalize();
}

static double max_error(const double complex *x) {
  double err = 0.0;
  int i, k;
  for (k = 0; k < NZ; k++)
    for (i = 0; i < NDIM; i++) {
      double d = cabs(x[i + NDIM * k] - 1.0 / (zs[k] - hdiag[i]));
      if (!(d <= err)) err = d; /* NaN counts as an error */
    }
  return err;
}

int main(int argc, char **argv) {
  int status[3], i, niter, half;
  double complex x[NDIM * NZ];
  saved_t full, part, bad;

#ifdef MPI
  int rank, size;
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  bad_here = (rank == size - 1);
#else
  (void)argc;
  (void)argv;
#endif
  for (i = 0; i < NDIM; i++) hdiag[i] = 0.5 * i - 0.05 * I * (i + 1);

  /* reference run */
  niter = run(MAXIT, 0, x, status, &full);
  check("clean run converges", status[1] == 0 && niter <= NDIM + 1 && max_error(x) < 1e-8, status);

  /* 1. NaN from H^dagger in the last iteration */
  run(MAXIT, niter, x, status, NULL);
  check("NaN from H^dagger in the last iteration", status[0] < 0 && status[1] == 5, status);

  /* 2. overflow of x: one-dimensional H = 0, z = 0.5, huge projection */
  {
    int ndim = 1, nl = 1, nz = 1, itermax = 5;
    double thr = threshold;
    double complex z1[1] = {0.5}, x1[1], v2[1] = {1.0}, v4[1] = {1.0}, v12[1], v14[1], r_l[1];
    status[0] = status[1] = status[2] = 0;
    komega_bicg_init(&ndim, &nl, &nz, x1, z1, &itermax, &thr, &comm);
    while (status[0] >= 0) {
      r_l[0] = (bad_here ? 1.0e308 : 1.0) * v2[0];
      v12[0] = 0.0;
      v14[0] = 0.0;
      komega_bicg_update(v12, v2, v14, v4, x1, r_l, status);
    }
    komega_bicg_finalize();
    check("overflow of x", status[0] < 0 && status[1] == 5, status);
  }

  /* 2b. the largest finite number is not an overflow: x = DBL_MAX exactly */
  {
    int ndim = 1, nl = 1, nz = 1, itermax = 5;
    double thr = threshold;
    double complex z1[1] = {0.5}, x1[1], v2[1] = {1.0}, v4[1] = {1.0}, v12[1], v14[1], r_l[1];
    status[0] = status[1] = status[2] = 0;
    komega_bicg_init(&ndim, &nl, &nz, x1, z1, &itermax, &thr, &comm);
    while (status[0] >= 0) {
      r_l[0] = 0.5 * DBL_MAX * v2[0];
      v12[0] = 0.0;
      v14[0] = 0.0;
      komega_bicg_update(v12, v2, v14, v4, x1, r_l, status);
    }
    komega_bicg_finalize();
    check("largest finite x is accepted",
          status[0] < 0 && status[1] == 0 && creal(x1[0]) == DBL_MAX, status);
  }

  /* 2c. NaN in the projection r_l of one process only */
  {
    int ndim = 1, nl = 1, nz = 1, itermax = 5;
    double thr = threshold;
    double complex z1[1] = {0.5}, x1[1], v2[1] = {1.0}, v4[1] = {1.0}, v12[1] = {0.0}, v14[1] = {0.0}, r_l[1];
    status[0] = status[1] = status[2] = 0;
    r_l[0] = bad_here ? NAN : 1.0;
    komega_bicg_init(&ndim, &nl, &nz, x1, z1, &itermax, &thr, &comm);
    komega_bicg_update(v12, v2, v14, v4, x1, r_l, status);
    komega_bicg_finalize();
    check("NaN in r_l on one process", status[0] < 0 && status[1] == 5, status);
  }

  /* 3. non-finite restart data */
  restart(&full, MAXIT, x, status);
  check("restart reproduces the solution", status[1] == 0 && max_error(x) < 1e-8, status);
  bad = full; if (bad_here) bad.v4[1] = NAN;
  restart(&bad, MAXIT, x, status);
  check("NaN in saved v4", status[0] < 0 && status[1] == 5, status);
  bad = full; if (bad_here) bad.v14[1] = NAN;
  restart(&bad, MAXIT, x, status);
  check("NaN in saved v14", status[0] < 0 && status[1] == 5, status);
  bad = full; if (bad_here) bad.v12[1] = INFINITY;
  restart(&bad, MAXIT, x, status);
  check("Inf in saved v12", status[0] < 0 && status[1] == 5, status);
  bad = full; if (bad_here) bad.r_l[1] = NAN;
  restart(&bad, MAXIT, x, status);
  check("NaN in saved r_l", status[0] < 0 && status[1] == 5, status);
  bad = full; bad.alpha[0] = NAN;
  restart(&bad, MAXIT, x, status);
  check("NaN in saved alpha", status[0] < 0 && status[1] == 5, status);

  /* 4. itermax smaller than the number of saved iterations */
  half = niter / 2;
  run(half, 0, x, status, &part);
  check("stopped at itermax", status[0] == -half && status[1] == 1, status);
  restart(&part, 1, x, status);
  check("restart with 0 < itermax < iter_old", status[0] == -half && status[1] == 1, status);

  /* 5. large scale of H: every process holds the same 2x2 system */
  {
    int n = 2, nl = 2, nz = 2, itermax = 8, j;
    double thr = 1e-12, h[2] = {1e60, 2e60}, err = 0.0;
    double complex z2[2] = {0.0, 1e59}, r[2] = {1, 1}, s[2] = {1, 1}, x2[4], hr[2], hs[2], r_l[2];
    status[0] = status[1] = status[2] = 0;
    komega_bicg_init(&n, &nl, &nz, x2, z2, &itermax, &thr, &comm);
    while (status[0] >= 0) {
      for (i = 0; i < n; i++) {
        hr[i] = h[i] * r[i];
        hs[i] = h[i] * s[i];
        r_l[i] = r[i];
      }
      komega_bicg_update(hr, r, hs, s, x2, r_l, status);
    }
    komega_bicg_finalize();
    for (j = 0; j < nz; j++)
      for (i = 0; i < n; i++) {
        double complex exact = 1.0 / (z2[j] - h[i]);
        double d = cabs(x2[i + n * j] - exact) / cabs(exact);
        if (!(d <= err)) err = d;
      }
    check("large scale of H", status[0] < 0 && status[1] == 0 && err < 1e-10, status);
  }

  /* 6. the seed switch overflows while the restart data are replayed */
  {
    int n = 1, nl = 1, nz = 1, itermax = 2, iter_old = 2;
    double thr = 1e-12;
    double complex z1[1] = {-1 + 1e-10}, x1[1], z_seed = 0.0;
    double complex a2[2] = {1, 1}, b2[2] = {0, 0}, r_l[2] = {1, 1};
    double complex v2[1] = {1}, v4[1] = {1}, v12[1] = {1e150}, v14[1] = {1e150};
    status[0] = status[1] = status[2] = 0;
    komega_bicg_restart(&n, &nl, &nz, x1, z1, &itermax, &thr, status, &iter_old,
                        v2, v12, v4, v14, a2, b2, &z_seed, r_l, &comm);
    komega_bicg_finalize();
    check("overflow in the seed switch at restart", status[0] < 0 && status[1] == 5, status);
  }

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
