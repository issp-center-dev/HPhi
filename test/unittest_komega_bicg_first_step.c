#include "komega/komega.h"

#include <complex.h>
#include <math.h>
#include <stdio.h>

#ifdef MPI
#include <mpi.h>
#endif

/* A two-site Hamiltonian with hopping -2 and eigenvalues -2 and 2. */
static int check(const char *name, double complex b[2], double complex shadow[2],
                 double complex z[2], int expected_status, int comm, int rank) {
  int n = 2, nl = 1, nz = 2, max_steps = 8, status[3] = {0};
  double threshold = 1e-14;
  double complex r[2] = {0}, s[2] = {0}, x[2], hr[2], hs[2];

  if (rank == 0) {
    for (int i = 0; i < n; ++i) {
      r[i] = b[i];
      s[i] = shadow[i];
    }
  }
  komega_bicg_init(&n, &nl, &nz, x, z, &max_steps, &threshold, &comm);
  for (int step = 0; step < max_steps && status[0] >= 0; ++step) {
    hr[0] = -2 * r[1];
    hr[1] = -2 * r[0];
    hs[0] = -2 * s[1];
    hs[1] = -2 * s[0];
    double complex projection = conj(b[0]) * r[0] + conj(b[1]) * r[1];
#ifdef MPI
    MPI_Bcast(&projection, 1, MPI_C_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD);
#endif
    komega_bicg_update(hr, r, hs, s, x, &projection, status);
  }
  komega_bicg_finalize();
  if (status[0] >= 0 || status[1] != expected_status) {
    fprintf(stderr, "%s: expected terminal status %d, got (%d,%d)\n",
            name, expected_status, status[0], status[1]);
    return 1;
  }
  if (expected_status == 0) {
    for (int j = 0; j < nz; ++j) {
      double complex exact = pow(cabs(b[0] + b[1]), 2) / (2 * (z[j] + 2))
                           + pow(cabs(b[0] - b[1]), 2) / (2 * (z[j] - 2));
      double err = cabs(x[j] - exact);
      if (!isfinite(err) || err > 1e-12 * fmax(1, cabs(exact))) {
        fprintf(stderr, "%s: spectrum error %g at frequency %d\n", name, err, j);
        return 1;
      }
    }
  }
  return 0;
}

int main(int argc, char **argv) {
  int comm = 0, rank = 0;
#ifdef MPI
  MPI_Init(&argc, &argv);
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#else
  (void)argc;
  (void)argv;
#endif
  double complex almost_eigen[] = {0.3 + 0.5 * I, (0.3 + 0x1p-52) + (0.5 + 0x1p-52) * I};
  double complex z[] = {-18.4 + 0.08 * I, -1.99 + 0.08 * I};
  double complex eigen[] = {1, 1}, near_pole[] = {-2 + 1e-12 * I, -1 + 0.01 * I};
  double complex singular[] = {-2, 1}, right[] = {1, 0}, orthogonal[] = {0, 1};
  int failed = check("near eigenvector", almost_eigen, almost_eigen, z, 0, comm, rank);
  failed |= check("near pole", eigen, eigen, near_pole, 0, comm, rank);
  failed |= check("singular seed", eigen, eigen, singular, 2, comm, rank);
  failed |= check("orthogonal shadow", right, orthogonal, z, 4, comm, rank);
#ifdef MPI
  MPI_Finalize();
#endif
  return failed;
}
