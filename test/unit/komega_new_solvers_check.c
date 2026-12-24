/* HPhi: Quantum Lattice Model Simulator for Exact Diagonalization Methods */
/* Checks that the solvers added to the bundled Komega library (kernel
 * polynomial method, Krylov time evolution, shifted block BiCG) are built,
 * linked and called with the right conventions inside HPhi's build, serial
 * and MPI (the communicator is passed as a pointer to a Fortran handle).
 *
 * The matrix is diagonal, H = diag(d_0 ... d_63), with the elements dealt out
 * to the processes in turn, so that the products are local, the exact results
 * are elementary and every inner product needs all the processes. */
#ifdef MPI
#include <mpi.h>
#endif
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include "komega.h"
#include "komega_expm_wrap.h" /* after <mpi.h>: komega_expm_set_comm */

#define NGLOBAL 64
#define NMOM 6
#define NMOM_GREEN 120
#define MMAX 16
#define NRHS 2
#define NZ 2

static double diag[NGLOBAL]; /* in (-1, 1), unevenly spaced */
static int nloc = 0, global_index[NGLOBAL], myrank = 0, nfail = 0;
static int *comm_ptr = NULL;
#ifdef MPI
static int fcomm;
#endif

static double complex sum_all(double complex local) {
#ifdef MPI
  double in[2] = {creal(local), cimag(local)}, out[2];
  MPI_Allreduce(in, out, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return out[0] + I * out[1];
#else
  return local;
#endif
}

static double max_all(double local) {
#ifdef MPI
  double out;
  MPI_Allreduce(&local, &out, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return out;
#else
  return local;
#endif
}

static void check(const char *name, int ok, double err) {
  if (!ok) nfail++;
  if (myrank == 0) printf("  %s  %-46s %.2e\n", ok ? "ok  " : "FAIL", name, err);
}

static void matvec(const double complex *v, double complex *hv) {
  int i;
  for (i = 0; i < nloc; i++) hv[i] = diag[global_index[i]] * v[i];
}

/* mu_n = <r|T_n(H)|r> with |r> = (1, ..., 1) / sqrt(N), and the density of states from them */
static void check_kpm(void) {
  int ndim = nloc, nl = 1, nmom = NMOM, idouble = 0, status[3], i, n, kernel = 0, ne = 1, dstatus;
  double emin = -1.0, emax = 1.0, margin = 0.0, kparam = 0.0, err = 0.0, e = 0.2, ref;
  double complex v2[NGLOBAL], v12[NGLOBAL], left[NGLOBAL], mu[NMOM], v_l[1], local, dos[1];

  for (i = 0; i < nloc; i++) v2[i] = left[i] = 1.0 / sqrt((double)NGLOBAL);
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, comm_ptr);
  check("kpm: init", status[0] >= 0 && status[1] == 0, (double)status[1]);
  if (status[0] < 0) return;
  for (;;) {
    matvec(v2, v12);
    local = 0.0;
    for (i = 0; i < nloc; i++) local += conj(left[i]) * v2[i];
    v_l[0] = sum_all(local);
    komega_kpm_update(v12, v2, v_l, mu, status);
    if (status[0] < 0) break;
  }
  komega_kpm_finalize();
  check("kpm: all the moments stored", status[1] == 0 && status[2] == NMOM, (double)status[1]);
  if (status[1] != 0) return;
  for (n = 0; n < NMOM; n++) {
    ref = 0.0;
    for (i = 0; i < NGLOBAL; i++) ref += cos(n * acos(diag[i])) / NGLOBAL;
    err = fmax(err, cabs(mu[n] - ref));
  }
  check("kpm: moments", err < 1e-13, err);
  /* without a kernel: rho(e) = [mu_0 + 2 sum_n mu_n T_n(e)] / (pi sqrt(1 - e^2)) */
  komega_kpm_dos(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &ne, &e, dos, &dstatus);
  ref = creal(mu[0]);
  for (n = 1; n < NMOM; n++) ref += 2.0 * creal(mu[n]) * cos(n * acos(e));
  ref /= acos(-1.0) * sqrt(1.0 - e * e);
  check("kpm: density of states", dstatus == 0 && cabs(dos[0] - ref) < 1e-13, cabs(dos[0] - ref));
}

/* <r|(z - H)^{-1}|r> from the moments. Without a kernel the truncation error
   falls as exp(-nmom * eta') with eta' of the order of Im z in the scaled
   variable, so that 120 moments are far more than enough at Im z = 0.5 (measured error
   3e-16; the tolerance is 1e-12). */
static void check_kpm_green(void) {
  int ndim = nloc, nl = 1, nmom = NMOM_GREEN, idouble = 1, status[3], i, kernel = 0, nz = 2, gstatus;
  double emin = -1.0, emax = 1.0, margin = 0.05, kparam = 0.0, err = 0.0;
  double complex v2[NGLOBAL], v12[NGLOBAL], mu[NMOM_GREEN], v_l[1] = {0.0}, ref;
  double complex z[2] = {0.3 + 0.5 * I, -0.6 - 0.5 * I}, g[2];

  for (i = 0; i < nloc; i++) v2[i] = 1.0 / sqrt((double)NGLOBAL);
  komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble, v2, status, comm_ptr);
  while (status[0] >= 0) {
    matvec(v2, v12);
    komega_kpm_update(v12, v2, v_l, mu, status); /* v_l is not referenced with idouble = 1 */
  }
  komega_kpm_finalize();
  check("kpm: moments for the Green's function", status[1] == 0 && status[2] == NMOM_GREEN, (double)status[1]);
  if (status[1] != 0) return;
  komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam, &nz, z, g, &gstatus);
  for (i = 0; i < nz && gstatus == 0; i++) {
    int j;
    ref = 0.0;
    for (j = 0; j < NGLOBAL; j++) ref += 1.0 / (z[i] - diag[j]) / NGLOBAL;
    err = fmax(err, cabs(g[i] - ref));
  }
  check("kpm: Green's function", gstatus == 0 && err < 1e-12, gstatus == 0 ? err : (double)gstatus);
}

static void matvec_cb(const double complex *v, double complex *out, void *ctx) {
  (void)ctx;
  matvec(v, out);
}

/* the same evolution through komega_expm_apply of komega_expm_wrap.h */
static void check_expm_wrap(void) {
  komega_expm_problem p = {0};
  komega_expm_result res;
  double complex psi[NGLOBAL];
  double err = 0.0, t = 0.7;
  int i, code;

  p.ndim = nloc;
  p.mmax = MMAX;
  p.itermax = 100;
  p.tol = 1e-12;
  p.matvec = matvec_cb;
#ifdef MPI
  komega_expm_set_comm(&p, MPI_COMM_WORLD);
#endif
  for (i = 0; i < nloc; i++) psi[i] = 1.0 / sqrt((double)NGLOBAL);
  code = komega_expm_apply(&p, -I * t, psi, &res);
  check("expm wrapper: finished", code == KOMEGA_EXPM_FINISHED && res.done == 1.0, (double)code);
  if (code != KOMEGA_EXPM_FINISHED) {
    if (myrank == 0) printf("       %s\n", komega_expm_status_message(code));
    return;
  }
  for (i = 0; i < nloc; i++)
    err = fmax(err, cabs(psi[i] - cexp(-I * t * diag[global_index[i]]) / sqrt((double)NGLOBAL)));
  err = max_all(err);
  check("expm wrapper: exp(-i t H) psi", err < 1e-11, err);
}

/* exp(-i t H)|r> */
static void check_expm(void) {
  int ndim = nloc, mmax = MMAX, itermax = 100, status[3], iwork[16], i;
  double tol = 1e-12, est[2], rwork[2 * MMAX + 16], err = 0.0, t = 0.7;
  double complex coef = -I * t, psi[NGLOBAL], v[NGLOBAL], hv[NGLOBAL], basis[NGLOBAL * MMAX + 1];

  for (i = 0; i < nloc; i++) psi[i] = 1.0 / sqrt((double)NGLOBAL);
  komega_expm_init(&ndim, &mmax, &itermax, &coef, &tol, psi, v, basis, rwork, iwork, status, est, comm_ptr);
  while (status[0] > 0) {
    matvec(v, hv);
    komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
  }
  check("expm: finished", status[1] == 0 && est[0] == 1.0, (double)status[1]);
  if (status[1] != 0) return;
  for (i = 0; i < nloc; i++)
    err = fmax(err, cabs(psi[i] - cexp(-I * t * diag[global_index[i]]) / sqrt((double)NGLOBAL)));
  err = max_all(err);
  check("expm: exp(-i t H) psi", err < 1e-11, err);
}

/* x(a, b, k) = <b_a|(z_k - H)^{-1}|b_b> for two right-hand sides at two shifts */
static void check_bbicg(void) {
  int ndim = nloc, nrhs = NRHS, nl = NRHS, nz = NZ, itermax = NGLOBAL / NRHS - 2, status[3], i, a, b, k;
  double threshold = 1e-10, err = 0.0, res[NZ]; /* reached before the space is used up */
  double complex z[NZ] = {0.1 + 2.0 * I, -0.4 + 3.0 * I}, x[NRHS * NRHS * NZ], r_l[NRHS * NRHS];
  double complex rhs[NGLOBAL * NRHS], v2[NGLOBAL * NRHS], v4[NGLOBAL * NRHS];
  double complex v12[NGLOBAL * NRHS], v14[NGLOBAL * NRHS], local, ref;
  double bglobal[NRHS][NGLOBAL];

  for (i = 0; i < NGLOBAL; i++) {
    bglobal[0][i] = 1.0;
    bglobal[1][i] = cos(2.3 * i);
  }
  for (b = 0; b < NRHS; b++)
    for (i = 0; i < nloc; i++) rhs[i + nloc * b] = v2[i + nloc * b] = v4[i + nloc * b] = bglobal[b][global_index[i]];
  komega_bbicg_init(&ndim, &nrhs, &nl, &nz, x, z, &itermax, &threshold, v2, v4, status, comm_ptr);
  check("bbicg: init", status[1] == 0, (double)status[1]);
  if (status[1] != 0) return;
  do {
    for (b = 0; b < NRHS; b++) {
      matvec(v2 + nloc * b, v12 + nloc * b);
      matvec(v4 + nloc * b, v14 + nloc * b); /* H is Hermitian */
    }
    for (b = 0; b < NRHS; b++)
      for (a = 0; a < NRHS; a++) {
        local = 0.0;
        for (i = 0; i < nloc; i++) local += conj(rhs[i + nloc * a]) * v2[i + nloc * b];
        r_l[a + NRHS * b] = sum_all(local);
      }
    komega_bbicg_update(v12, v2, v14, v4, x, r_l, status);
  } while (status[0] > 0);
  check("bbicg: converged", status[1] == 0, (double)status[1]);
  if (status[1] == 0) {
    komega_bbicg_getresidual(res);
    check("bbicg: residuals", res[0] <= threshold && res[1] <= threshold, fmax(res[0], res[1]));
  }
  komega_bbicg_finalize();
  if (status[1] != 0) return;
  for (k = 0; k < NZ; k++)
    for (b = 0; b < NRHS; b++)
      for (a = 0; a < NRHS; a++) {
        ref = 0.0;
        for (i = 0; i < NGLOBAL; i++) ref += bglobal[a][i] * bglobal[b][i] / (z[k] - diag[i]);
        err = fmax(err, cabs(x[a + NRHS * (b + NRHS * k)] - ref));
      }
  check("bbicg: projected solutions", err < 1e-9, err);
}

int main(int argc, char **argv) {
  int i, nprocs = 1;
#ifdef MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  fcomm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  comm_ptr = &fcomm;
#else
  (void)argc;
  (void)argv;
#endif
  for (i = 0; i < NGLOBAL; i++) {
    diag[i] = -0.9 + 1.8 * i / (NGLOBAL - 1.0) + 0.02 * sin(1.7 * i);
    if (i % nprocs == myrank) global_index[nloc++] = i;
  }
  check_kpm();
  check_kpm_green();
  check_expm();
  check_expm_wrap();
  check_bbicg();
  if (myrank == 0) printf("komega_new_solvers_check: %s\n", nfail == 0 ? "all checks passed" : "FAILED");
#ifdef MPI
  MPI_Finalize();
#endif
  return nfail == 0 ? 0 : 1;
}
