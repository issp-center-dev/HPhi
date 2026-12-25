/* HPhi  -  Quantum Lattice Model Simulator */
/* Copyright (C) 2015 Takahiro Misawa, Kazuyoshi Yoshimi, Mitsuaki Kawamura, Youhei Yamaji, Synge Todo, Naoki Kawashima */

/* This program is free software: you can redistribute it and/or modify */
/* it under the terms of the GNU General Public License as published by */
/* the Free Software Foundation, either version 3 of the License, or */
/* (at your option) any later version. */

/* This program is distributed in the hope that it will be useful, */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the */
/* GNU General Public License for more details. */

/* You should have received a copy of the GNU General Public License */
/* along with this program.  If not, see <http://www.gnu.org/licenses/>. */
/**@file
@brief Real-time evolution by the Krylov subspace method.

Each time step @f$|\psi(t+dt)\rangle = e^{-i H dt}|\psi(t)\rangle@f$ of the
time-evolution mode is computed in the Krylov subspace of @f$H@f$ and
@f$|\psi(t)\rangle@f$ with the routines komega_expm_init() and
komega_expm_update() of the bundled Komega library, instead of by the Taylor
expansion of MultiplyForTEM(). It is selected by TEKrylovDim > 0 in ModPara.
The Hamiltonian of a step, the times and everything else of the
time-evolution mode are those of the Taylor propagator.
*/
#include "Common.h"
#include "mltply.h"
#include "Multiply.h"
#include "TEKrylov.h"
#include "wrapperMPI.h"
#include "komega/komega.h"
#include <limits.h>
#include <math.h>
#include <stdint.h>
#ifdef MPI
#include <mpi.h>
#endif

/** Orthonormal basis of the Krylov subspace: TEKrylovDim vectors of the local dimension.*/
static double complex *krylov_basis = NULL;
/** State of the library (2 * TEKrylovDim + 16 numbers).*/
static double *krylov_rwork = NULL;
static int krylov_mmax = 0;    /**< TEKrylovDim */
static int krylov_itermax = 0; /**< largest number of products in one time step */
/* What was done: in the last time step and in all of them. */
static long int last_nprod = 0;
static int last_nsub = 0;
static double last_err = 0.0;
static long int total_nprod = 0, total_nsub = 0, total_nstep = 0;
static double max_err = 0.0;

/// \brief Make n integers the same on all the processes: those of the first one.
///
/// The status of the library comes from reductions and is the same on all the
/// processes; the decision to go on or to stop must not rely on it.
static void BcastRoot_i(int *val, int n)
{
#ifdef MPI
  if (MPI_Bcast(val, n, MPI_INT, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#else
  (void)val; (void)n;
#endif
}/*static void BcastRoot_i*/

/// \brief The same for n doubles.
static void BcastRoot_d(double *val, int n)
{
#ifdef MPI
  if (MPI_Bcast(val, n, MPI_DOUBLE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#else
  (void)val; (void)n;
#endif
}/*static void BcastRoot_d*/

/// \brief Krylov time evolution: check the sizes and allocate the work arrays.
///
/// All the processes decide together: a local dimension that does not fit,
/// or an allocation that fails, on one process stops all of them.
/// \param X [in] idim_max, TEKrylovDim, TEKrylovTol and TEKrylovMaxIter.
/// \retval 0 ready (or TEKrylovDim = 0: nothing to do).
/// \retval -1 failed (already reported).
int TEKrylovSetup(struct BindStruct *X)
{
  unsigned long int i_max = X->Check.idim_max;
  size_t n1, nbasis = 0;
  int failed, mmax = X->Def.iTEKrylovDim;
  int itermax;
  double gbyte;

  TEKrylovFree();
  if (mmax <= 0) return 0;
  /* (Also checked when the input is read; this routine does not rely on it.) */
  if (mmax < 2 || mmax > (INT_MAX - 16) / 2 ||
      !(X->Def.dTEKrylovTol > 0.0) || !isfinite(X->Def.dTEKrylovTol) || X->Def.iTEKrylovMaxIter < 0) {
    fprintf(stdoutMPI, "Error: invalid TEKrylovDim, TEKrylovTol or TEKrylovMaxIter.\n");
    return -1;
  }
  /* Komega takes the local dimension as a C int. */
  {
    unsigned long int largest = MaxMPI_li(i_max);
    /* (INT_MAX itself is excluded: the counters of the loops over the
       vector in the library would overflow at the end) */
    if (largest > (unsigned long int)(INT_MAX - 1)) {
      fprintf(stdoutMPI, "Error: the largest dimension per process (%lu) exceeds %d (INT_MAX - 1), "
                         "the limit of the Krylov time evolution. Use more MPI processes.\n", largest, INT_MAX - 1);
      return -1;
    }
  }
  /* (default 100 * TEKrylovDim, saturated: the product must not overflow) */
  if (X->Def.iTEKrylovMaxIter > 0) itermax = X->Def.iTEKrylovMaxIter;
  else itermax = mmax > INT_MAX / 100 ? INT_MAX : 100 * mmax;
  n1 = i_max > 0 ? (size_t)i_max : 1;
  failed = n1 > SIZE_MAX / sizeof(double complex) / (size_t)mmax;
  if (!failed) {
    nbasis = n1 * (size_t)mmax;
    krylov_basis = (double complex *)malloc(nbasis * sizeof(double complex));
    krylov_rwork = (double *)malloc((2 * (size_t)mmax + 16) * sizeof(double));
    failed = krylov_basis == NULL || krylov_rwork == NULL;
  }
  if (SumMPI_i(failed) != 0) {
    fprintf(stdoutMPI, "Error: cannot allocate the %d vectors of the Krylov subspace (TEKrylovDim). "
                       "Reduce TEKrylovDim.\n", mmax);
    TEKrylovFree();
    return -1;
  }
  krylov_mmax = mmax;
  krylov_itermax = itermax;
  last_nprod = 0; last_nsub = 0; last_err = 0.0;
  total_nprod = 0; total_nsub = 0; total_nstep = 0; max_err = 0.0;
  gbyte = SumMPI_d((double)nbasis * (double)sizeof(double complex)) / 1073741824.0;
  fprintf(stdoutMPI, "  Time evolution by the Krylov subspace method: TEKrylovDim = %d, TEKrylovTol = %.3e, "
                     "TEKrylovMaxIter = %d.\n", mmax, X->Def.dTEKrylovTol, krylov_itermax);
  fprintf(stdoutMPI, "  ExpandCoef is not used. Memory of the Krylov vectors: %.3e GB.\n\n", gbyte);
  return 0;
}/*int TEKrylovSetup*/

/// \brief One time step by the Krylov subspace method.
///
/// Make @f$|v_0\rangle = |\psi(t+dt)\rangle@f$ (normalized) from
/// @f$|v_1\rangle = |\psi(t)\rangle@f$ with the selected Hamiltonian, like
/// MultiplyForTEM(): v1 and v2 are work space, and global_norm is the norm
/// before the normalization.
/// \param X [in] idim_max and TimeSlice.
/// \retval 0 normally finished.
/// \retval -1 failed on all the processes (already reported).
int TEKrylovStep(struct BindStruct *X)
{
  long int i, i_max;
  int status[3] = {0, 0, 0}, iwork[16], ndim, *pcomm = NULL;
#ifdef MPI
  int comm = 0;
#endif
  double est[2] = {0.0, 0.0}, tol, dt = 0.0, norm;
  double complex coef, dnorm = 0.0;
  int invalid = X == NULL || v0 == NULL || v1 == NULL || v2 == NULL ||
                krylov_basis == NULL || krylov_rwork == NULL;

  if (!invalid) {
    dt = X->Def.Param.TimeSlice;
    invalid = !isfinite(dt) || dt < 0 || X->Check.idim_max > (unsigned long int)(INT_MAX - 1);
  }
  if (SumMPI_i(invalid) != 0) {
    fprintf(stdoutMPI, "Error: invalid TE step storage or time step, or a dimension per process above %d "
                       "(INT_MAX - 1) (Krylov subspace method).\n", INT_MAX - 1);
    return -1;
  }
  last_nprod = 0; last_nsub = 0; last_err = 0.0;
  /* Nothing to propagate: the copy and the normalization of the Taylor path. */
  if (dt == 0.0) return MultiplyForTEM(X);

  i_max = (long int)X->Check.idim_max;
  ndim = (int)i_max;
  tol = X->Def.dTEKrylovTol;
  coef = -I * dt;
#ifdef MPI
  comm = (int)MPI_Comm_c2f(MPI_COMM_WORLD);
  pcomm = &comm;
#endif
  /* v0 holds the state and receives the result; v1 is the vector to be
     multiplied by H and v2 the product. */
#pragma omp parallel for default(none) private(i) shared(v0, v1) firstprivate(i_max)
  for (i = 1; i <= i_max; i++) v0[i] = v1[i];
  komega_expm_init(&ndim, &krylov_mmax, &krylov_itermax, &coef, &tol, &v0[1], &v1[1],
                   krylov_basis, krylov_rwork, iwork, status, est, pcomm);
  BcastRoot_i(status, 3);
  while (status[0] > 0) {
#pragma omp parallel for default(none) private(i) shared(v2) firstprivate(i_max)
    for (i = 1; i <= i_max; i++) v2[i] = 0.0;
    if (SumMPI_i(mltply(X, v2, v1) != 0) != 0) return -1;
    komega_expm_update(&v2[1], &v1[1], &v0[1], krylov_basis, krylov_rwork, iwork, status, est);
    BcastRoot_i(status, 3);
  }
  BcastRoot_d(est, 2);
  last_nprod = -(long int)status[0];
  last_nsub = status[2];
  last_err = est[1];
  if (status[1] != 0) {
    switch (status[1]) {
    case 1:
      fprintf(stdoutMPI, "Error: Krylov time evolution: %d products with the Hamiltonian (TEKrylovMaxIter) "
                         "covered only the part %.3e of the time step. Reduce the time step, or increase "
                         "TEKrylovMaxIter, TEKrylovDim or TEKrylovTol.\n", krylov_itermax, est[0]);
      break;
    case 3:
      fprintf(stdoutMPI, "Error: Krylov time evolution: no part of the time step can be done within "
                         "TEKrylovTol = %.3e in TEKrylovDim = %d dimensions. Reduce the time step, or "
                         "increase TEKrylovDim or TEKrylovTol.\n", tol, krylov_mmax);
      break;
    case 4:
      fprintf(stdoutMPI, "Error: Krylov time evolution: the Hamiltonian of this time step is not Hermitian.\n");
      break;
    case 5:
      fprintf(stdoutMPI, "Error: Krylov time evolution: NaN or Inf appeared in the state or in the "
                         "product with the Hamiltonian.\n");
      break;
    case 6:
      fprintf(stdoutMPI, "Error: Krylov time evolution: LAPACK failed in the Krylov subspace.\n");
      break;
    default:
      fprintf(stdoutMPI, "Error: Krylov time evolution: komega_expm stopped with status %d "
                         "(invalid argument or work array).\n", status[1]);
      break;
    }
    return -1;
  }
  total_nprod += last_nprod;
  total_nsub += last_nsub;
  total_nstep++;
  if (last_err > max_err) max_err = last_err;

  dnorm = 0.0;
#pragma omp parallel for default(none) reduction(+: dnorm) private(i) shared(v0) firstprivate(i_max)
  for (i = 1; i <= i_max; i++) {
    dnorm += conj(v0[i]) * v0[i];
  }
  dnorm = SumMPI_dc(dnorm);
  if (!isfinite(creal(dnorm)) || !isfinite(cimag(dnorm)) || creal(dnorm) <= 0) {
    fprintf(stdoutMPI, "Error: TE step has zero or non-finite global norm.\n");
    return -1;
  }
  norm = sqrt(creal(dnorm));
  global_norm = norm;
#pragma omp parallel for default(none) private(i) shared(v0) firstprivate(i_max, norm)
  for (i = 1; i <= i_max; i++) {
    v0[i] = v0[i] / norm;
  }
  return 0;
}/*int TEKrylovStep*/

/// \brief What the last call of TEKrylovStep() did (the same on all the processes).
/// \param nprod [out] number of products with the Hamiltonian
/// \param nsub [out] number of sub-steps
/// \param err [out] sum of the error estimates of the sub-steps
void TEKrylovLastStep(long int *nprod, int *nsub, double *err)
{
  *nprod = last_nprod;
  *nsub = last_nsub;
  *err = last_err;
}/*void TEKrylovLastStep*/

/// \brief Print the totals of this run.
void TEKrylovSummary(void)
{
  if (krylov_mmax <= 0) return;
  fprintf(stdoutMPI, "  Krylov subspace method: %ld time steps, %ld products with the Hamiltonian "
                     "(%.2f per step), %ld sub-steps, largest error estimate of a step %.3e.\n\n",
          total_nstep, total_nprod, total_nstep > 0 ? (double)total_nprod / (double)total_nstep : 0.0,
          total_nsub, max_err);
}/*void TEKrylovSummary*/

/// \brief Release the work arrays.
void TEKrylovFree(void)
{
  free(krylov_basis);
  free(krylov_rwork);
  krylov_basis = NULL;
  krylov_rwork = NULL;
  krylov_mmax = 0;
  krylov_itermax = 0;
}/*void TEKrylovFree*/
