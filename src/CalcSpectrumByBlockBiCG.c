/* HPhi  -  Quantum Lattice Model Simulator */
/* Copyright (C) 2015 The University of Tokyo */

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
@brief Dynamical Green's functions of several operators at once, with the
shifted block BiCG method of the @f$K\omega@f$ library (ModPara keyword
SpectrumBlock).

The kets @f$A_a|\phi\rangle@f$ of the operator sets of one eigenstate are the
right-hand sides of one block solve. What the one-by-one path (one shifted
BiCG solve per operator set) writes is reproduced: the same quantities with
the same stopping criterion, in the same files.
*/
#include "Common.h"
#include "CalcSpectrum.h"
#include "CalcSpectrumByBiCG.h"
#include "CalcSpectrumByBlockBiCG.h"
#include "CalcTime.h"
#include "diagonalcalc.h"
#include "FileIO.h"
#include "log.h"
#include "wrapperMPI.h"
#include "komega/komega.h"
#include "mltply.h"
#include <limits.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifdef MPI
#include <mpi.h>
#endif

/** A ket whose norm is below this value is a zero vector (the value of the one-by-one path). */
#define BLOCK_ZERO_NORM 1e-15
/** A ket is taken as a linear combination of the kets before it when its distance to their
    span is not larger than this value times its norm. The distance comes from the Gram
    matrix, whose rounding errors allow nothing below about 1e-8. */
#define BLOCK_DEPENDENCE_TOL 1e-6

/**
@brief Give the integers of the first process to all the processes.

Every decision of this file which is taken from floating-point numbers (which kets form the
block, the threshold, the end of the iteration) is taken on the first process and distributed
with these two functions: the processes must branch in the same way, and the same arithmetic
is not assumed to give the same bits on all of them.
*/
static void BcastInts(int n, int *v)
{
#ifdef MPI
  if (MPI_Bcast(v, n, MPI_INT, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#else
  (void)n; (void)v;
#endif
}/*static void BcastInts*/

/** @brief Give a real number of the first process to all the processes. @return this number */
static double BcastDouble(double v)
{
#ifdef MPI
  if (MPI_Bcast(&v, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#endif
  return v;
}/*static double BcastDouble*/

/**
@brief Check the combination of SpectrumBlock with the other inputs.
@retval TRUE the keyword is not used, or the combination is supported.
@retval FALSE otherwise (the reason has been printed).
*/
int SetupSpectrumBlock(const struct DefineList *X)
{
  if (X->iSpectrumBlock == 0) return TRUE;
  if (X->iCalcType != CG) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 requires the shifted BiCG solver (CalcType=CG).\n");
    return FALSE;
  }
  if (X->iFlgCalcSpec != RECALC_NOT) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 requires CalcSpec = \"Normal\": the block solver "
                       "has no restart and no recalculation from saved coefficients.\n");
    return FALSE;
  }
  if (X->iSSNumQuad != 0) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 cannot be used with the Sakurai-Sugiura method (SSNumQuad).\n");
    return FALSE;
  }
  if (X->iKPMNumMoment != 0) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 cannot be used with the kernel polynomial method "
                       "(KPMNumMoment): it has no linear equations to solve.\n");
    return FALSE;
  }
  if (X->iSpectrumLoopExct <= 0 || X->iSpectrumNumOp < 2) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 requires SpectrumLoopExct > 0 and SpectrumNumOp > 1: "
                       "the block is made of the operator sets of SpectrumNumOp "
                       "(got SpectrumLoopExct = %d, SpectrumNumOp = %d).\n",
            X->iSpectrumLoopExct, X->iSpectrumNumOp);
    return FALSE;
  }
  if (X->dSpectrumProjectWindow > 0.0) {
    fprintf(stdoutMPI, "Error: SpectrumBlock = 1 cannot be used with SpectrumProjectWindow > 0.\n");
    return FALSE;
  }
  return TRUE;
}/*int SetupSpectrumBlock*/

/**
@brief Which kets can form a block: classify them from their Gram matrix.

The kets are taken in their order. A ket of zero norm is marked 0; a ket which is, within
BLOCK_DEPENDENCE_TOL, a linear combination of the kets accepted before it is marked 2; the
others are accepted (1). The Cholesky factor of the normalized Gram matrix of the accepted
kets is built row by row; the square of the distance of a ket to their span is the Schur
complement.
@return the number of the accepted kets
*/
static int ClassifyKets(
  int nKet,
  const double complex *gram,//!<[in] [nKet*nKet] gram[a + nKet*b] = <ket_a|ket_b>
  int *kind,//!<[out] [nKet] 0 zero, 1 accepted, 2 dependent
  double complex *chol,//!<[work] [nKet*nKet]
  int *acc//!<[out] [nKet] the accepted kets
)
{
  int a, i, j, k, nAcc = 0;
  for (a = 0; a < nKet; a++) {
    double na = sqrt(fabs(creal(gram[a + nKet * a])));
    double s = 1.0;
    if (!(na >= BLOCK_ZERO_NORM)) {
      /* (also a norm which is not a number: the one-by-one solver reports it) */
      kind[a] = (na < BLOCK_ZERO_NORM) ? 0 : 2;
      continue;
    }
    /* y = L^{-1} c, c_i = <acc_i|ket_a> / (|acc_i| |ket_a|) */
    for (i = 0; i < nAcc; i++) {
      double ni = sqrt(fabs(creal(gram[acc[i] + nKet * acc[i]])));
      double complex y = gram[acc[i] + nKet * a] / (ni * na);
      for (k = 0; k < i; k++) y -= chol[i + nKet * k] * chol[nAcc + nKet * k];
      y /= chol[i + nKet * i];
      chol[nAcc + nKet * i] = y;
      s -= creal(y) * creal(y) + cimag(y) * cimag(y);
    }
    /* row nAcc of L is conj(y): L L^dagger = C. Stored conjugated at once. */
    if (!(s > BLOCK_DEPENDENCE_TOL * BLOCK_DEPENDENCE_TOL)) {
      kind[a] = 2;
      continue;
    }
    for (j = 0; j < nAcc; j++) chol[nAcc + nKet * j] = conj(chol[nAcc + nKet * j]);
    chol[nAcc + nKet * nAcc] = sqrt(s);
    kind[a] = 1;
    acc[nAcc] = a;
    nAcc++;
  }
  return nAcc;
}/*static int ClassifyKets*/

/**
@brief Append the record of one eigenstate to SpectrumBlock.dat (first call: new file).
Only the first process writes; its result is taken by all the processes.
*/
static int OutputBlockLog(
  struct EDMainCalStruct *X, int idx, int nKet, int nBlock, int nSingle, int nZero,
  int iter, int blockStatus, unsigned long int nProdBlock, unsigned long int nProdSingle,
  double residual)
{
  char sdt[D_FileNameMax];
  FILE *fp = NULL;
  int ok = TRUE;
  if (snprintf(sdt, sizeof(sdt), cFileNameSpectrumBlock, X->Bind.Def.CDataFileHead) >= (int)sizeof(sdt)) {
    fprintf(stdoutMPI, "Error: the name of the SpectrumBlock file is too long.\n");
    return FALSE;
  }
  if (childfopenMPI(sdt, idx == 0 ? "w" : "a", &fp) != 0) ok = FALSE;
  if (fp != NULL) {
    if (idx == 0)
      fprintf(fp, "# Shifted block BiCG (SpectrumBlock = 1), one line for each eigenstate.\n"
                  "# threshold (Frobenius norm of the residual block) = %.17e\n"
                  "# idx  n_op  n_block  n_single  n_zero  iteration  status  "
                  "products_block  products_single  residual_block\n", eps_Lanczos);
    fprintf(fp, "%5d %5d %5d %5d %5d %9d %6d %14lu %14lu %25.15e\n",
            idx, nKet, nBlock, nSingle, nZero, iter, blockStatus, nProdBlock, nProdSingle, residual);
    if (ferror(fp)) ok = FALSE;
    if (fclose(fp) != 0) ok = FALSE;
  }
  ok = BcastMPI_i(0, ok);
  if (ok != TRUE) fprintf(stdoutMPI, "Error: cannot write %s.\n", sdt);
  return ok;
}/*static int OutputBlockLog*/

/**
@brief @f$G_{ba}(z) = \langle B_b\phi|(z-H)^{-1}|A_a\phi\rangle@f$ of one eigenstate for all the
operator sets a, by one shifted block BiCG solve.

Without bra sets (nBra <= 1) the diagonal elements @f$\langle A_a\phi|(z-H)^{-1}|A_a\phi\rangle@f$
are computed, as the one-by-one path does.

Kets which cannot be in the block are treated apart: a ket of zero norm has a zero spectrum, and
a ket which is a linear combination of the kets before it is solved alone by the shifted BiCG
method. When the block solve does not end with convergence (a block became linearly dependent,
a breakdown, the limit of the iterations), every ket of the block is solved alone, so that the
result, or the error, is that of the one-by-one path.

The block solve stops when the Frobenius norm of the residual block is not larger than
eps_Lanczos at all the frequencies; the 2-norm of the residual of every ket is then not larger
than eps_Lanczos, which is the criterion of the one-by-one path.

@retval TRUE success
@retval FALSE failure (the reason has been printed)
*/
int CalcSpectrumByBlockBiCG(
  struct EDMainCalStruct *X,//!<[inout]
  double complex *v1Org,//!<[in] The eigenvector
  double complex OmegaOrg,//!<[in] The shift of the frequencies of this eigenstate
  int idx,//!<[in] The index of the eigenstate (for the record)
  int Nomega,//!<[in] Number of frequencies
  double complex *dcomega,//!<[out] [Nomega] Frequencies
  int nKet,//!<[in] Number of ket operator sets
  unsigned int *ket_N,//!<[in] [nKet]
  int ***ket_ops,//!<[in] [nKet]
  double complex **ket_para,//!<[in] [nKet]
  int nBra,//!<[in] Number of bra operator sets (<= 1: the kets themselves, diagonal elements)
  unsigned int *bra_N,//!<[in] [nBra]
  int ***bra_ops,//!<[in] [nBra]
  double complex **bra_para,//!<[in] [nBra]
  int isPair,//!<[in] Pair excitations instead of single ones
  double complex *spec//!<[out] [nKet*nOut*Nomega], nOut = max(nBra, 1): spec[(a*Nomega + i)*nOut + b]
)
{
  const unsigned long int ndim = X->Bind.Check.idim_max;
  const int nOut = (nBra > 1) ? nBra : 1;
  unsigned long int i, largest;
  int a, b, j, iomega, iret = TRUE, failed;
  int nAcc = 0, nSingle = 0, nZero = 0, blockDone = FALSE, blockStatus = -1, iter = 0;
  unsigned long int nProdBlock = 0, nProdSingle = 0;
  double residual = 0.0;
  double complex OmegaMax, OmegaMin;
  double complex *ketBuf = NULL, **braVecs = NULL, *gram = NULL, *chol = NULL;
  double complex *vBuf = NULL, *wBuf = NULL, *hvBuf = NULL, *hwBuf = NULL, *x = NULL, *r_l = NULL;
  double *res = NULL;
  int *kind = NULL, *acc = NULL;

  /* The frequency grid of this eigenstate (same as the one-by-one path). */
  X->Bind.Def.dcOmegaOrg = OmegaOrg;
  OmegaMax = X->Bind.Def.dcOmegaMax + X->Bind.Def.dcOmegaOrg;
  OmegaMin = X->Bind.Def.dcOmegaMin + X->Bind.Def.dcOmegaOrg;
  for (iomega = 0; iomega < Nomega; iomega++)
    dcomega[iomega] = (OmegaMax - OmegaMin) / Nomega * iomega + OmegaMin;
  fprintf(stdoutMPI, "\nFrequency range:\n");
  fprintf(stdoutMPI, "  Omega Max. : %15.5e %15.5e\n", creal(OmegaMax), cimag(OmegaMax));
  fprintf(stdoutMPI, "  Omega Min. : %15.5e %15.5e\n", creal(OmegaMin), cimag(OmegaMin));
  fprintf(stdoutMPI, "  Num. of Omega : %d\n", Nomega);

  /* The library takes the local dimension as an int and counts up to it + 1 in its loops. The
     decision is taken from the largest local dimension so that all the processes agree. */
  largest = MaxMPI_li(ndim);
  if (largest > (unsigned long int)(INT_MAX - 1)) {
    fprintf(stdoutMPI, "Error: the largest dimension per process (%lu) exceeds %d, the limit of "
                       "the shifted block BiCG solver. Use more MPI processes.\n", largest, INT_MAX - 1);
    return FALSE;
  }

  /* The kets as one block (column a at ketBuf[1 + a*ndim]; one element in front so that
     ketBuf + a*ndim is the column as a vector counted from 1). */
  ketBuf = (double complex *)malloc((1 + (size_t)ndim * nKet) * sizeof(double complex));
  gram = (double complex *)malloc((size_t)nKet * nKet * sizeof(double complex));
  chol = (double complex *)malloc((size_t)nKet * nKet * sizeof(double complex));
  kind = (int *)malloc((size_t)nKet * sizeof(int));
  acc = (int *)malloc((size_t)nKet * sizeof(int));
  failed = (ketBuf == NULL || gram == NULL || chol == NULL || kind == NULL || acc == NULL);
  if (nBra > 1) {
    braVecs = (double complex **)malloc((size_t)nBra * sizeof(double complex *));
    if (braVecs == NULL) failed = TRUE;
    else {
      for (b = 0; b < nBra; b++) braVecs[b] = NULL;
      for (b = 0; b < nBra; b++) {
        braVecs[b] = (double complex *)malloc((ndim + 1) * sizeof(double complex));
        if (braVecs[b] == NULL) { failed = TRUE; break; }
      }
    }
  }
  if (SumMPI_i(failed) != 0) {
    fprintf(stdoutMPI, "Error: out of memory for the kets of the block (SpectrumNumOp = %d).\n", nKet);
    iret = FALSE;
    goto cleanup;
  }

  TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_CalcExcitedStateStart, "a");
  for (a = 0; a < nKet; a++) {
    ExcitationOperatorSet set = {0, NULL, NULL, 0, NULL, NULL};
    if (isPair) { set.NPair = ket_N[a]; set.Pair = ket_ops[a]; set.ParaPair = ket_para[a]; }
    else { set.NSingle = ket_N[a]; set.Single = ket_ops[a]; set.ParaSingle = ket_para[a]; }
    for (i = 0; i <= ndim; i++) v0[i] = 0;
    if (GetExcitedState(&(X->Bind), &set, v0, v1Org) != TRUE) {
      fprintf(stderr, "Error: failed to build the ket excited state of operator set %d.\n", a);
      exitMPI(-1);
    }
    if (ndim > 0) memcpy(&ketBuf[1 + (size_t)ndim * a], &v0[1], ndim * sizeof(double complex));
  }
  for (b = 0; b < nBra && nBra > 1; b++) {
    ExcitationOperatorSet set = {0, NULL, NULL, 0, NULL, NULL};
    if (isPair) { set.NPair = bra_N[b]; set.Pair = bra_ops[b]; set.ParaPair = bra_para[b]; }
    else { set.NSingle = bra_N[b]; set.Single = bra_ops[b]; set.ParaSingle = bra_para[b]; }
    for (i = 0; i <= ndim; i++) braVecs[b][i] = 0;
    if (GetExcitedState(&(X->Bind), &set, braVecs[b], v1Org) != TRUE) {
      fprintf(stderr, "Error: failed to build bra excited state %d.\n", b);
      exitMPI(-1);
    }
    if (NormMPI_dc(ndim, braVecs[b]) < BLOCK_ZERO_NORM)
      fprintf(stderr, "Warning: Norm of bra excited vector %d is 0; its spectrum will be zero.\n", b);
  }
  TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_CalcExcitedStateEnd, "a");

  /* Gram matrix of the kets (reduced over the processes: the same on all of them). */
  for (a = 0; a < nKet; a++) {
    for (b = a; b < nKet; b++) {
      gram[a + nKet * b] = VecProdMPI(ndim, ketBuf + (size_t)ndim * a, ketBuf + (size_t)ndim * b);
      gram[b + nKet * a] = conj(gram[a + nKet * b]);
    }
  }
  /* The classification compares rounded numbers with thresholds: the first process decides. */
  for (a = 0; a < nKet; a++) { kind[a] = 0; acc[a] = 0; }
  if (myrank == 0) nAcc = ClassifyKets(nKet, gram, kind, chol, acc);
  BcastInts(1, &nAcc);
  BcastInts(nKet, kind);
  BcastInts(nKet, acc);
  for (a = 0; a < nKet; a++) {
    if (kind[a] == 0) {
      nZero++;
      fprintf(stdoutMPI, "  Block BiCG: the ket of operator set %d has zero norm; its spectrum is zero.\n", a);
      fprintf(stderr, "Warning: Norm of an excited vector becomes 0.\n");
    }
    else if (kind[a] == 2) {
      fprintf(stdoutMPI, "  Block BiCG: the ket of operator set %d is a linear combination of the kets "
                         "before it (relative distance <= %.1e); it is solved alone.\n",
              a, BLOCK_DEPENDENCE_TOL);
    }
  }
  if (nAcc < 2) {
    /* nothing to gain from a block of one ket */
    fprintf(stdoutMPI, "  Block BiCG: %d linearly independent ket(s) out of %d; no block is formed.\n",
            nAcc, nKet);
    for (a = 0; a < nKet; a++) if (kind[a] == 1) kind[a] = 2;
    nAcc = 0;
  }
  for (i = 0; i < (unsigned long int)nKet * nOut * Nomega; i++) spec[i] = 0;

  if (diagonalcalc(&X->Bind) != 0) exitMPI(-1);

  if (nAcc >= 2) {
    const int nl = (nBra > 1) ? nBra : nAcc;
    int ndim_i = (int)ndim, nrhs = nAcc, nl_i = nl, nz = Nomega, itermax = (int)X->Bind.Def.Lanczos_max;
    int status[3] = {0, 0, 0};
    int *pcomm = NULL, testFailIter = 0;
    double bnorm2 = 0.0, bnorm, threshold;
#ifdef MPI
    int comm = MPI_Comm_c2f(MPI_COMM_WORLD);
    pcomm = &comm;
#endif
    {
      /* Test of the fallback path, which a well-posed input does not reach: the block solve is
         given up after this number of iterations. Read by the first process only. */
      const char *env = getenv("HPHI_BLOCK_TEST_FAIL_ITER");
      testFailIter = BcastMPI_i(0, (myrank == 0 && env != NULL) ? atoi(env) : 0);
    }
    for (j = 0; j < nAcc; j++) bnorm2 += creal(gram[acc[j] + nKet * acc[j]]);
    /* The library compares |R|_F / |B|_F with its threshold: |R|_F <= eps_Lanczos.
       (The library refuses a threshold which differs between the processes.) */
    bnorm = BcastDouble(sqrt(bnorm2));
    threshold = BcastDouble(eps_Lanczos / bnorm);

    vBuf = (double complex *)malloc((1 + (size_t)ndim * nAcc) * sizeof(double complex));
    wBuf = (double complex *)malloc((1 + (size_t)ndim * nAcc) * sizeof(double complex));
    hvBuf = (double complex *)malloc((1 + (size_t)ndim * nAcc) * sizeof(double complex));
    hwBuf = (double complex *)malloc((1 + (size_t)ndim * nAcc) * sizeof(double complex));
    x = (double complex *)malloc((size_t)nl * nAcc * Nomega * sizeof(double complex));
    r_l = (double complex *)malloc((size_t)nl * nAcc * sizeof(double complex));
    res = (double *)malloc((size_t)Nomega * sizeof(double));
    failed = (vBuf == NULL || wBuf == NULL || hvBuf == NULL || hwBuf == NULL
              || x == NULL || r_l == NULL || res == NULL);
    if (SumMPI_i(failed) != 0) {
      fprintf(stdoutMPI, "Error: out of memory for the block of %d vectors of the shifted block BiCG solver.\n", nAcc);
      iret = FALSE;
      goto cleanup;
    }
    for (j = 0; j < nAcc && ndim > 0; j++) {
      memcpy(&vBuf[1 + (size_t)ndim * j], &ketBuf[1 + (size_t)ndim * acc[j]], ndim * sizeof(double complex));
      memcpy(&wBuf[1 + (size_t)ndim * j], &ketBuf[1 + (size_t)ndim * acc[j]], ndim * sizeof(double complex));
    }

    fprintf(stdoutMPI, "#####  Spectrum calculation with block BiCG  #####\n\n");
    fprintf(stdoutMPI, "  Block of %d right-hand sides (operator sets", nAcc);
    for (j = 0; j < nAcc; j++) fprintf(stdoutMPI, " %d", acc[j]);
    fprintf(stdoutMPI, "), %d projections.\n", nl);
    StartTimer(6200);
    komega_bbicg_init(&ndim_i, &nrhs, &nl_i, &nz, x, dcomega, &itermax, &threshold,
                      &vBuf[1], &wBuf[1], status, pcomm);
    BcastInts(3, status);
    blockStatus = status[1];
    if (status[1] == 0) {
      fprintf(stdoutMPI, "\n  Iteration     Status    Shift     Residual-Frobenius-Norm\n");
      for (;;) {
        double rmax = NAN;
        for (j = 0; j < nAcc; j++) {
          /* H V_k and H^dagger W_k, column by column, through vectors counted from 1 */
          for (i = 1; i <= ndim; i++) { v1[i] = vBuf[(size_t)ndim * j + i]; vg[i] = 0; }
          failed = (mltply(&X->Bind, vg, v1) != 0);
          if (ndim > 0) memcpy(&hvBuf[1 + (size_t)ndim * j], &vg[1], ndim * sizeof(double complex));
          for (i = 1; i <= ndim; i++) { v1[i] = wBuf[(size_t)ndim * j + i]; vg[i] = 0; }
          failed = failed || (mltply(&X->Bind, vg, v1) != 0);
          if (ndim > 0) memcpy(&hwBuf[1 + (size_t)ndim * j], &vg[1], ndim * sizeof(double complex));
          if (SumMPI_i(failed) != 0) {
            fprintf(stdoutMPI, "Error: the product with the Hamiltonian failed in the block BiCG solver.\n");
            komega_bbicg_finalize();
            StopTimer(6200);
            iret = FALSE;
            goto cleanup;
          }
          nProdBlock += 2;
          for (a = 0; a < nl; a++)
            r_l[a + nl * j] = VecProdMPI(ndim,
              (nBra > 1) ? braVecs[a] : ketBuf + (size_t)ndim * acc[a], vBuf + (size_t)ndim * j);
        }
        komega_bbicg_update(&hvBuf[1], &vBuf[1], &hwBuf[1], &wBuf[1], x, r_l, status);
        /* (the library reduces its decisions; the status of the first process is taken anyway) */
        BcastInts(3, status);
        iter = abs(status[0]);
        blockStatus = status[1];
        if (status[1] < 2) {
          komega_bbicg_getresidual(res);
          rmax = 0.0;
          for (iomega = 0; iomega < Nomega; iomega++) {
            if (!(res[iomega] <= rmax)) rmax = res[iomega];
          }
          rmax *= bnorm;
          residual = rmax;
        }
        fprintf(stdoutMPI, "  %9d  %9d %8d %25.15e\n", iter, status[1], status[2], rmax);
        if (status[0] < 0 || status[1] != 0) break;
        if (testFailIter > 0 && iter >= testFailIter) {
          /* (test of the fallback: as if the block had become linearly dependent) */
          fprintf(stdoutMPI, "  Block BiCG: HPHI_BLOCK_TEST_FAIL_ITER = %d, the block solve is given up.\n",
                  testFailIter);
          status[0] = -iter; status[1] = 6;
          blockStatus = 6;
          break;
        }
      }
    }
    komega_bbicg_finalize();
    StopTimer(6200);
    blockDone = BcastMPI_i(0, (status[0] < 0 && status[1] == 0 && isfinite(residual)) ? TRUE : FALSE);
    if (blockDone == TRUE) {
      fprintf(stdoutMPI, "\n  Block BiCG: converged in %d iterations (%lu products with the Hamiltonian); "
                         "Frobenius norm of the residual block <= %.3e.\n\n", iter, nProdBlock, residual);
      for (j = 0; j < nAcc; j++) {
        double complex *out = spec + (size_t)acc[j] * nOut * Nomega;
        for (iomega = 0; iomega < Nomega; iomega++) {
          if (nBra > 1)
            for (b = 0; b < nBra; b++) out[(size_t)iomega * nOut + b] = x[b + (size_t)nl * (j + (size_t)nAcc * iomega)];
          else
            out[iomega] = x[j + (size_t)nl * (j + (size_t)nAcc * iomega)];
        }
      }
    }
    else {
      const char *reason =
        status[1] == 1 ? "the limit of the iterations (Lanczos_max) was reached" :
        status[1] == 2 ? "the solution does not exist at this step for a frequency" :
        status[1] == 4 ? "breakdown (the blocks became orthogonal to the shadow blocks)" :
        status[1] == 5 ? "a number which is not finite appeared" :
        status[1] == 6 ? "a block became linearly dependent" :
        status[1] == 7 ? "the solver could not be initialized" : "the iteration stopped";
      fprintf(stdoutMPI, "\n  Block BiCG: not converged, status %d at iteration %d: %s.\n"
                         "  Block BiCG: fallback, the %d kets of the block are solved one by one.\n\n",
              status[1], iter, reason, nAcc);
      residual = NAN;
      for (j = 0; j < nAcc; j++) kind[acc[j]] = 2;
    }
    /* the block is not needed by the one-by-one solves */
    free(vBuf); free(wBuf); free(hvBuf); free(hwBuf); free(x); free(r_l); free(res);
    vBuf = wBuf = hvBuf = hwBuf = x = r_l = NULL; res = NULL;
  }

  /* The kets which are not in a converged block: one shifted BiCG solve each. */
  for (a = 0; a < nKet && iret == TRUE; a++) {
    double complex *braOne[1] = { v0 };
    unsigned long int before = GetBiCGProductCount();
    if (kind[a] != 2) continue;
    nSingle++;
    fprintf(stdoutMPI, "  Block BiCG: operator set %d by the shifted BiCG method.\n", a);
    for (i = 1; i <= ndim; i++) v0[i] = ketBuf[(size_t)ndim * a + i];
    StartTimer(6200);
    iret = CalcSpectrumByBiCG(X, v0, (nBra > 1) ? braVecs : braOne, nOut, v1, vg, Nomega,
                              spec + (size_t)a * nOut * Nomega, dcomega);
    StopTimer(6200);
    nProdSingle += GetBiCGProductCount() - before;
  }

  if (iret == TRUE)
    fprintf(stdoutMPI, "  Block BiCG summary: eigenstate %d, %d operator sets: %d in the block, %d one by one, "
                       "%d zero; products with the Hamiltonian: %lu (block) + %lu (one by one).\n",
            idx, nKet, blockDone ? nAcc : 0, nSingle, nZero, nProdBlock, nProdSingle);
  /* The record is written also when a one-by-one solve failed (it then says what the block did). */
  if (OutputBlockLog(X, idx, nKet, blockDone ? nAcc : 0, nSingle, nZero, iter, blockStatus,
                     nProdBlock, nProdSingle, residual) != TRUE) iret = FALSE;

cleanup:
  free(vBuf); free(wBuf); free(hvBuf); free(hwBuf); free(x); free(r_l); free(res);
  if (braVecs != NULL) for (b = 0; b < nBra; b++) free(braVecs[b]);
  free(braVecs);
  free(ketBuf); free(gram); free(chol); free(kind); free(acc);
  return iret;
}/*int CalcSpectrumByBlockBiCG*/
