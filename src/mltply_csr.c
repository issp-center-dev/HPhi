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

/**
 * @file mltply_csr.c
 *
 * MatvecMode 1: stored sparse Hamiltonian for mltply() (see mltply_csr.h).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#include <complex.h>

#include "struct.h"
#include "global.h"
#include "DefCommon.h"
#include "wrapperMPI.h"
#include "CalcTime.h"
#include "expec_trace_ham.h"
#include "mltply_csr.h"

static TraceHamCsr g_csr;
static int g_active = 0;

/* Memory limit in bytes: HPHI_MATVEC_CSR_MAX_MB if set, else half of the
   physical memory (SIZE_MAX if it cannot be determined). Returns 0 on
   success, -1 if the environment value is not a non-negative number. */
static int csr_memory_limit(size_t *cap) {
  const char *env = getenv("HPHI_MATVEC_CSR_MAX_MB");
  if (env != NULL) {
    char *end = NULL;
    double mb = strtod(env, &end);
    if (end == env || *end != '\0' || !(mb >= 0.0)) {
      fprintf(stdoutMPI,
              "Error: HPHI_MATVEC_CSR_MAX_MB must be a non-negative number, got '%s'.\n",
              env);
      return -1;
    }
    if (mb * 1048576.0 >= (double)SIZE_MAX) *cap = SIZE_MAX;
    else *cap = (size_t)(mb * 1048576.0);
    return 0;
  }
  {
    long pages = sysconf(_SC_PHYS_PAGES);
    long psize = sysconf(_SC_PAGE_SIZE);
    if (pages <= 0 || psize <= 0 ||
        (uintmax_t)pages > (uintmax_t)SIZE_MAX / (uintmax_t)psize) {
      *cap = SIZE_MAX;
    } else {
      *cap = ((size_t)pages * (size_t)psize) / 2;
    }
  }
  return 0;
}

/* Why this run cannot use the stored matrix, or NULL if it can. */
static const char *csr_ineligible(const struct BindStruct *X) {
  if (nproc != 1) return "it needs a single process";
  if (X->Def.iFlgSymmetryBasis == TRUE) return "the symmetry basis has its own matvec plan";
  if (X->Def.iFlgCalcSpec != CALCSPEC_NOT) return "CalcSpec is not supported";
  if (X->Def.iInputHam != 0) return "InputHam is not supported";
  if (X->Boost.flgBoost == TRUE) return "Boost is not in the stored matrix";
  switch (X->Def.iCalcType) {
    case Lanczos:
    case CG:
    case TPQCalc:
    case cTPQ:
    case FullDiag:
      return NULL;
    default:
      return "CalcType must be Lanczos, CG, TPQ, cTPQ or FullDiag";
  }
}

void MltplyCsrCheckEligible(struct BindStruct *X) {
  const char *why;
  if (X->Def.iMatvecMode != MATVECMODE_CSR) return;
  why = csr_ineligible(X);
  if (why != NULL) {
    fprintf(stdoutMPI,
            "  INFO: MatvecMode reverts to 0 (%s); using on-the-fly multiplication.\n", why);
    X->Def.iMatvecMode = MATVECMODE_ONTHEFLY;
  }
}

int MltplyCsrSetup(struct BindStruct *X) {
  size_t cap = 0;
  long int n, j;
  int ok;

  MltplyCsrFree();
  MltplyCsrCheckEligible(X);
  if (X->Def.iMatvecMode != MATVECMODE_CSR) return 0;
  if (csr_memory_limit(&cap) != 0) return -1;

  /* TraceHamCollect allocates two row arrays of n+1 longs and enumerates the
     Hamiltonian before it compares the full size with cap: fall back before
     that when even these arrays exceed the limit. */
  n = (long int)X->Check.idim_max;
  if ((size_t)(n + 1) > cap / (2 * sizeof(long int))) {
    fprintf(stdoutMPI,
            "  INFO: MatvecMode 1: the stored matrix would exceed the memory limit "
            "(%.1f MB) or could not be allocated; using on-the-fly multiplication.\n",
            (double)cap / 1048576.0);
    X->Def.iMatvecMode = MATVECMODE_ONTHEFLY;
    return 0;
  }

  StartTimer(2100);
  ok = TraceHamCollect(X, cap, -1, &g_csr);
  n = (long int)X->Check.idim_max;
  /* makeHam() sets v0 = v1 = 1; leave them as setmem_large() did. */
  for (j = 0; j <= n; j++) {
    v0[j] = 0.0;
    v1[j] = 0.0;
  }
  if (!ok) {
    StopTimer(2100);
    fprintf(stdoutMPI,
            "  INFO: MatvecMode 1: the stored matrix would exceed the memory limit "
            "(%.1f MB) or could not be allocated; using on-the-fly multiplication.\n",
            (double)cap / 1048576.0);
    X->Def.iMatvecMode = MATVECMODE_ONTHEFLY;
    return 0;
  }

  /* Only rowptr/colidx/val are used here: drop the trace-kernel scratch and
     the raw (pre-merge) capacity of colidx/val. */
  free(g_csr.y);
  g_csr.y = NULL;
  for (j = 0; j < 3; j++) {
    free(g_csr.diag[j]);
    g_csr.diag[j] = NULL;
  }
  g_csr.n_diag = 0;
  if (g_csr.nnz > 0) {
    long int *c = (long int *)realloc(g_csr.colidx, sizeof(long int) * (size_t)g_csr.nnz);
    double complex *v = (double complex *)realloc(g_csr.val, sizeof(double complex) * (size_t)g_csr.nnz);
    if (c != NULL) g_csr.colidx = c;
    if (v != NULL) g_csr.val = v;
  }
  g_active = 1;
  StopTimer(2100);

  fprintf(stdoutMPI,
          "  INFO: MatvecMode 1: Hamiltonian stored as a sparse matrix "
          "(dimension %ld, %ld nonzeros, %.1f MB).\n",
          n, g_csr.nnz,
          ((double)(n + 1) * sizeof(long int) +
           (double)g_csr.nnz * (sizeof(long int) + sizeof(double complex))) / 1048576.0);
  return 0;
}

int MltplyCsrActive(long unsigned int i_max) {
  return g_active && (long int)i_max == g_csr.n;
}

double complex MltplyCsrApply(double complex *tmp_v0, double complex *tmp_v1) {
  const long int n = g_csr.n;
  const long int *rowptr = g_csr.rowptr;
  const long int *colidx = g_csr.colidx;
  const double complex *val = g_csr.val;
  double complex prdct = 0.0;
  long int i;

#pragma omp parallel for default(none) reduction(+:prdct) \
  shared(rowptr, colidx, val, tmp_v0, tmp_v1) firstprivate(n) private(i)
  for (i = 0; i < n; i++) {
    double complex acc = 0.0;
    long int k;
    for (k = rowptr[i]; k < rowptr[i + 1]; k++) {
      acc += val[k] * tmp_v1[colidx[k] + 1];
    }
    tmp_v0[i + 1] += acc;
    prdct += conj(tmp_v1[i + 1]) * acc;
  }
  return prdct;
}

void MltplyCsrFree(void) {
  TraceHamFree(&g_csr);
  g_active = 0;
}
