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
 * @file mltply_csr_mpi.c
 *
 * MatvecMode 1 with several MPI processes (see mltply_csr_mpi.h): the stored
 * Hamiltonian of one process.
 *
 * The in-process block is collected with TraceHamCollect(), i.e. makeHam()'s
 * element enumeration on this process's basis. With more than one process
 * TraceHamCollect() skips every term that touches a process bit (a site >=
 * X->Def.Nsite), so the block holds only terms inside the process. The
 * diagonal comes in through the same enumeration: makeHam() streams
 * list_Diagonal[j] (this process's rows, all diagonal terms included) as the
 * element (j, j), so it is in the block exactly once and is not added again.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#include "struct.h"
#include "global.h"
#include "expec_trace_ham.h"
#include "mltply_csr_mpi.h"

/* Test hook (more than one process only): HPHI_MATVEC_CSR_TEST_FAIL_RANK=r
   makes the build on process r count as failed. */
static int csr_mpi_test_fail_here(void) {
  const char *env = getenv("HPHI_MATVEC_CSR_TEST_FAIL_RANK");
  return nproc > 1 && env != NULL && atoi(env) == myrank;
}

int CsrMpiBuild(struct BindStruct *X, size_t cap_bytes, CsrMpi *M) {
  TraceHamCsr t;
  long int n = (long int)X->Check.idim_max;

  memset(M, 0, sizeof(*M));
  /* TraceHamCollect allocates two row arrays of n+1 longs and enumerates the
     Hamiltonian before it compares the full size with the limit: skip it when
     even these arrays exceed the limit. */
  if ((size_t)(n + 1) > cap_bytes / (2 * sizeof(long int))) return 0;
  if (!TraceHamCollect(X, cap_bytes, -1, &t)) return 0;

  /* Keep rowptr/colidx/val only: drop the trace-kernel scratch and the raw
     (pre-merge) capacity of colidx/val. */
  free(t.y);
  t.y = NULL;
  {
    int d;
    for (d = 0; d < 3; d++) {
      free(t.diag[d]);
      t.diag[d] = NULL;
    }
  }
  if (t.nnz > 0) {
    long int *c = (long int *)realloc(t.colidx, sizeof(long int) * (size_t)t.nnz);
    double complex *v = (double complex *)realloc(t.val, sizeof(double complex) * (size_t)t.nnz);
    if (c != NULL) t.colidx = c;
    if (v != NULL) t.val = v;
  }

  M->self.nrow = t.n;
  M->self.ncol = t.n;
  M->self.nnz = t.nnz;
  M->self.rowptr = t.rowptr;
  M->self.col = t.colidx;
  M->self.val = t.val;
  /* No partner blocks yet. */
  M->npart = 0;

  if (csr_mpi_test_fail_here()) {
    CsrMpiFree(M);
    return 0;
  }
  return 1;
}

double complex CsrMpiApply(const CsrMpi *M, double complex *tmp_v0, double complex *tmp_v1) {
  const long int n = M->self.nrow;
  const long int *rowptr = M->self.rowptr;
  const long int *col = M->self.col;
  const double complex *val = M->self.val;
  double complex prdct = 0.0;
  long int i;

  /* In-process block A_self (the only block while npart == 0). */
#pragma omp parallel for default(none) reduction(+:prdct) \
  shared(rowptr, col, val, tmp_v0, tmp_v1) firstprivate(n) private(i)
  for (i = 0; i < n; i++) {
    double complex acc = 0.0;
    long int k;
    for (k = rowptr[i]; k < rowptr[i + 1]; k++) {
      acc += val[k] * tmp_v1[col[k] + 1];
    }
    tmp_v0[i + 1] += acc;
    prdct += conj(tmp_v1[i + 1]) * acc;
  }
  return prdct;
}

static void csr_block_free(CsrBlock *b) {
  free(b->rowptr);
  free(b->col);
  free(b->val);
  memset(b, 0, sizeof(*b));
}

void CsrMpiFree(CsrMpi *M) {
  int p;
  if (M == NULL) return;
  csr_block_free(&M->self);
  if (M->blk != NULL)
    for (p = 0; p < M->npart; p++) csr_block_free(&M->blk[p]);
  if (M->sendidx != NULL)
    for (p = 0; p < M->npart; p++) free(M->sendidx[p]);
  free(M->blk);
  free(M->sendidx);
  free(M->partner);
  free(M->nrecv);
  free(M->nsend);
  memset(M, 0, sizeof(*M));
}
