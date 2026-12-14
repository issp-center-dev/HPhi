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
#include <math.h>

#include "struct.h"
#include "global.h"
#include "DefCommon.h"
#include "wrapperMPI.h"
#include "CalcTime.h"
#include "expec_trace_ham.h"
#include "mltply_csr.h"
#include "mltply_csr_mpi.h"
#include "mltply.h"

#ifdef MPI
#include <mpi.h>
#endif

static TraceHamCsr g_csr;   /* one process: the whole matrix */
static CsrMpi g_mpi;        /* several processes: this process's blocks */
static int g_use_mpi = 0;   /* 1 if the stored matrix is g_mpi */
static int g_active = 0;

/* Dimension of the stored matrix (rows of this process). */
static long int csr_stored_dim(void) {
  return g_use_mpi ? g_mpi.self.nrow : g_csr.n;
}

/* All processes take the same decision: 1 only if every process has local_ok
   set. Every process must call this the same number of times. */
static int csr_agree(int local_ok) {
#ifdef MPI
  int ok = local_ok ? 1 : 0;
  if (nproc > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  }
  return ok;
#else
  return local_ok;
#endif
}

/* Number of processes that share this process's node (1 without MPI). */
static int csr_ranks_on_node(void) {
#ifdef MPI
  if (nproc > 1) {
    MPI_Comm node;
    int n = 1;
    if (MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node) ==
        MPI_SUCCESS) {
      MPI_Comm_size(node, &n);
      MPI_Comm_free(&node);
    }
    return n > 0 ? n : 1;
  }
#endif
  return 1;
}

/* Memory limit in bytes for THIS process: HPHI_MATVEC_CSR_MAX_MB (taken as the
   per-process value) if set, else half of the physical memory of the node
   divided by the number of processes on the node (SIZE_MAX if the memory
   cannot be determined). Returns 0 on success, -1 if the environment value is
   not a non-negative number. Collective even when some limits are explicit. */
static int csr_memory_limit(size_t *cap) {
  const char *env = getenv("HPHI_MATVEC_CSR_MAX_MB");
  /* MPI_Comm_split_type must involve everyone when any rank needs the
     default, even if another rank has a limit or cannot query its memory. */
  const int ranks = csr_agree(env != NULL) ? 1 : csr_ranks_on_node();
  if (env != NULL) {
    char *end = NULL;
    double mb = strtod(env, &end);
    if (end == env || *end != '\0' || !(mb >= 0.0)) {
      fprintf(stderr,
              "Error: HPHI_MATVEC_CSR_MAX_MB must be a non-negative number, got '%s' on rank %d.\n",
              env, myrank);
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
      *cap = ((size_t)pages * (size_t)psize) / 2 / (size_t)ranks;
    }
  }
  return 0;
}

/* True if a site index of an off-diagonal term lies on the process bits. */
static int csr_site_across(const struct BindStruct *X, int site) {
  return site >= (int)X->Def.Nsite;
}

/* True if an off-diagonal term involves a site that is distributed over the
   processes (index >= the number of in-process sites) in a way the stored
   matrix does not support yet; such inputs fall back to MatvecMode 0.
   Supported: Exchange and InterAll spin exchanges with one or two such sites
   (partner blocks, see mltply_csr_mpi.c). Diagonal terms are fine
   (list_Diagonal is per process). This is the one place to relax when more
   terms across processes are supported. Only meaningful after CheckMPI() has
   split the sites. */
static int csr_terms_across_processes(const struct BindStruct *X) {
  const struct DefineList *d = &(X->Def);
  unsigned int i, k;
  CsrMpiTerm one;
  for (i = 0; i < d->NExchangeCoupling; i++)
    if (CsrMpiExchangeAcross(X, i, &one) == 2) return 1;
  for (i = 0; i < d->NPairLiftCoupling; i++)
    if (csr_site_across(X, d->PairLiftCoupling[i][0]) ||
        csr_site_across(X, d->PairLiftCoupling[i][1])) return 1;
  for (i = 0; i < d->NPairHopping; i++)
    if (csr_site_across(X, d->PairHopping[i][0]) ||
        csr_site_across(X, d->PairHopping[i][1])) return 1;
  for (i = 0; i < d->EDNTransfer; i++) {
    const int *t = d->EDGeneralTransfer[i];
    if (t[0] == t[2] && t[1] == t[3]) continue; /* diagonal */
    if (csr_site_across(X, t[0]) || csr_site_across(X, t[2])) return 1;
  }
  /* Hermitian pairs (i, i + 1), as mltplyHalfSpin() walks them; an odd last
     row is unsupported if it reaches a process site. */
  for (i = 0; i < d->NInterAll_OffDiagonal; i += 2)
    if (CsrMpiInterAllAcross(X, i, &one) == 2) return 1;
  for (i = 0; i < d->NNBodyInterAll_OffDiagonal; i++) {
    unsigned int term = d->NBodyInterAll_OffDiagonalIndex[i];
    unsigned int off = d->NBodyInterAll_Offset[term];
    for (k = 0; k < d->NBodyInterAll_N[term]; k++) {
      const int *f = d->NBodyInterAll_Factors[off + k];
      if (csr_site_across(X, f[0]) || csr_site_across(X, f[2])) return 1;
    }
  }
  return 0;
}

/* True if the Hamiltonian depends on time (Time Evolution with a laser or
   with terms in the time-dependent transfer / InterAll tables). A table of
   time steps without any term (NTETimeSteps > 0, both maxima 0) only gives
   the times: CalcByTEM() then adds nothing to the Hamiltonian, which is
   static. */
static int csr_time_dependent(const struct BindStruct *X) {
  return X->Def.NLaser > 0 || X->Def.NTETransferMax > 0 || X->Def.NTEInterAllMax > 0;
}

/* Why this run cannot use the stored matrix, or NULL if it can. */
static const char *csr_ineligible(const struct BindStruct *X) {
  if (nproc != 1) {
    /* FullDiag with several processes is the distributed-solver layout
       (ScaLAPACK / ELPA: every process holds the whole basis), which the
       stored matrix does not cover. */
    if (X->Def.iCalcType == FullDiag)
      return "MatvecMode 1 over MPI does not support FullDiag";
    if (X->Def.iCalcModel != Spin || X->Def.iFlgGeneralSpin != FALSE)
      return "MatvecMode 1 over MPI supports only the canonical S=1/2 Spin model for now";
    if (X->Def.NsiteMPI > X->Def.Nsite && csr_terms_across_processes(X))
      return "MatvecMode 1 over MPI does not support terms across processes yet";
  }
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
    case TimeEvolution:
      if (csr_time_dependent(X)) return "the Hamiltonian depends on time";
      return NULL;
    default:
      return "CalcType must be Lanczos, CG, TPQ, cTPQ, FullDiag or TimeEvolution";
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

/* Test hook: HPHI_MATVEC_CSR_TEST_FAIL_RANK=r makes the build on process r
   count as failed, so the agreement across processes can be tested. With
   more than one process the hook is in CsrMpiBuild(). */
static int csr_test_fail_here(void) {
  return CsrTestFailRank() == myrank;
}

static void csr_report_fallback(struct BindStruct *X, size_t cap) {
  fprintf(stdoutMPI,
          "  INFO: MatvecMode 1: the stored matrix would exceed the memory limit "
          "(%.1f MB) or could not be allocated; using on-the-fly multiplication.\n",
          (double)cap / 1048576.0);
  X->Def.iMatvecMode = MATVECMODE_ONTHEFLY;
}

/* Small xorshift generator (does not touch the global rand() state). */
static double csr_rand(uint64_t *st) {
  uint64_t x = *st;
  x ^= x << 13;
  x ^= x >> 7;
  x ^= x << 17;
  *st = x;
  return (double)(x >> 11) / 9007199254740992.0 - 0.5;
}

int MltplyCsrSelfCheck(struct BindStruct *X, double *max_abs_diff, double *prdct_diff) {
  const long int n = csr_stored_dim();
  double complex *vin = NULL, *vst = NULL, *vfly = NULL;
  double complex prdct_st, prdct_fly, saved_prdct;
  double dmax = 0.0;
  double dprd = 0.0;
  int saved_mode, saved_active, ok, ok_all;
  long int i;
  uint64_t st = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(myrank + 1) * 0xD1B54A32D192ED03ULL);

  /* Every process allocates and calls mltply() (collective); no early return
     before the reductions below. */
  vin = (double complex *)calloc((size_t)n + 1, sizeof(double complex));
  vst = (double complex *)calloc((size_t)n + 1, sizeof(double complex));
  vfly = (double complex *)calloc((size_t)n + 1, sizeof(double complex));
  ok = (vin != NULL && vst != NULL && vfly != NULL);
  if (csr_agree(ok)) {
    for (i = 1; i <= n; i++) {
      double re = csr_rand(&st);
      double im = csr_rand(&st);
      vin[i] = re + im * I;
    }
    /* Stored matrix. */
    prdct_st = MltplyCsrApply(vst, vin);
    prdct_st = SumMPI_dc(prdct_st);

    /* On the fly: switch the stored matrix off for one call. */
    saved_mode = X->Def.iMatvecMode;
    saved_active = g_active;
    saved_prdct = X->Large.prdct;
    X->Def.iMatvecMode = MATVECMODE_ONTHEFLY;
    g_active = 0;
    ok = (mltply(X, vfly, vin) == 0);
    g_active = saved_active;
    X->Def.iMatvecMode = saved_mode;
    prdct_fly = X->Large.prdct;
    X->Large.prdct = saved_prdct;

    for (i = 1; i <= n; i++) {
      double d = cabs(vst[i] - vfly[i]);
      if (!(d <= dmax)) dmax = d; /* NaN propagates */
    }
    dprd = cabs(prdct_st - prdct_fly);
    if (!csr_agree(ok)) {
      dmax = NAN;
      dprd = NAN;
    }
#ifdef MPI
    if (nproc > 1) {
      double red[2];
      /* MPI_MAX may drop a NaN: make it an infinite difference first. */
      if (isnan(dmax)) dmax = INFINITY;
      if (isnan(dprd)) dprd = INFINITY;
      red[0] = dmax;
      red[1] = dprd;
      MPI_Allreduce(MPI_IN_PLACE, red, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      dmax = red[0];
      dprd = red[1];
    }
#endif
    ok_all = 1;
  } else {
    dmax = NAN;
    dprd = NAN;
    ok_all = 0;
  }
  free(vin);
  free(vst);
  free(vfly);
  *max_abs_diff = dmax;
  *prdct_diff = dprd;
  return ok_all ? 0 : -1;
}

/* Several processes: build this process's blocks with CsrMpiBuild(); the
   fallback is agreed over all processes (every process reaches csr_agree()). */
static void csr_setup_mpi(struct BindStruct *X, size_t cap) {
  long int n = (long int)X->Check.idim_max, j, nnz;
  int ok, p;
  double mb;

  StartTimer(2100);
  /* Collective: every process calls it. */
  ok = CsrMpiBuild(X, cap, &g_mpi);
  /* makeHam() sets v0 = v1 = 1; leave them as setmem_large() did. */
  for (j = 0; j <= n; j++) {
    v0[j] = 0.0;
    v1[j] = 0.0;
  }
  StopTimer(2100);
  if (!csr_agree(ok)) {
    MltplyCsrFree();
    csr_report_fallback(X, cap);
    return;
  }
  g_use_mpi = 1;
  g_active = 1;
  /* This process's blocks (in-process and partner blocks, index lists and
     communication buffers); the first line reports process 0's. */
  nnz = g_mpi.self.nnz;
  mb = (double)(g_mpi.self.nrow + 1) * sizeof(long int) +
       (double)g_mpi.self.nnz * (sizeof(long int) + sizeof(double complex));
  for (p = 0; p < g_mpi.npart; p++) {
    nnz += g_mpi.blk[p].nnz;
    mb += (double)(g_mpi.blk[p].nrow + 1) * sizeof(long int) +
          (double)g_mpi.blk[p].nnz * (sizeof(long int) + sizeof(double complex)) +
          (double)g_mpi.nsend[p] * (sizeof(long int) + sizeof(double complex)) +
          (double)g_mpi.nrecv[p] * sizeof(double complex);
  }
  mb /= 1048576.0;
  fprintf(stdoutMPI,
          "  INFO: MatvecMode 1: Hamiltonian stored as a sparse matrix "
          "(dimension %ld, %ld nonzeros, %.1f MB).\n",
          g_mpi.self.nrow, nnz, mb);
  {
    /* Over all processes (collective; every process got here). */
    int npart = g_mpi.npart;
    long int nnz_all = nnz;
    double mb_max = mb;
#ifdef MPI
    MPI_Allreduce(MPI_IN_PLACE, &npart, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &nnz_all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &mb_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
    fprintf(stdoutMPI,
            "  INFO: MatvecMode 1 over MPI: %d partner blocks per rank (max), %ld nonzeros "
            "in total, %.1f MB on the largest process.\n",
            npart, nnz_all, mb_max);
  }
}

/* A request from any process enables the collective self-check on all of them. */
static int csr_selfcheck_if_requested(struct BindStruct *X) {
  const char *chk = getenv("HPHI_MATVEC_CSR_SELFCHECK");
  if (MaxMPI_li(chk != NULL && atoi(chk) == 1)) {
    double dmax, dprd;
    if (MltplyCsrSelfCheck(X, &dmax, &dprd) != 0) return -1;
    fprintf(stdoutMPI,
            "  INFO: MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = %.3e, "
            "|prdct difference| = %.3e\n",
            dmax, dprd);
  }
  return 0;
}

int MltplyCsrSetup(struct BindStruct *X) {
  size_t cap = 0;
  long int n, j;
  int ok;

  MltplyCsrFree();
  MltplyCsrCheckEligible(X);
  if (X->Def.iMatvecMode != MATVECMODE_CSR) return 0;
  ok = (csr_memory_limit(&cap) == 0);
  if (!csr_agree(ok)) return -1;

  if (nproc > 1) {
    csr_setup_mpi(X, cap);
    if (!g_active) return 0;
    return csr_selfcheck_if_requested(X);
  }

  /* TraceHamCollect allocates two row arrays of n+1 longs and enumerates the
     Hamiltonian before it compares the full size with cap: skip it when even
     these arrays exceed the limit. */
  n = (long int)X->Check.idim_max;
  if ((size_t)(n + 1) > cap / (2 * sizeof(long int))) {
    ok = 0;
  } else {
    StartTimer(2100);
    ok = TraceHamCollect(X, cap, -1, &g_csr);
    n = (long int)X->Check.idim_max;
    /* makeHam() sets v0 = v1 = 1; leave them as setmem_large() did. */
    for (j = 0; j <= n; j++) {
      v0[j] = 0.0;
      v1[j] = 0.0;
    }
    StopTimer(2100);
    if (ok && csr_test_fail_here()) ok = 0;
  }
  /* Use the stored matrix only if every process built its block. */
  if (!csr_agree(ok)) {
    MltplyCsrFree();
    csr_report_fallback(X, cap);
    return 0;
  }
  StartTimer(2100);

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

  return csr_selfcheck_if_requested(X);
}

int MltplyCsrActive(long unsigned int i_max) {
  if (!g_active) return 0;
  if (g_use_mpi) {
    /* Several processes: g_active is agreed at setup (and switched only
       together, by the self-check), and CsrMpiApply() exchanges with the
       partners, so every process must take the stored path. The dimension
       of this process is fixed for the run; a different one is an internal
       error, and stopping here (MPI_Abort ends every process) is the only
       answer that cannot leave the partners waiting in CsrMpiApply(). */
    if ((long int)i_max != g_mpi.self.nrow) {
      fprintf(stderr,
              "Error: MatvecMode 1: H|v> of dimension %lu requested on process %d, "
              "the stored matrix has dimension %ld.\n",
              i_max, myrank, g_mpi.self.nrow);
      exitMPI(-1);
    }
    return 1;
  }
  return (long int)i_max == g_csr.n;
}

/* One process: tmp_v0 += H tmp_v1 with the whole stored matrix. */
static double complex csr_apply_single(double complex *tmp_v0, double complex *tmp_v1) {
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

double complex MltplyCsrApply(double complex *tmp_v0, double complex *tmp_v1) {
  if (g_use_mpi) return CsrMpiApply(&g_mpi, tmp_v0, tmp_v1);
  return csr_apply_single(tmp_v0, tmp_v1);
}

void MltplyCsrFree(void) {
  TraceHamFree(&g_csr);
  CsrMpiFree(&g_mpi);
  g_use_mpi = 0;
  g_active = 0;
}
