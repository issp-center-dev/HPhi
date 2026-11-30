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
 *
 * Partner blocks: the off-diagonal terms with one or two sites on the
 * process bits (CsrMpiExchangeAcross(), CsrMpiInterAllAcross()) are exactly
 * those that TraceHamCollect() skips. MatvecMode 0 applies them with
 *   - child_general_int_spin_MPIsingle() (one site u): on process r with
 *     partner p = r ^ Tpow[u] (bit u of p is state2), for every partner
 *     state j whose bit a is state1check,
 *       tmp_v0[index of (list_1_p[j] ^ Tpow[a])] += Jint * v_p[j],
 *     where (Jint, state1check) = (J, s2) if state2 == s4 and (conj(J), s1)
 *     if state2 == s3;
 *   - child_general_int_spin_MPIdouble() (two sites a, u): partner
 *     p = r ^ (Tpow[a] + Tpow[u]), state1 / state2 the bits a / u of p, and
 *     for every partner state j
 *       tmp_v0[index of list_1_p[j]] += Jint * v_p[j],
 *     where Jint = J if (state1, state2) == (s2, s4), conj(J) if it is
 *     (s1, s3), and the term does not act otherwise.
 * The partner block holds the same elements, enumerated by this process's
 * rows: row i (state list_1[i]) takes the partner state list_1[i] ^ Tpow[a]
 * (one site, if its bit a is state1check) or list_1[i] (two sites), looked
 * up in the partner's ascending list. For a spin exchange that state is
 * always there, so both enumerations give the same elements; a missing
 * state makes the build fail (every process falls back).
 *
 * Partner == this process: the mask Tpow[u] or Tpow[a] + Tpow[u] (a != u) is
 * never 0, so no supported term has p == r. The only way MatvecMode 0 could
 * reach a process site on the same process is a term with sites [0] and [4]
 * equal (child_general_int_spin_MPIdouble() would then use the mask
 * 2 Tpow[a], which is wrong); such terms are not supported and fall back.
 * Diagonal terms on process sites (number operators, same-site products)
 * are in list_Diagonal and therefore in the in-process block, once. The
 * same-rank branches of the Hubbard, Kondo and tJ cores have no counterpart
 * in the canonical Spin routines.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <complex.h>

#ifdef MPI
#include <mpi.h>
#endif

#include "struct.h"
#include "global.h"
#include "wrapperMPI.h"
#include "expec_trace_ham.h"
#include "mpi_partner_basis.h"
#include "mltply_csr_mpi.h"

#define CSR_MPI_TAG 7301       /* pairwise build (blocking) */
#define CSR_MPI_APPLY_TAG 7302 /* CsrMpiApply (non-blocking; all complete inside) */

/* Test hook (more than one process only): HPHI_MATVEC_CSR_TEST_FAIL_RANK=r
   makes the build on process r count as failed. */
static int csr_mpi_test_fail_here(void) {
  const char *env = getenv("HPHI_MATVEC_CSR_TEST_FAIL_RANK");
  return nproc > 1 && env != NULL && atoi(env) == myrank;
}

/* HPHI_MATVEC_CSR_DEBUG=1: every process prints its byte counts on stderr. */
static int csr_mpi_debug(void) {
  const char *env = getenv("HPHI_MATVEC_CSR_DEBUG");
  return env != NULL && atoi(env) == 1;
}

static int csr_mpi_across(const struct BindStruct *X, int site) {
  return site >= (int)X->Def.Nsite;
}

int CsrMpiExchangeAcross(const struct BindStruct *X, unsigned int i, CsrMpiTerm *t) {
  const int i0 = X->Def.ExchangeCoupling[i][0];
  const int i1 = X->Def.ExchangeCoupling[i][1];
  const int up0 = csr_mpi_across(X, i0), up1 = csr_mpi_across(X, i1);
  if (!up0 && !up1) return 0;
  memset(t, 0, sizeof(*t));
  if (up0 && up1) {
    if (i0 == i1) return 2;
    /* As mltplyHalfSpin() passes it to child_general_int_spin_MPIdouble(). */
    t->a = i0; t->s1 = 0; t->s2 = 1;
    t->u = i1; t->s3 = 1; t->s4 = 0;
    t->J = X->Def.ParaExchangeCoupling[i];
    t->two = 1;
    t->mask = X->Def.Tpow[i0] + X->Def.Tpow[i1];
    return 1;
  }
  /* As mltplyHalfSpin() passes it (HPHI_MPI_NOBATCH branch). */
  if (up1) {
    t->a = i0; t->s1 = 0; t->s2 = 1;
    t->u = i1; t->s3 = 1; t->s4 = 0;
    t->J = X->Def.ParaExchangeCoupling[i];
  } else {
    t->a = i1; t->s1 = 1; t->s2 = 0;
    t->u = i0; t->s3 = 0; t->s4 = 1;
    t->J = conj(X->Def.ParaExchangeCoupling[i]);
  }
  t->mask = X->Def.Tpow[t->u];
  return 1;
}

int CsrMpiInterAllAcross(const struct BindStruct *X, unsigned int i, CsrMpiTerm *t) {
  const struct DefineList *d = &(X->Def);
  const int *r;
  unsigned int g, idx;
  int c, any = 0, up0, up4;

  for (g = i; g <= i + 1 && g < d->NInterAll_OffDiagonal; g++)
    for (c = 0; c < 8; c += 2)
      if (csr_mpi_across(X, d->InterAll_OffDiagonal[g][c])) any = 1;
  if (!any) return 0;
  if (i + 1 >= d->NInterAll_OffDiagonal) return 2;
  memset(t, 0, sizeof(*t));
  r = d->InterAll_OffDiagonal[i];
  up0 = csr_mpi_across(X, r[0]);
  up4 = csr_mpi_across(X, r[4]);
  if (up0 && up4) {
    /* mltplyHalfSpin() passes the first row to
       child_general_int_spin_MPIdouble(), whose conj(J) branch gives the
       second one. Spin format, two different sites, both spins flip in
       opposite directions (Sz is conserved on the process bits). */
    if (r[0] != r[2] || r[4] != r[6] || r[0] == r[4]) return 2;
    if (r[1] == r[3] || r[5] == r[7] || r[1] == r[5]) return 2;
    t->a = r[0]; t->s1 = r[1]; t->s2 = r[3];
    t->u = r[4]; t->s3 = r[5]; t->s4 = r[7];
    t->J = d->ParaInterAll_OffDiagonal[i];
    t->two = 1;
    t->mask = X->Def.Tpow[r[0]] + X->Def.Tpow[r[4]];
    return 1;
  }
  if (!up0 && !up4) return 2;
  /* One site: mltplyHalfSpin() takes the pair by sites [0] and [4] of its
     first row: with [4] on the process bits it passes the first row, with
     [0] there the second one (the Hermitian conjugate). */
  idx = up4 ? i : i + 1;
  r = d->InterAll_OffDiagonal[idx];
  /* Spin format, the in-process site first and the process site second. */
  if (r[0] != r[2] || r[4] != r[6] || csr_mpi_across(X, r[0]) || !csr_mpi_across(X, r[4]))
    return 2;
  /* Spin exchange: both spins flip, in opposite directions. */
  if (r[1] == r[3] || r[5] == r[7] || r[1] == r[5]) return 2;
  t->a = r[0]; t->s1 = r[1]; t->s2 = r[3];
  t->u = r[4]; t->s3 = r[5]; t->s4 = r[7];
  t->J = d->ParaInterAll_OffDiagonal[idx];
  t->mask = X->Def.Tpow[r[4]];
  return 1;
}

/* All supported terms across processes (the same list on every process).
   Returns 1, or 0 if the list cannot be allocated. */
static int csr_mpi_collect(const struct BindStruct *X, CsrMpiTerm **out, long int *nout) {
  const struct DefineList *d = &(X->Def);
  CsrMpiTerm t, *list;
  long int n = 0, m = 0;
  unsigned int i;

  for (i = 0; i < d->NExchangeCoupling; i++)
    if (CsrMpiExchangeAcross(X, i, &t) == 1) n++;
  for (i = 0; i + 1 < d->NInterAll_OffDiagonal; i += 2)
    if (CsrMpiInterAllAcross(X, i, &t) == 1) n++;
  *nout = n;
  *out = NULL;
  list = (CsrMpiTerm *)malloc(sizeof(CsrMpiTerm) * (size_t)(n > 0 ? n : 1));
  if (list == NULL) return 0;
  for (i = 0; i < d->NExchangeCoupling; i++)
    if (CsrMpiExchangeAcross(X, i, &t) == 1) list[m++] = t;
  for (i = 0; i + 1 < d->NInterAll_OffDiagonal; i += 2)
    if (CsrMpiInterAllAcross(X, i, &t) == 1) list[m++] = t;
  *out = list;
  return 1;
}

static int csr_mpi_cmp_mask(const void *x, const void *y) {
  const long unsigned int a = *(const long unsigned int *)x;
  const long unsigned int b = *(const long unsigned int *)y;
  return (a > b) - (a < b);
}

/* Distinct masks of the terms, ascending (the same on every process): one
   partner block per mask. Returns 1, or 0 if the list cannot be
   allocated. */
static int csr_mpi_masks(const CsrMpiTerm *terms, long int nterms,
                         long unsigned int **out, int *nout) {
  long unsigned int *m;
  long int k;
  int n = 0;
  *out = NULL;
  *nout = 0;
  m = (long unsigned int *)malloc(sizeof(long unsigned int) * (size_t)(nterms > 0 ? nterms : 1));
  if (m == NULL) return 0;
  for (k = 0; k < nterms; k++) m[k] = terms[k].mask;
  qsort(m, (size_t)nterms, sizeof(long unsigned int), csr_mpi_cmp_mask);
  for (k = 0; k < nterms; k++)
    if (n == 0 || m[n - 1] != m[k]) m[n++] = m[k];
  *out = m;
  *nout = n;
  return 1;
}

/* 1 if ok is set on every process (collective). */
static int csr_mpi_all(int ok) {
  int v = ok ? 1 : 0;
#ifdef MPI
  if (nproc > 1) MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
#endif
  return v;
}

/* 1-based index of x in the ascending list l[1..dim], 0 if absent. */
static long int csr_mpi_find(const long unsigned int *l, long unsigned int dim,
                             long unsigned int x) {
  long int lo = 1, hi = (long int)dim;
  while (lo <= hi) {
    long int mid = lo + (hi - lo) / 2;
    if (l[mid] == x) return mid;
    if (l[mid] < x) lo = mid + 1;
    else hi = mid - 1;
  }
  return 0;
}

/* Elements of the row with state s and the partner p = myrank ^ mask (the
   terms with that mask). With col == NULL only counts; otherwise writes the
   0-based partner indices and the values. *bad counts partner states missing
   from the partner's list (impossible for a spin exchange). */
static long int csr_mpi_row(const struct BindStruct *X, const CsrMpiTerm *terms,
                            long int nterms, long unsigned int mask, int p,
                            const long unsigned int *l1b, long unsigned int dim_p,
                            long unsigned int s, long int *col, double complex *val,
                            long int *bad) {
  const long unsigned int pu = (long unsigned int)p;
  long int m = 0, k;
  for (k = 0; k < nterms; k++) {
    const CsrMpiTerm *t = &terms[k];
    const long unsigned int mask1 = X->Def.Tpow[t->a];
    const long unsigned int mask2 = X->Def.Tpow[t->u];
    const int state2 = (pu & mask2) != 0;
    long unsigned int jreal;
    double complex Jint;
    long int j;
    if (t->mask != mask) continue;
    if (t->two) {
      /* child_general_int_spin_MPIdouble(): bits a and u of the partner. */
      const int state1 = (pu & mask1) != 0;
      if (state1 == t->s2 && state2 == t->s4) Jint = t->J;
      else if (state1 == t->s1 && state2 == t->s3) Jint = conj(t->J);
      else continue;
      jreal = s;
    } else {
      /* child_general_int_spin_MPIsingle(): bit u of the partner, bit a of
         the partner state. */
      int chk;
      if (state2 == t->s4) {
        Jint = t->J;
        chk = t->s2;
      } else if (state2 == t->s3) {
        Jint = conj(t->J);
        chk = t->s1;
      } else {
        continue;
      }
      jreal = s ^ mask1;
      if (((jreal & mask1) != 0) != chk) continue;
    }
    j = csr_mpi_find(l1b, dim_p, jreal);
    if (j == 0) {
      (*bad)++;
      continue;
    }
    if (col != NULL) {
      col[m] = j - 1;
      val[m] = Jint;
    }
    m++;
  }
  return m;
}

#ifdef MPI
enum { CSR_ST_OK, CSR_ST_EARLIER, CSR_ST_LIMIT, CSR_ST_ERROR, CSR_ST_PARTNER };
static const char *const csr_st_name[] = { "ok", "earlier", "limit", "error", "partner" };

/* Record the bytes a stage would hold; 0 if they exceed the limit. */
static int csr_mpi_fits(size_t used, size_t bytes, size_t cap, size_t *need) {
  if (used + bytes > *need) *need = used + bytes;
  return used + bytes <= cap;
}

/* Build the block of the k-th partner, p = myrank ^ mask. Every process
   calls this for the same k and mask in the same order, and the two
   processes of a pair perform the same pairwise exchanges whatever *ok is,
   so a failure on one side never leaves the other waiting. */
static void csr_mpi_partner(struct BindStruct *X, const CsrMpiTerm *terms,
                            long int nterms, long unsigned int mask, int k, CsrMpi *M,
                            size_t cap, size_t *used, int *ok, int dbg) {
  const long int n = (long int)X->Check.idim_max;
  const int p = myrank ^ (int)mask;
  const long unsigned int *l1b;
  long unsigned int dim_p = 0;
  long int *rowptr = NULL, *col = NULL, *cmap = NULL, *recvidx = NULL, *sidx = NULL;
  double complex *val = NULL;
  long int nnz = 0, nrecv = 0, nsend = 0, bad = 0, bad2 = 0, i, e;
  long int msg[2], pmsg[2];
  int lok = *ok, aok, paok, why = *ok ? CSR_ST_OK : CSR_ST_EARLIER;
  size_t bytes = 0, need = *used;
  MPI_Status st;

  /* The partner's basis: the kept list if there is one (both processes of a
     pair have it or neither, see mpi_partner_basis.c), else received now. */
  l1b = PartnerBasisList(X, p, &dim_p);
  if (l1b == NULL) {
    if (MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, p, CSR_MPI_TAG,
                     &dim_p, 1, MPI_UNSIGNED_LONG, p, CSR_MPI_TAG, MPI_COMM_WORLD, &st) != 0)
      exitMPI(-1);
    if (MPI_Sendrecv(list_1, (int)(X->Check.idim_max + 1), MPI_UNSIGNED_LONG, p, CSR_MPI_TAG,
                     list_1buf, (int)(dim_p + 1), MPI_UNSIGNED_LONG, p, CSR_MPI_TAG,
                     MPI_COMM_WORLD, &st) != 0)
      exitMPI(-1);
    l1b = list_1buf;
  }
  for (i = 2; lok && i <= (long int)dim_p; i++)
    if (!(l1b[i - 1] < l1b[i])) {
      lok = 0;
      why = CSR_ST_ERROR;
    }

  /* Rows of this process: count, then fill. */
  if (lok) {
    bytes = (size_t)(n + 1) * sizeof(long int) + (size_t)(dim_p + 1) * sizeof(long int);
    if (!csr_mpi_fits(*used, bytes, cap, &need)) {
      lok = 0;
      why = CSR_ST_LIMIT;
    }
  }
  if (lok) {
    rowptr = (long int *)calloc((size_t)n + 1, sizeof(long int));
    cmap = (long int *)calloc((size_t)dim_p + 1, sizeof(long int));
    if (rowptr == NULL || cmap == NULL) {
      lok = 0;
      why = CSR_ST_ERROR;
    }
  }
  if (lok) {
#pragma omp parallel for default(none) reduction(+:bad) private(i) \
  shared(X, terms, l1b, list_1, rowptr) firstprivate(n, nterms, mask, p, dim_p)
    for (i = 0; i < n; i++)
      rowptr[i + 1] = csr_mpi_row(X, terms, nterms, mask, p, l1b, dim_p, list_1[i + 1],
                                  NULL, NULL, &bad);
    for (i = 0; i < n; i++) rowptr[i + 1] += rowptr[i];
    nnz = rowptr[n];
    bytes += (size_t)nnz * (sizeof(long int) + sizeof(double complex));
    if (bad != 0) {
      lok = 0;
      why = CSR_ST_ERROR;
    } else if (!csr_mpi_fits(*used, bytes, cap, &need)) {
      lok = 0;
      why = CSR_ST_LIMIT;
    }
  }
  if (lok) {
    col = (long int *)malloc(sizeof(long int) * (size_t)(nnz > 0 ? nnz : 1));
    val = (double complex *)malloc(sizeof(double complex) * (size_t)(nnz > 0 ? nnz : 1));
    if (col == NULL || val == NULL) {
      lok = 0;
      why = CSR_ST_ERROR;
    }
  }
  if (lok) {
#pragma omp parallel for default(none) reduction(+:bad2) private(i) \
  shared(X, terms, l1b, list_1, rowptr, col, val) firstprivate(n, nterms, mask, p, dim_p)
    for (i = 0; i < n; i++)
      csr_mpi_row(X, terms, nterms, mask, p, l1b, dim_p, list_1[i + 1],
                  col + rowptr[i], val + rowptr[i], &bad2);
    /* Compress the columns to the partner entries in use, ascending. */
    for (e = 0; e < nnz; e++) cmap[col[e]] = 1;
    for (i = 0; i < (long int)dim_p; i++) cmap[i] = cmap[i] ? nrecv++ : -1;
    bytes += (size_t)nrecv * sizeof(long int);
    if (bad2 != 0 || nrecv > INT_MAX) {
      lok = 0;
      why = CSR_ST_ERROR;
    } else if (!csr_mpi_fits(*used, bytes, cap, &need)) {
      lok = 0;
      why = CSR_ST_LIMIT;
    }
  }
  if (lok) {
    recvidx = (long int *)malloc(sizeof(long int) * (size_t)(nrecv > 0 ? nrecv : 1));
    if (recvidx == NULL) {
      lok = 0;
      why = CSR_ST_ERROR;
    }
  }
  if (lok) {
    for (i = 0; i < (long int)dim_p; i++)
      if (cmap[i] >= 0) recvidx[cmap[i]] = i;
    for (e = 0; e < nnz; e++) col[e] = cmap[col[e]];
  }
  free(cmap);
  cmap = NULL;

  /* Tell the partner which of its entries this process needs. */
  msg[0] = lok ? nrecv : 0;
  msg[1] = lok ? 1 : 0;
  if (MPI_Sendrecv(msg, 2, MPI_LONG, p, CSR_MPI_TAG, pmsg, 2, MPI_LONG, p, CSR_MPI_TAG,
                   MPI_COMM_WORLD, &st) != 0)
    exitMPI(-1);
  if (msg[1] && pmsg[1]) {
    nsend = pmsg[0];
    aok = (nsend >= 0 && nsend <= INT_MAX);
    if (!aok) {
      why = CSR_ST_ERROR;
    } else if (!csr_mpi_fits(*used, bytes + (size_t)nsend * sizeof(long int), cap, &need)) {
      aok = 0;
      why = CSR_ST_LIMIT;
    }
    if (aok) {
      sidx = (long int *)malloc(sizeof(long int) * (size_t)(nsend > 0 ? nsend : 1));
      aok = (sidx != NULL);
      if (!aok) why = CSR_ST_ERROR;
    }
    if (MPI_Sendrecv(&aok, 1, MPI_INT, p, CSR_MPI_TAG, &paok, 1, MPI_INT, p, CSR_MPI_TAG,
                     MPI_COMM_WORLD, &st) != 0)
      exitMPI(-1);
    if (aok && paok) {
      if (MPI_Sendrecv(recvidx, (int)nrecv, MPI_LONG, p, CSR_MPI_TAG,
                       sidx, (int)nsend, MPI_LONG, p, CSR_MPI_TAG, MPI_COMM_WORLD, &st) != 0)
        exitMPI(-1);
      for (e = 0; e < nsend; e++)
        if (sidx[e] < 0 || sidx[e] >= n) {
          lok = 0;
          why = CSR_ST_ERROR;
        }
    } else {
      if (aok) why = CSR_ST_PARTNER;
      lok = 0;
    }
  } else {
    if (msg[1]) why = CSR_ST_PARTNER;
    lok = 0;
  }
  free(recvidx);

  if (lok) {
    CsrBlock *b = &M->blk[k];
    if (nnz > 0) {
      long int *c2 = (long int *)realloc(col, sizeof(long int) * (size_t)nnz);
      double complex *v2 = (double complex *)realloc(val, sizeof(double complex) * (size_t)nnz);
      if (c2 != NULL) col = c2;
      if (v2 != NULL) val = v2;
    }
    b->nrow = n;
    b->ncol = nrecv;
    b->nnz = nnz;
    b->rowptr = rowptr;
    b->col = col;
    b->val = val;
    M->partner[k] = p;
    M->nrecv[k] = nrecv;
    M->nsend[k] = nsend;
    M->sendidx[k] = sidx;
    *used += (size_t)(n + 1) * sizeof(long int) +
             (size_t)nnz * (sizeof(long int) + sizeof(double complex)) +
             (size_t)nsend * sizeof(long int);
  } else {
    free(rowptr);
    free(col);
    free(val);
    free(sidx);
  }
  if (dbg)
    fprintf(stderr, "CSRDBG rank=%d stage=%d partner=%d need=%zu used=%zu status=%s\n",
            myrank, k, p, need, *used, csr_st_name[why]);
  *ok = lok;
}
#endif /* MPI */

int CsrMpiBuild(struct BindStruct *X, size_t cap_bytes, CsrMpi *M) {
  TraceHamCsr t;
  long int n = (long int)X->Check.idim_max;
  CsrMpiTerm *terms = NULL;
  long unsigned int *masks = NULL;
  long int nterms = 0;
  int nmask = 0;
  size_t used = 0;
  int ok = 1;
  const int dbg = csr_mpi_debug();

  memset(M, 0, sizeof(*M));
  /* TraceHamCollect allocates two row arrays of n+1 longs and enumerates the
     Hamiltonian before it compares the full size with the limit: skip it when
     even these arrays exceed the limit. */
  if ((size_t)(n + 1) > cap_bytes / (2 * sizeof(long int))) ok = 0;
  else if (!TraceHamCollect(X, cap_bytes, -1, &t)) ok = 0;

  if (ok) {
    /* Keep rowptr/colidx/val only: drop the trace-kernel scratch and the raw
       (pre-merge) capacity of colidx/val. */
    int d;
    free(t.y);
    t.y = NULL;
    for (d = 0; d < 3; d++) {
      free(t.diag[d]);
      t.diag[d] = NULL;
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
    used = (size_t)(t.n + 1) * sizeof(long int) +
           (size_t)t.nnz * (sizeof(long int) + sizeof(double complex));
    if (used > cap_bytes) ok = 0;
  }
  /* The term list and the partner masks are global data; a failed
     allocation is agreed below, so every process walks the same stages. */
  if (!csr_mpi_collect(X, &terms, &nterms)) ok = 0;
  else if (!csr_mpi_masks(terms, nterms, &masks, &nmask)) ok = 0;
  if (dbg) fprintf(stderr, "CSRDBG rank=%d self used=%zu ok=%d\n", myrank, used, ok);

  /* The partner blocks are built pairwise: start them only if every process
     has its in-process block (one agreement, all processes). */
  if (!csr_mpi_all(ok)) {
    free(terms);
    free(masks);
    CsrMpiFree(M);
    return 0;
  }

#ifdef MPI
  if (nmask > 0) {
    long int nsend_all = 0, nrecv_all = 0;
    size_t need;
    int k;

    /* Collective; afterwards PartnerBasisList() may give the partners' lists. */
    PartnerBasisPrepare(X);

    M->partner = (int *)calloc((size_t)nmask, sizeof(int));
    M->blk = (CsrBlock *)calloc((size_t)nmask, sizeof(CsrBlock));
    M->nrecv = (long int *)calloc((size_t)nmask, sizeof(long int));
    M->nsend = (long int *)calloc((size_t)nmask, sizeof(long int));
    M->sendidx = (long int **)calloc((size_t)nmask, sizeof(long int *));
    if (M->partner == NULL || M->blk == NULL || M->nrecv == NULL || M->nsend == NULL ||
        M->sendidx == NULL) {
      ok = 0;
    } else {
      M->npart = nmask;
    }
    /* Every process walks all partners in ascending mask order, also after
       a failure (stage k pairs r with r ^ masks[k]). */
    for (k = 0; k < nmask; k++)
      csr_mpi_partner(X, terms, nterms, masks[k], k, M, cap_bytes, &used, &ok, dbg);

    need = used;
    if (ok) {
      for (k = 0; k < nmask; k++) {
        /* One message per partner and direction (MPI counts are int). */
        if (M->nsend[k] > INT_MAX || M->nrecv[k] > INT_MAX) ok = 0;
        nsend_all += M->nsend[k];
        nrecv_all += M->nrecv[k];
      }
      need = used + (size_t)(nsend_all + nrecv_all) * sizeof(double complex);
      if (need > cap_bytes) ok = 0;
    }
    if (ok) {
      M->sendbuf = (double complex *)malloc(sizeof(double complex) *
                                            (size_t)(nsend_all > 0 ? nsend_all : 1));
      M->recvbuf = (double complex *)malloc(sizeof(double complex) *
                                            (size_t)(nrecv_all > 0 ? nrecv_all : 1));
      /* Bookkeeping of the non-blocking exchange (O(npart)). */
      M->sendoff = (long int *)malloc(sizeof(long int) * (size_t)nmask);
      M->recvoff = (long int *)malloc(sizeof(long int) * (size_t)nmask);
      M->req = (MPI_Request *)malloc(sizeof(MPI_Request) * 2 * (size_t)nmask);
      if (M->sendbuf == NULL || M->recvbuf == NULL || M->sendoff == NULL ||
          M->recvoff == NULL || M->req == NULL) {
        ok = 0;
      } else {
        long int offs = 0, offr = 0;
        for (k = 0; k < nmask; k++) {
          M->sendoff[k] = offs;
          M->recvoff[k] = offr;
          offs += M->nsend[k];
          offr += M->nrecv[k];
        }
      }
    }
    if (dbg) fprintf(stderr, "CSRDBG rank=%d buffers need=%zu ok=%d\n", myrank, need, ok);
  }
#endif
  free(terms);
  free(masks);

  if (ok && csr_mpi_test_fail_here()) ok = 0;
  if (!ok) {
    CsrMpiFree(M);
    return 0;
  }
  return 1;
}

/* tmp_v0 += B x (x 0-based for the columns; tmp_v0, tmp_v1 1-based for the
   rows); returns sum_i conj(tmp_v1[i]) (B x)_i. */
static double complex csr_mpi_block(const CsrBlock *b, const double complex *x,
                                    double complex *tmp_v0, const double complex *tmp_v1) {
  const long int n = b->nrow;
  const long int *rowptr = b->rowptr;
  const long int *col = b->col;
  const double complex *val = b->val;
  double complex prdct = 0.0;
  long int i;

#pragma omp parallel for default(none) reduction(+:prdct) \
  shared(rowptr, col, val, x, tmp_v0, tmp_v1) firstprivate(n) private(i)
  for (i = 0; i < n; i++) {
    double complex acc = 0.0;
    long int k;
    for (k = rowptr[i]; k < rowptr[i + 1]; k++) {
      acc += val[k] * x[col[k]];
    }
    tmp_v0[i + 1] += acc;
    prdct += conj(tmp_v1[i + 1]) * acc;
  }
  return prdct;
}

double complex CsrMpiApply(const CsrMpi *M, double complex *tmp_v0, double complex *tmp_v1) {
  double complex prdct;
#ifdef MPI
  const int np = M->npart;
  MPI_Request *rreq = NULL, *sreq = NULL;
  int k;

  if (np > 0) {
    rreq = M->req;
    sreq = M->req + np;
    /* 1. Receives from every partner, each into its own segment of recvbuf
       (count 0 included, so both sides of every pair post the same
       messages). */
    for (k = 0; k < np; k++) {
      if (MPI_Irecv(M->recvbuf + M->recvoff[k], (int)M->nrecv[k], MPI_DOUBLE_COMPLEX,
                    M->partner[k], CSR_MPI_APPLY_TAG, MPI_COMM_WORLD, &rreq[k]) != MPI_SUCCESS)
        exitMPI(-1);
    }
    /* 2. Pack this process's values for each partner into its own segment of
       sendbuf and send them. A segment is not touched again before the
       Waitall below. */
    for (k = 0; k < np; k++) {
      const long int ns = M->nsend[k];
      const long int *idx = M->sendidx[k];
      double complex *sb = M->sendbuf + M->sendoff[k];
      long int m;
#pragma omp parallel for default(none) shared(sb, idx, tmp_v1) firstprivate(ns) private(m)
      for (m = 0; m < ns; m++) sb[m] = tmp_v1[idx[m] + 1];
      if (MPI_Isend(sb, (int)ns, MPI_DOUBLE_COMPLEX, M->partner[k], CSR_MPI_APPLY_TAG,
                    MPI_COMM_WORLD, &sreq[k]) != MPI_SUCCESS)
        exitMPI(-1);
    }
  }
#endif

  /* 3. In-process block A_self (its columns are this process's vector),
     while the messages are in flight. */
  prdct = csr_mpi_block(&M->self, tmp_v1 + 1, tmp_v0, tmp_v1);

#ifdef MPI
  if (np > 0) {
    /* 4. Each partner block as soon as its values are there. The blocks are
       applied one after the other (each one parallel over its rows), so no
       two threads add to the same element of tmp_v0. */
    int done;
    for (done = 0; done < np; done++) {
      if (MPI_Waitany(np, rreq, &k, MPI_STATUS_IGNORE) != MPI_SUCCESS || k == MPI_UNDEFINED)
        exitMPI(-1);
      prdct += csr_mpi_block(&M->blk[k], M->recvbuf + M->recvoff[k], tmp_v0, tmp_v1);
    }
    /* 5. Every send is complete before sendbuf is packed again. */
    if (MPI_Waitall(np, sreq, MPI_STATUSES_IGNORE) != MPI_SUCCESS) exitMPI(-1);
  }
#endif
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
  free(M->sendbuf);
  free(M->recvbuf);
  free(M->sendoff);
  free(M->recvoff);
#ifdef MPI
  free(M->req);
#endif
  memset(M, 0, sizeof(*M));
}
