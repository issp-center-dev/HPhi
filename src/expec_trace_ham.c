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
 * @file expec_trace_ham.c
 *
 * Phase-3c Task 2: two-pass CSR Hamiltonian collector (see expec_trace_ham.h).
 *
 * The collector installs a static counting sink, then a static fill sink, into
 * the global hamCollectSink hook and runs makeHam() twice in
 * HAM_SINK_TRACE_COLLECT mode:
 *   pass 1 (count): per-row raw-entry counts, prefix-summed in place to rowptr;
 *   pass 2 (fill):  each streamed (irow, jcol, val) written into its row
 *                   segment through a per-row cursor.
 * Each row segment is then stably sorted by column (insertion sort < 16
 * entries, else a bottom-up stable merge sort over the one k_max-sized
 * workspace per OpenMP thread; rows are sorted in parallel), adjacent
 * duplicates are summed, exact zeros (streamed for annihilated states, or left
 * by cancellation) are dropped, and the surviving entries are
 * forward-compacted so colidx/val hold the merged matrix with rowptr[n]==nnz.
 *
 * The sink hook and iHamSinkMode are saved on entry and restored on EVERY exit
 * path (success, gate demotion, injected/real allocation failure), so a
 * caller's dense-mode state is never left corrupted.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <stdint.h>
#include <limits.h>
#include <assert.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "struct.h"
#include "global.h"
#include "DefCommon.h"
#include "hamstore.h"
#include "makeHam.h"
#include "wrapperMPI.h"
#include "expec_trace_ham.h"
#include "expec_energy_flct.h"

/* ------------------------------------------------------------------ *
 *  File-local collector state (shared with the two static sinks).
 *  TraceHamCollect() runs the two makeHam() passes one after the other, so
 *  a single set of module globals is sufficient; the collector is not
 *  re-entrant, matching every other makeHam()-driven code path.
 *  Inside a pass, makeHam() may call the sinks from several OpenMP threads
 *  (loops over the basis states j). A single term maps distinct states to
 *  distinct rows, so two threads never hit the same row within one loop and
 *  each row still receives its entries in the serial order; the atomics in
 *  the sinks only keep the counts and slots exact if that ever fails.
 * ------------------------------------------------------------------ */
static long int         g_n;         /* matrix dimension (idim_max)          */
static long int        *g_rowptr;    /* counts -> prefix-sum offsets, n+1     */
static long int        *g_cursor;    /* per-row fill cursors, n+1             */
static long int        *g_colidx;    /* raw then merged column indices        */
static double complex  *g_val;       /* raw then merged values                */
static int              g_overflow;  /* set if a per-row count overflows      */

/* One sort-workspace entry: a (column, value) pair kept together so the
 * stable merge sort permutes both arrays in lockstep. */
typedef struct { long int col; double complex val; } TraceEnt;

/* Number of sort workspaces: one k_max-sized slice per OpenMP thread, so the
 * per-row sort/merge runs in parallel. The gate and the allocation both use
 * it, so they always agree. */
static long int trace_n_ws(void) {
#ifdef _OPENMP
  int t = omp_get_max_threads();
  return t > 0 ? (long int)t : 1;
#else
  return 1;
#endif
}

/* Counting sink: bump the raw entry count of row `irow` (1-based).
 * An exact zero is dropped before anything else (both sinks do the same, so
 * the passes stay consistent): makeHam() streams a zero element, with a stale
 * or unset row index, whenever a term annihilates the basis state, and those
 * would otherwise be stored as explicit zeros or trip the range check. */
static void trace_flag_overflow(void) {
#pragma omp atomic write
  g_overflow = 1;
}

static void trace_count_sink(long int irow, long int jcol, double complex val) {
  long int cur;
  (void)jcol;
  if (val == 0.0) return;
  if (irow < 1 || irow > g_n) { trace_flag_overflow(); return; }
#pragma omp atomic read
  cur = g_rowptr[irow];
  /* Far below LONG_MAX, so concurrent increments cannot overflow. */
  if (cur >= LONG_MAX / 2) { trace_flag_overflow(); return; }
#pragma omp atomic update
  g_rowptr[irow]++;
}

/* Fill sink: append (jcol, val) into row `irow`'s segment (0-based column).
 * Bounded exactly like trace_count_sink: an out-of-range irow, or a cursor
 * that has already reached the row's segment end g_rowptr[irow] (the
 * end-offset representation after the pass-1 prefix sum), means pass 2 is
 * emitting MORE entries for this row than pass 1 counted -- a pass-1/pass-2
 * divergence. Flag g_overflow and drop the write rather than clobber the next
 * row's segment; TraceHamCollect() checks the flag after pass 2 and demotes,
 * exactly like the pass-1 overflow path. O(1), allocation-free. */
static void trace_fill_sink(long int irow, long int jcol, double complex val) {
  long int pos;
  if (val == 0.0) return;
  if (irow < 1 || irow > g_n) { trace_flag_overflow(); return; }
  /* Claim a slot first: each slot goes to exactly one call, and a cursor
     pushed past the segment end is caught by the end-of-pass check. */
#pragma omp atomic capture
  pos = g_cursor[irow]++;
  if (pos >= g_rowptr[irow]) { trace_flag_overflow(); return; }
  g_colidx[pos] = jcol - 1;
  g_val[pos] = val;
}

/* ------------------------------------------------------------------ *
 *  Checked byte arithmetic (mirrors phase-3b's guards).
 * ------------------------------------------------------------------ */
static int checked_bytes(uintmax_t a, uintmax_t b, size_t *out) {
  if (a != 0 && b > UINTMAX_MAX / a) return 0;
  uintmax_t r = a * b;
  if (r > SIZE_MAX) return 0;
  *out = (size_t)r;
  return 1;
}

static int add_size(size_t *acc, size_t add) {
  if (*acc > SIZE_MAX - add) return 0;
  *acc += add;
  return 1;
}

size_t TraceHamGatedBytes(long int n, long int nnz_raw, long int k_max,
                          int n_diag) {
  size_t total = 0, t;
  uintmax_t np1 = (uintmax_t)n + 1u;
  uintmax_t nnz = (uintmax_t)nnz_raw;
  uintmax_t nn  = (uintmax_t)n;
  uintmax_t nd  = (uintmax_t)(n_diag > 0 ? n_diag : 0);
  size_t km;
  /* One merge-workspace element is a whole TraceEnt (the type the actual
     alloc at Alloc 4 uses); NOT the bare sizeof(long int)+sizeof(double
     complex) sum, which undercounts on any ABI that pads TraceEnt (equal on
     LP64, but the gate must match the real allocation on every ABI). */
  uintmax_t ws_elem = (uintmax_t)sizeof(TraceEnt);

  /* rowptr */
  if (!checked_bytes(np1, sizeof(long int), &t) || !add_size(&total, t)) return SIZE_MAX;
  /* cursors */
  if (!checked_bytes(np1, sizeof(long int), &t) || !add_size(&total, t)) return SIZE_MAX;
  /* colidx */
  if (!checked_bytes(nnz, sizeof(long int), &t) || !add_size(&total, t)) return SIZE_MAX;
  /* val */
  if (!checked_bytes(nnz, sizeof(double complex), &t) || !add_size(&total, t)) return SIZE_MAX;
  /* y */
  if (!checked_bytes(nn, sizeof(double complex), &t) || !add_size(&total, t)) return SIZE_MAX;
  /* diagonal coefficient arrays: n_diag * n * sizeof(double) */
  {
    size_t nd_n;
    if (!checked_bytes(nd, nn, &nd_n)) return SIZE_MAX;
    if (!checked_bytes((uintmax_t)nd_n, sizeof(double), &t) || !add_size(&total, t)) return SIZE_MAX;
  }
  /* sort workspace: n_ws * k_max * sizeof(TraceEnt) (see ws_elem above) */
  if (!checked_bytes((uintmax_t)k_max, (uintmax_t)trace_n_ws(), &km)) return SIZE_MAX;
  if (!checked_bytes((uintmax_t)km, ws_elem, &t) || !add_size(&total, t)) return SIZE_MAX;

  return total;
}

/* ------------------------------------------------------------------ *
 *  Frozen per-model number of diagonal coefficient arrays (design §3b).
 * ------------------------------------------------------------------ */
static int trace_model_n_diag(int iCalcModel) {
  switch (iCalcModel) {
    case Hubbard:
    case HubbardNConserved:
    case Kondo:
    case KondoNConserved:
    case tJ:
    case tJNConserved:
    case HubbardGC:
    case KondoGC:
    case tJGC:
      return 3;      /* D(k), N(k), S(k) */
    case SpinGC:
      return 1;      /* S(k) */
    case Spin:
    default:
      return 0;      /* canonical Spin (and any ineligible model) */
  }
}
/* NOTE: TraceModelEnergySupported() (declared in expec_trace_ham.h) is the
   POSITIVE supported-model predicate that pairs with this table. It is DEFINED
   in src/expec_trace.c (next to its sole caller TraceBuildPlan), not here,
   only so the minimal test/unit/expec_trace_map_check.c -- which links
   expec_trace.c but deliberately NOT this heavy TU (makeHam/expec_energy_flct
   closure) -- resolves the symbol without pulling that closure in. Its
   whitelist MUST stay in sync with this switch: every model handled as a real
   (non-default) case above, PLUS canonical Spin, is supported. */

/* ------------------------------------------------------------------ *
 *  Gated allocator: allocation number *nalloc (0-based) fails when it
 *  equals fail_at, driving the demotion path from the unit test.
 * ------------------------------------------------------------------ */
static void *galloc(size_t sz, int *nalloc, int fail_at) {
  int idx = (*nalloc)++;
  if (idx == fail_at) return NULL;
  if (sz == 0) sz = 1;
  return malloc(sz);
}

/* Stable insertion sort of a (col,val) segment. */
static void insertion_seg(long int *col, double complex *v, long int len) {
  long int i, j;
  for (i = 1; i < len; i++) {
    long int c = col[i];
    double complex val = v[i];
    j = i - 1;
    while (j >= 0 && col[j] > c) {
      col[j + 1] = col[j];
      v[j + 1] = v[j];
      j--;
    }
    col[j + 1] = c;
    v[j + 1] = val;
  }
}

/* Bottom-up stable merge sort of a (col,val) segment, ws sized >= len. */
static void merge_sort_seg(long int *col, double complex *v, long int len,
                           TraceEnt *ws) {
  long int width;
  for (width = 1; width < len; width *= 2) {
    long int i;
    for (i = 0; i < len; i += 2 * width) {
      long int lo = i;
      long int mid = (i + width < len) ? i + width : len;
      long int hi = (i + 2 * width < len) ? i + 2 * width : len;
      long int a = lo, b = mid, k = lo;
      while (a < mid && b < hi) {
        if (col[a] <= col[b]) { ws[k].col = col[a]; ws[k].val = v[a]; a++; }
        else                  { ws[k].col = col[b]; ws[k].val = v[b]; b++; }
        k++;
      }
      while (a < mid) { ws[k].col = col[a]; ws[k].val = v[a]; a++; k++; }
      while (b < hi)  { ws[k].col = col[b]; ws[k].val = v[b]; b++; k++; }
      for (k = lo; k < hi; k++) { col[k] = ws[k].col; v[k] = ws[k].val; }
    }
  }
}

/* ------------------------------------------------------------------ *
 *  Fill the energy-family diagonal coefficient arrays (Task 3).
 *
 *  diag[q][i] holds the RAW per-basis quantity for CSR row i (0-based), i.e.
 *  the evaluator's basis index k == i + 1. The SAME per-k helpers the Mode-1
 *  evaluators use are called here, so no algebra is duplicated and the arrays
 *  reproduce expec_energy_flct()'s fluctuation fields under the frozen-table
 *  scalings. Serial (single-threaded), run once after the CSR is built.
 *
 *  Dispatch mirrors expec_energy_flct()'s switch EXACTLY: only iCalcModel ==
 *  HubbardGC uses the GC (bare (k-1)) helper; Hubbard/tJ/tJGC/Kondo/KondoGC
 *  (and the N-conserved variants) use the canonical list_1 helper.
 * ------------------------------------------------------------------ */
static int trace_fill_diag(struct BindStruct *X, long int n, int n_diag,
                            double *diag[3]) {
  long int i;
  if (n_diag == 3) {
    int gc = (X->Def.iCalcModel == HubbardGC);
    double D, N, S;
    for (i = 0; i < n; i++) {
      if (gc) EnergyFlctCoeff_HubbardGC(X, i + 1, &D, &N, &S);
      else if (EnergyFlctCoeff_Hubbard(X, i + 1, &D, &N, &S) != 0) return -1;
      diag[0][i] = D;
      diag[1][i] = N;
      diag[2][i] = S;
    }
  } else if (n_diag == 1) {
    double S;
    for (i = 0; i < n; i++) {
      if (X->Def.iFlgGeneralSpin == TRUE) EnergyFlctCoeff_GeneralSpinGC(X, i + 1, &S);
      else                                EnergyFlctCoeff_HalfSpinGC(X, i + 1, &S);
      diag[0][i] = S;
    }
  }
  return 0;
}

/* Restore the saved sink hook and mode; used on every exit path. */
static void trace_restore_sink(int prev_mode,
                               void (*prev_hook)(long int, long int,
                                                 double complex)) {
  hamCollectSink = prev_hook;
  iHamSinkMode = prev_mode;
}

/* ------------------------------------------------------------------ *
 *  In-process filter (more than one MPI process only).
 *
 *  With several processes the sites >= X->Def.Nsite are the process bits:
 *  makeHam() only knows the in-process bits, so a term that touches such a
 *  site must not reach it (those terms are handled across processes by the
 *  caller). trace_filter_install() swaps the off-diagonal term lists of
 *  X->Def for copies without such terms; trace_filter_restore() puts the
 *  original lists back. Entries are pointer copies (the int rows are shared);
 *  the Hermitian pairs (2i, 2i+1) of EDGeneralTransfer and
 *  InterAll_OffDiagonal, which makeHam() walks as pairs, are kept or dropped
 *  together. The diagonal (list_Diagonal) is untouched.
 * ------------------------------------------------------------------ */
typedef struct {
  int active;
  unsigned int n_ex, n_pl, n_ph, n_tr, n_ia, n_nb, n_an;
  int **ex, **pl, **ph, **tr, **ia, **an;
  double *p_ex, *p_pl, *p_ph;
  double complex *p_tr, *p_ia, *p_an;
  unsigned int *nb;
} TraceFilter;

static int trace_site_out(const struct BindStruct *X, int site) {
  return site >= (int)X->Def.Nsite;
}

static int trace_nbody_out(const struct BindStruct *X, unsigned int term) {
  const struct DefineList *d = &(X->Def);
  unsigned int off = d->NBodyInterAll_Offset[term], k;
  for (k = 0; k < d->NBodyInterAll_N[term]; k++) {
    const int *f = d->NBodyInterAll_Factors[off + k];
    if (trace_site_out(X, f[0]) || trace_site_out(X, f[2])) return 1;
  }
  return 0;
}

/* Filter a list of int rows with a real coefficient; sites in columns c0, c1. */
static int trace_filter_real(const struct BindStruct *X, unsigned int n, int **rows,
                             double *para, int c0, int c1, unsigned int *n_out,
                             int ***rows_out, double **para_out) {
  unsigned int i, m = 0;
  int **r = (int **)malloc(sizeof(int *) * (size_t)(n > 0 ? n : 1));
  double *p = (double *)malloc(sizeof(double) * (size_t)(n > 0 ? n : 1));
  if (r == NULL || p == NULL) { free(r); free(p); return 0; }
  for (i = 0; i < n; i++) {
    if (trace_site_out(X, rows[i][c0]) || trace_site_out(X, rows[i][c1])) continue;
    r[m] = rows[i];
    p[m] = para[i];
    m++;
  }
  *n_out = m;
  *rows_out = r;
  *para_out = p;
  return 1;
}

/* Filter a list of int rows with a complex coefficient. nsite sites are read
   from columns 0, 2, 4, ... (step 2). If pairs != 0, rows (2i, 2i+1) are kept
   or dropped together. If first != 0 the site columns start at 1 (anomalous
   terms: type, site1, spin1, site2, spin2). */
static int trace_filter_cplx(const struct BindStruct *X, unsigned int n, int **rows,
                             double complex *para, int nsite, int first, int pairs,
                             unsigned int *n_out, int ***rows_out,
                             double complex **para_out) {
  unsigned int i, m = 0, step = pairs ? 2u : 1u;
  int **r = (int **)malloc(sizeof(int *) * (size_t)(n > 0 ? n : 1));
  double complex *p = (double complex *)malloc(sizeof(double complex) * (size_t)(n > 0 ? n : 1));
  if (r == NULL || p == NULL) { free(r); free(p); return 0; }
  for (i = 0; i < n; i += step) {
    unsigned int g, gend = (i + step <= n) ? i + step : n;
    int out = 0, s;
    for (g = i; g < gend && !out; g++)
      for (s = 0; s < nsite; s++)
        if (trace_site_out(X, rows[g][first + 2 * s])) { out = 1; break; }
    if (out) continue;
    for (g = i; g < gend; g++) {
      r[m] = rows[g];
      p[m] = para[g];
      m++;
    }
  }
  *n_out = m;
  *rows_out = r;
  *para_out = p;
  return 1;
}

static void trace_filter_restore(struct BindStruct *X, TraceFilter *f) {
  struct DefineList *d = &(X->Def);
  if (!f->active) return;
  free(d->ExchangeCoupling);       free(d->ParaExchangeCoupling);
  free(d->PairLiftCoupling);       free(d->ParaPairLiftCoupling);
  free(d->PairHopping);            free(d->ParaPairHopping);
  free(d->EDGeneralTransfer);      free(d->EDParaGeneralTransfer);
  free(d->InterAll_OffDiagonal);   free(d->ParaInterAll_OffDiagonal);
  free(d->AnomalousTerm);          free(d->ParaAnomalousTerm);
  free(d->NBodyInterAll_OffDiagonalIndex);
  d->NExchangeCoupling = f->n_ex;  d->ExchangeCoupling = f->ex;  d->ParaExchangeCoupling = f->p_ex;
  d->NPairLiftCoupling = f->n_pl;  d->PairLiftCoupling = f->pl;  d->ParaPairLiftCoupling = f->p_pl;
  d->NPairHopping = f->n_ph;       d->PairHopping = f->ph;       d->ParaPairHopping = f->p_ph;
  d->EDNTransfer = f->n_tr;        d->EDGeneralTransfer = f->tr; d->EDParaGeneralTransfer = f->p_tr;
  d->NInterAll_OffDiagonal = f->n_ia; d->InterAll_OffDiagonal = f->ia;
  d->ParaInterAll_OffDiagonal = f->p_ia;
  d->NAnomalousTerm = f->n_an;     d->AnomalousTerm = f->an;     d->ParaAnomalousTerm = f->p_an;
  d->NNBodyInterAll_OffDiagonal = f->n_nb; d->NBodyInterAll_OffDiagonalIndex = f->nb;
  f->active = 0;
}

/* Returns 1 (lists swapped, or nothing to do: one process, or no site is
   mapped to a process, i.e. NsiteMPI == Nsite), 0 on an allocation failure
   (X unchanged). The filter only applies when some sites are mapped to
   processes. */
static int trace_filter_install(struct BindStruct *X, TraceFilter *f) {
  struct DefineList *d = &(X->Def);
  unsigned int n_ex = 0, n_pl = 0, n_ph = 0, n_tr = 0, n_ia = 0, n_an = 0, n_nb = 0, i;
  int **ex = NULL, **pl = NULL, **ph = NULL, **tr = NULL, **ia = NULL, **an = NULL;
  double *p_ex = NULL, *p_pl = NULL, *p_ph = NULL;
  double complex *p_tr = NULL, *p_ia = NULL, *p_an = NULL;
  unsigned int *nb = NULL;
  int ok;

  memset(f, 0, sizeof(*f));
  if (nproc <= 1 || X->Def.NsiteMPI <= X->Def.Nsite) return 1;

  ok = trace_filter_real(X, d->NExchangeCoupling, d->ExchangeCoupling,
                         d->ParaExchangeCoupling, 0, 1, &n_ex, &ex, &p_ex);
  ok = ok && trace_filter_real(X, d->NPairLiftCoupling, d->PairLiftCoupling,
                               d->ParaPairLiftCoupling, 0, 1, &n_pl, &pl, &p_pl);
  ok = ok && trace_filter_real(X, d->NPairHopping, d->PairHopping,
                               d->ParaPairHopping, 0, 1, &n_ph, &ph, &p_ph);
  ok = ok && trace_filter_cplx(X, d->EDNTransfer, d->EDGeneralTransfer,
                               d->EDParaGeneralTransfer, 2, 0, 1, &n_tr, &tr, &p_tr);
  ok = ok && trace_filter_cplx(X, d->NInterAll_OffDiagonal, d->InterAll_OffDiagonal,
                               d->ParaInterAll_OffDiagonal, 4, 0, 1, &n_ia, &ia, &p_ia);
  ok = ok && trace_filter_cplx(X, d->NAnomalousTerm, d->AnomalousTerm,
                               d->ParaAnomalousTerm, 2, 1, 0, &n_an, &an, &p_an);
  if (ok) {
    nb = (unsigned int *)malloc(sizeof(unsigned int) *
                                (size_t)(d->NNBodyInterAll_OffDiagonal > 0 ? d->NNBodyInterAll_OffDiagonal : 1));
    ok = (nb != NULL);
  }
  if (!ok) {
    free(ex); free(p_ex); free(pl); free(p_pl); free(ph); free(p_ph);
    free(tr); free(p_tr); free(ia); free(p_ia); free(an); free(p_an); free(nb);
    return 0;
  }
  for (i = 0; i < d->NNBodyInterAll_OffDiagonal; i++) {
    unsigned int term = d->NBodyInterAll_OffDiagonalIndex[i];
    if (!trace_nbody_out(X, term)) nb[n_nb++] = term;
  }

  f->active = 1;
  f->n_ex = d->NExchangeCoupling;  f->ex = d->ExchangeCoupling;  f->p_ex = d->ParaExchangeCoupling;
  f->n_pl = d->NPairLiftCoupling;  f->pl = d->PairLiftCoupling;  f->p_pl = d->ParaPairLiftCoupling;
  f->n_ph = d->NPairHopping;       f->ph = d->PairHopping;       f->p_ph = d->ParaPairHopping;
  f->n_tr = d->EDNTransfer;        f->tr = d->EDGeneralTransfer; f->p_tr = d->EDParaGeneralTransfer;
  f->n_ia = d->NInterAll_OffDiagonal; f->ia = d->InterAll_OffDiagonal;
  f->p_ia = d->ParaInterAll_OffDiagonal;
  f->n_an = d->NAnomalousTerm;     f->an = d->AnomalousTerm;     f->p_an = d->ParaAnomalousTerm;
  f->n_nb = d->NNBodyInterAll_OffDiagonal; f->nb = d->NBodyInterAll_OffDiagonalIndex;

  d->NExchangeCoupling = n_ex;  d->ExchangeCoupling = ex;  d->ParaExchangeCoupling = p_ex;
  d->NPairLiftCoupling = n_pl;  d->PairLiftCoupling = pl;  d->ParaPairLiftCoupling = p_pl;
  d->NPairHopping = n_ph;       d->PairHopping = ph;       d->ParaPairHopping = p_ph;
  d->EDNTransfer = n_tr;        d->EDGeneralTransfer = tr; d->EDParaGeneralTransfer = p_tr;
  d->NInterAll_OffDiagonal = n_ia; d->InterAll_OffDiagonal = ia; d->ParaInterAll_OffDiagonal = p_ia;
  d->NAnomalousTerm = n_an;     d->AnomalousTerm = an;     d->ParaAnomalousTerm = p_an;
  d->NNBodyInterAll_OffDiagonal = n_nb; d->NBodyInterAll_OffDiagonalIndex = nb;
  return 1;
}

static int trace_ham_collect(struct BindStruct *X, size_t cap_bytes,
                             int fail_alloc_at, TraceHamCsr *csr);

int TraceHamCollect(struct BindStruct *X, size_t cap_bytes,
                    int fail_alloc_at, TraceHamCsr *csr) {
  TraceFilter f;
  int ok;
  if (!trace_filter_install(X, &f)) {
    memset(csr, 0, sizeof(*csr));
    return 0;
  }
  ok = trace_ham_collect(X, cap_bytes, fail_alloc_at, csr);
  trace_filter_restore(X, &f);
  return ok;
}

static int trace_ham_collect(struct BindStruct *X, size_t cap_bytes,
                             int fail_alloc_at, TraceHamCsr *csr) {
  int prev_mode;
  void (*prev_hook)(long int, long int, double complex);
  long int n, nnz_raw, k_max, w;
  int n_diag, nalloc = 0, di;
  size_t want;
  TraceEnt *ws = NULL;
  double complex *y = NULL;
  double *diag[3] = { NULL, NULL, NULL };
  long int r;

  memset(csr, 0, sizeof(*csr));
  n = (long int)X->Check.idim_max;
  n_diag = trace_model_n_diag(X->Def.iCalcModel);

  prev_mode = iHamSinkMode;
  prev_hook = hamCollectSink;

  /* Alloc 0: rowptr (also the per-row counter during pass 1). */
  g_rowptr = (long int *)galloc(sizeof(long int) * (size_t)(n + 1), &nalloc, fail_alloc_at);
  /* Alloc 1: cursors. */
  g_cursor = (long int *)galloc(sizeof(long int) * (size_t)(n + 1), &nalloc, fail_alloc_at);
  if (g_rowptr == NULL || g_cursor == NULL) {
    free(g_rowptr); g_rowptr = NULL;
    free(g_cursor); g_cursor = NULL;
    return 0; /* sink not yet touched; nothing to restore */
  }

  /* -------- Pass 1: count raw entries per row. -------- */
  g_n = n;
  g_overflow = 0;
  for (r = 0; r <= n; r++) g_rowptr[r] = 0;

  iHamSinkMode = HAM_SINK_TRACE_COLLECT;
  hamCollectSink = trace_count_sink;
  if (makeHam(X) != 0) {
    fprintf(stderr, "ERROR (rank %d): the stored Hamiltonian could not be built "
                    "(Hamiltonian re-enumeration failed)\n", myrank);
    trace_restore_sink(prev_mode, prev_hook);
    exitMPI(-1);
  }

  if (g_overflow) {
    trace_restore_sink(prev_mode, prev_hook);
    free(g_rowptr); g_rowptr = NULL;
    free(g_cursor); g_cursor = NULL;
    return 0;
  }

  /* k_max = largest raw row; prefix-sum counts into rowptr end-offsets.
     The prefix sum is guarded exactly like trace_count_sink's per-increment
     LONG_MAX check: a running total that would overflow signed long int is a
     demotion (free, restore sink, return 0), never signed-overflow UB. */
  k_max = 0;
  for (r = 1; r <= n; r++) if (g_rowptr[r] > k_max) k_max = g_rowptr[r];
  g_rowptr[0] = 0;
  for (r = 1; r <= n; r++) {
    if (g_rowptr[r] > LONG_MAX - g_rowptr[r - 1]) {
      trace_restore_sink(prev_mode, prev_hook);
      free(g_rowptr); g_rowptr = NULL;
      free(g_cursor); g_cursor = NULL;
      return 0;
    }
    g_rowptr[r] += g_rowptr[r - 1];
  }
  nnz_raw = g_rowptr[n];

  /* -------- Memory gate. -------- */
  want = TraceHamGatedBytes(n, nnz_raw, k_max, n_diag);
  if (want > cap_bytes) {
    trace_restore_sink(prev_mode, prev_hook);
    free(g_rowptr); g_rowptr = NULL;
    free(g_cursor); g_cursor = NULL;
    return 0;
  }

  /* Alloc 2: colidx.  Alloc 3: val.  Alloc 4: sort workspace.  Alloc 5: y.
     Alloc 6..: the n_diag coefficient arrays. */
  g_colidx = (long int *)galloc(sizeof(long int) * (size_t)nnz_raw, &nalloc, fail_alloc_at);
  g_val    = (double complex *)galloc(sizeof(double complex) * (size_t)nnz_raw, &nalloc, fail_alloc_at);
  {
    /* The gate has bounded n_ws * k_max * sizeof(TraceEnt) unless cap is
       SIZE_MAX; check again so the size can never wrap. */
    size_t ws_n = 0, ws_bytes = 0;
    if (checked_bytes((uintmax_t)k_max, (uintmax_t)trace_n_ws(), &ws_n) &&
        checked_bytes((uintmax_t)ws_n, sizeof(TraceEnt), &ws_bytes)) {
      ws = (TraceEnt *)galloc(ws_bytes, &nalloc, fail_alloc_at);
    } else {
      nalloc++; /* keep the injection numbering of the later allocations */
      ws = NULL;
    }
  }
  y        = (double complex *)galloc(sizeof(double complex) * (size_t)n, &nalloc, fail_alloc_at);
  for (di = 0; di < n_diag; di++) {
    diag[di] = (double *)galloc(sizeof(double) * (size_t)n, &nalloc, fail_alloc_at);
  }
  {
    int alloc_ok = (g_colidx != NULL && g_val != NULL && ws != NULL && y != NULL);
    for (di = 0; di < n_diag; di++) if (diag[di] == NULL) alloc_ok = 0;
    if (!alloc_ok) {
      trace_restore_sink(prev_mode, prev_hook);
      free(g_rowptr); g_rowptr = NULL;
      free(g_cursor); g_cursor = NULL;
      free(g_colidx); g_colidx = NULL;
      free(g_val);    g_val = NULL;
      free(ws);
      free(y);
      for (di = 0; di < 3; di++) free(diag[di]);
      return 0;
    }
  }

  /* Zero the energy-family coefficient arrays (Task 3 fills them). */
  for (di = 0; di < n_diag; di++) {
    memset(diag[di], 0, sizeof(double) * (size_t)n);
  }

  /* -------- Pass 2: fill row segments. -------- */
  for (r = 1; r <= n; r++) g_cursor[r] = g_rowptr[r - 1];
  g_overflow = 0; /* trace_fill_sink raises it on a pass-1/pass-2 divergence */
  hamCollectSink = trace_fill_sink;
  if (makeHam(X) != 0) {
    fprintf(stderr, "ERROR (rank %d): the stored Hamiltonian could not be built "
                    "(Hamiltonian re-enumeration failed)\n", myrank);
    trace_restore_sink(prev_mode, prev_hook);
    exitMPI(-1);
  }

  /* Detect a pass-1/pass-2 divergence rather than trust the counts blindly:
     (1) trace_fill_sink set g_overflow if any row OVER-filled (pass 2 emitted
         more than pass 1 counted) or saw an out-of-range irow; (2) every
         row's cursor must now sit exactly at its segment end g_rowptr[r] --
         a cursor short of the end means pass 2 UNDER-filled that row. Either
         way the CSR would be malformed, so demote (free everything, restore
         the sink) exactly like the pass-1 overflow path. Cheap O(N),
         allocation-free. */
  if (!g_overflow) {
    for (r = 1; r <= n; r++) {
      if (g_cursor[r] != g_rowptr[r]) { g_overflow = 1; break; }
    }
  }
  if (g_overflow) {
    trace_restore_sink(prev_mode, prev_hook);
    free(g_rowptr); g_rowptr = NULL;
    free(g_cursor); g_cursor = NULL;
    free(g_colidx); g_colidx = NULL;
    free(g_val);    g_val = NULL;
    free(ws);
    free(y);
    for (di = 0; di < 3; di++) free(diag[di]);
    return 0;
  }

  /* Sinks no longer needed; restore the caller's dense-mode state. */
  trace_restore_sink(prev_mode, prev_hook);

  /* -------- Per-row stable sort + adjacent-duplicate sum + compaction. --------
     g_cursor now holds the raw END of each row (== raw rowptr). Snapshot the
     raw boundaries there while rowptr is overwritten with merged offsets. */
  for (r = 0; r <= n; r++) g_cursor[r] = g_rowptr[r];
  {
    /* Phase A (parallel over rows): sort each raw segment in place, sum
       adjacent duplicates, drop exact zeros (cancellations), and write the
       merged entries at the start of the same segment; rowptr[r] temporarily
       holds the merged length of row r. Rows are independent, and each thread
       uses its own k_max-sized workspace slice. */
    long int *raw = g_cursor;
    long int *mlen = g_rowptr;
    long int *colall = g_colidx;
    double complex *valall = g_val;
    const long int nrow = n;
    const long int kws = k_max;
#pragma omp parallel shared(raw, mlen, colall, valall, ws)
    {
      TraceEnt *my_ws = ws;
      long int rr;
#ifdef _OPENMP
      my_ws = ws + (size_t)kws * (size_t)omp_get_thread_num();
#endif
#pragma omp for schedule(dynamic, 64)
      for (rr = 1; rr <= nrow; rr++) {
        long int raw_s = raw[rr - 1];
        long int len = raw[rr] - raw_s;
        long int *col = colall + raw_s;
        double complex *v = valall + raw_s;
        long int p = 0, m = 0;
        if (len < 16) insertion_seg(col, v, len);
        else          merge_sort_seg(col, v, len, my_ws);
        while (p < len) {
          long int c = col[p];
          double complex acc = v[p];
          p++;
          while (p < len && col[p] == c) { acc += v[p]; p++; }
          if (acc != 0.0) {
            col[m] = c;
            v[m] = acc;
            m++;
          }
        }
        mlen[rr] = m;
      }
    }
  }
  /* Phase B (serial): prefix-sum the merged lengths and move each row's
     merged entries forward to their final place. The destination of row r
     never lies after its raw start, and rows are moved in increasing order,
     so memmove in this order never overwrites data still to be moved. */
  g_rowptr[0] = 0;
  w = 0;
  for (r = 1; r <= n; r++) {
    long int m = g_rowptr[r];
    long int raw_s = g_cursor[r - 1];
    if (w != raw_s && m > 0) {
      memmove(g_colidx + w, g_colidx + raw_s, sizeof(long int) * (size_t)m);
      memmove(g_val + w, g_val + raw_s, sizeof(double complex) * (size_t)m);
    }
    w += m;
    g_rowptr[r] = w;
  }

  free(ws);
  free(g_cursor); g_cursor = NULL;

  /* Debug invariants. */
  assert(g_rowptr[0] == 0);
#ifndef NDEBUG
  for (r = 1; r <= n; r++) assert(g_rowptr[r] >= g_rowptr[r - 1]);
#endif
  assert(g_rowptr[n] == w);

  /* Fill the energy-family diagonal coefficient arrays (Task 3). */
  if (trace_fill_diag(X, n, n_diag, diag) != 0) {
    free(g_rowptr); g_rowptr = NULL;
    free(g_colidx); g_colidx = NULL;
    free(g_val); g_val = NULL;
    free(y);
    for (di = 0; di < 3; di++) free(diag[di]);
    return 0;
  }

  csr->n = n;
  csr->nnz = w;
  csr->rowptr = g_rowptr;
  csr->colidx = g_colidx;   /* raw capacity retained */
  csr->val = g_val;
  csr->y = y;
  csr->n_diag = n_diag;
  for (di = 0; di < 3; di++) csr->diag[di] = diag[di];

  g_rowptr = NULL;
  g_colidx = NULL;
  g_val = NULL;
  return 1;
}

void TraceHamFree(TraceHamCsr *csr) {
  int di;
  if (csr == NULL) return;
  free(csr->rowptr);
  free(csr->colidx);
  free(csr->val);
  free(csr->y);
  for (di = 0; di < 3; di++) free(csr->diag[di]);
  memset(csr, 0, sizeof(*csr));
}

/* ================================================================== *
 *  Phase-3c Task 4: the streaming energy-family kernel.
 *
 *  For the single eigenstate in the global v1 (== x, 1-based) this
 *    (1) forms y = H.x by a CSR SpMV (row i of y[] from row i of the CSR;
 *        column colidx[k] (0-based) picks x == v1[colidx[k] + 1]);
 *    (2) reduces energy = Re(x^dagger y) and <H^2> = y^dagger y = sum |y_i|^2;
 *    (3) writes the fluctuation-family Phys fields prescribed by the frozen
 *        per-model table from the precomputed csr->diag[] arrays, applying the
 *        SAME scalings expec_energy_flct() applies.
 *
 *  The trace kernel runs in the replicated FullDiag layout (no MPI site
 *  decomposition -- see expec_trace.c), so x and H are wholly rank-local and no
 *  SumMPI is taken; the reductions are the same reproducibility class as the
 *  Mode-1 evaluators. The SpMV writes only csr->y; the field writes touch only
 *  X->Phys. v0 and v1 are never written. Diagonal H(i,i) is a normal CSR entry
 *  and is included in the SpMV automatically; csr->diag[] carry the SEPARATE
 *  energy-family coefficients (D/N/S), never the matrix diagonal.
 * ================================================================== */
int TraceEnergyEvalState(struct BindStruct *X, const TraceHamCsr *csr) {
  long int n, i, k;
  const long int *rowptr, *colidx;
  const double complex *val;
  double complex *y;
  double complex e_acc;
  double var_acc;

  if (X == NULL || csr == NULL) return 1;
  n = csr->n;
  if (n < 0) return 1;
  if (n > 0) {
    if (csr->rowptr == NULL || csr->y == NULL) return 1;
    if (csr->nnz > 0 && (csr->colidx == NULL || csr->val == NULL)) return 1;
  }

  rowptr = csr->rowptr;
  colidx = csr->colidx;
  val = csr->val;
  y = csr->y;

  /* -------- (1) SpMV: y = H.x, per-row dot product (no cross-row accum). --- */
#pragma omp parallel for default(none) \
  shared(rowptr, colidx, val, v1, y) firstprivate(n) private(i, k)
  for (i = 0; i < n; i++) {
    double complex acc = 0.0;
    for (k = rowptr[i]; k < rowptr[i + 1]; k++) {
      acc += val[k] * v1[colidx[k] + 1];
    }
    y[i] = acc;
  }

  /* -------- (2) energy = Re(x^dagger y), var = y^dagger y (== <H^2>). ------ */
  e_acc = 0.0;
  var_acc = 0.0;
#pragma omp parallel for default(none) \
  shared(v1, y) firstprivate(n) private(i) reduction(+:e_acc, var_acc)
  for (i = 0; i < n; i++) {
    e_acc += conj(v1[i + 1]) * y[i];       /* x^dagger y                    */
    var_acc += creal(conj(y[i]) * y[i]);   /* |y_i|^2 (imag part is zero)   */
  }
  X->Phys.energy = creal(e_acc);
  X->Phys.var = var_acc;                   /* store <H^2>; NOT clamped       */

  /* -------- (3) frozen-table fluctuation fields from csr->diag[]. ---------- */
  if (csr->n_diag == 3) {
    /* Hubbard family / HubbardGC: diag[0]=D(k), diag[1]=N(k), diag[2]=S(k). */
    const double *Dc = csr->diag[0], *Nc = csr->diag[1], *Sc = csr->diag[2];
    double sumD = 0.0, sumD2 = 0.0, sumN = 0.0, sumN2 = 0.0, sumS = 0.0, sumS2 = 0.0;
#pragma omp parallel for default(none) shared(v1, Dc, Nc, Sc) firstprivate(n) \
  private(i) reduction(+:sumD, sumD2, sumN, sumN2, sumS, sumS2)
    for (i = 0; i < n; i++) {
      double w = creal(conj(v1[i + 1]) * v1[i + 1]);
      double D = Dc[i], N = Nc[i], S = Sc[i];
      sumD += w * D;   sumD2 += w * D * D;
      sumN += w * N;   sumN2 += w * N * N;
      sumS += w * S;   sumS2 += w * S * S;
    }
    X->Phys.doublon  = sumD;
    X->Phys.doublon2 = sumD2;
    X->Phys.num      = sumN;
    X->Phys.num2     = sumN2;
    X->Phys.Sz       = sumS * 0.5;
    X->Phys.Sz2      = sumS2 * 0.25;
    X->Phys.num_up   = 0.5 * (sumN + sumS);
    X->Phys.num_down = 0.5 * (sumN - sumS);
  } else if (csr->n_diag == 1) {
    /* SpinGC (half or general): diag[0]=S(k); num is the NsiteMPI constant. */
    const double *Sc = csr->diag[0];
    double Ns = (double)X->Def.NsiteMPI;
    double sumS = 0.0, sumS2 = 0.0;
#pragma omp parallel for default(none) shared(v1, Sc) firstprivate(n) \
  private(i) reduction(+:sumS, sumS2)
    for (i = 0; i < n; i++) {
      double w = creal(conj(v1[i + 1]) * v1[i + 1]);
      double S = Sc[i];
      sumS += w * S;   sumS2 += w * S * S;
    }
    X->Phys.doublon  = 0.0;
    X->Phys.doublon2 = 0.0;
    X->Phys.num      = Ns;
    X->Phys.num2     = Ns * Ns;
    X->Phys.Sz       = sumS * 0.5;
    X->Phys.Sz2      = sumS2 * 0.25;
    X->Phys.num_up   = 0.5 * (Ns + sumS);
    X->Phys.num_down = 0.5 * (Ns - sumS);
  } else {
    /* n_diag == 0: canonical Spin -- constant row; num_up/num_down UNWRITTEN
       (frozen table), left stale exactly like expec_energy_flct()'s case Spin. */
    double Ns = (double)X->Def.NsiteMPI;
    double sz = 0.5 * (double)X->Def.Total2SzMPI;
    X->Phys.doublon  = 0.0;
    X->Phys.doublon2 = 0.0;
    X->Phys.num      = Ns;
    X->Phys.num2     = Ns * Ns;
    X->Phys.Sz       = sz;
    X->Phys.Sz2      = sz * sz;
  }

  return 0;
}
