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

#ifndef HPHI_MLTPLY_CSR_MPI_H
#define HPHI_MLTPLY_CSR_MPI_H

#include <complex.h>
#include <stddef.h>
#include <stdlib.h>
#include "struct.h"
#ifdef MPI
#include <mpi.h>
#endif

/**
 * @file mltply_csr_mpi.h
 *
 * MatvecMode 1 with several MPI processes: the stored Hamiltonian of one
 * process, split into
 *   - self: the block of terms inside this process (rows and columns are this
 *     process's basis states; the diagonal list_Diagonal is in it), and
 *   - blk[p]: one block per partner process partner[p], whose columns index
 *     the packed vector received from that partner.
 * The partner blocks hold the off-diagonal terms with one or two sites on
 * the process bits (Exchange and InterAll spin exchanges of the canonical
 * S=1/2 Spin model). A term flips the spins on its process sites, so its
 * partner is partner = myrank ^ mask with mask = Tpow[u] (one site u) or
 * Tpow[u1] + Tpow[u2] (two sites); terms with the same mask share one
 * block. The partners are ordered by ascending mask, which is the same order
 * on every process, and each stage r <-> r ^ mask is a perfect matching, so
 * a blocking pairwise exchange in that order cannot deadlock. Every process
 * has the same partners (one per distinct mask), also when it has no state.
 * Since mask != 0, a partner is never the process itself: no element of a
 * partner block belongs to the in-process block.
 *
 * CsrMpiApply() overlaps the communication with the in-process product: it
 * posts the receives from every partner, packs and sends this process's
 * values to every partner, multiplies the in-process block, and then
 * multiplies each partner block as its values arrive. Each partner has its
 * own segment of sendbuf and recvbuf, and every request is complete when
 * CsrMpiApply() returns.
 *
 * All indices are 0-based; the vectors passed to CsrMpiApply() are 1-based
 * like every other HPhi vector (element i of the block is vector element
 * i + 1).
 */
typedef struct {
  long int nrow, ncol, nnz;
  long int *rowptr;           /* nrow + 1 */
  long int *col;              /* 0-based: own indices in self, packed receive indices in blk[p] */
  double complex *val;
} CsrBlock;

typedef struct {
  CsrBlock self;
  int npart;                  /* number of partner processes */
  int *partner;               /* rank of each partner */
  CsrBlock *blk;              /* B_p for each partner */
  long int *nrecv, *nsend;    /* elements received from / sent to each partner */
  long int **sendidx;         /* indices (0-based) of this process's vector each partner needs */
  double complex *sendbuf;    /* sum of nsend: packed values for each partner, in partner order */
  double complex *recvbuf;    /* sum of nrecv: values received from each partner, in partner order */
  long int *sendoff, *recvoff; /* start of each partner's segment in sendbuf / recvbuf */
#ifdef MPI
  MPI_Request *req;           /* 2 npart: receives, then sends (CsrMpiApply) */
#endif
} CsrMpi;

/**
 * An off-diagonal term with one or two sites on the process bits, written as
 * MatvecMode 0 passes it to child_general_int_spin_MPIsingle() (two == 0) or
 * child_general_int_spin_MPIdouble() (two == 1):
 *   J c^dag_{a,s1} c_{a,s2} c^dag_{u,s3} c_{u,s4} + h.c.
 * One site: a in the process (a < Nsite), u on the process bits. Two sites:
 * a and u both on the process bits (a != u). mask is the partner mask.
 */
typedef struct {
  int a, s1, s2;
  int u, s3, s4;
  int two;
  long unsigned int mask;
  double complex J;
} CsrMpiTerm;

/**
 * Classify ExchangeCoupling[i] (canonical S=1/2 Spin, more than one process).
 * Returns 0 if no site is on the process bits, 1 if one or both are (then
 * *t is the term as mltplyHalfSpin() passes it), 2 if the term is not
 * supported (both sites the same process site).
 */
int CsrMpiExchangeAcross(const struct BindStruct *X, unsigned int i, CsrMpiTerm *t);

/**
 * Classify the Hermitian pair InterAll_OffDiagonal[i], [i + 1] (i even;
 * canonical S=1/2 Spin, more than one process). Returns 0 if no site of the
 * pair is on the process bits, 1 if the pair is a two-site spin exchange
 * with one or both sites [0], [4] there (then *t is the row mltplyHalfSpin()
 * passes to child_general_int_spin_MPIsingle() or _MPIdouble()), and 2 for
 * anything else (an odd last row, sites [0] and [4] equal, a shape that is
 * not a two-site spin exchange that conserves Sz), which the stored matrix
 * does not support.
 */
int CsrMpiInterAllAcross(const struct BindStruct *X, unsigned int i, CsrMpiTerm *t);

/**
 * Build the stored matrix of this process into M (M is overwritten; it need
 * not be initialized). Collective: every process must call it (the partner
 * blocks exchange basis lists and column indices pairwise, after one
 * agreement over the processes on the in-process block). The caller still
 * agrees on the result. Returns 1 on success, 0 if it would exceed
 * cap_bytes (in-process block, partner blocks, index lists and
 * communication buffers together) or an allocation failed (M is then freed
 * and zeroed). Clobbers the global v0 and v1 (makeHam() sets them to 1).
 * Test hook (not a user option): with more than one process,
 * HPHI_MATVEC_CSR_TEST_FAIL_RANK=r makes the build on process r return 0.
 * Diagnostic hook (not a user option): HPHI_MATVEC_CSR_DEBUG=1 makes every
 * process print its byte counts (in-process block, each pairwise stage,
 * buffers) and why a stage failed on stderr, as lines starting "CSRDBG".
 */
int CsrMpiBuild(struct BindStruct *X, size_t cap_bytes, CsrMpi *M);

/**
 * Value of the test hook HPHI_MATVEC_CSR_TEST_FAIL_RANK: the rank r, or -1
 * if the variable is unset, empty or not a full non-negative integer.
 */
static inline int CsrTestFailRank(void) {
  const char *env = getenv("HPHI_MATVEC_CSR_TEST_FAIL_RANK");
  char *end = NULL;
  long r;
  if (env == NULL || *env == '\0') return -1;
  r = strtol(env, &end, 10);
  if (*end != '\0' || r < 0 || r > 2147483647L) return -1;
  return (int)r;
}

/**
 * tmp_v0 += H tmp_v1 (1-based vectors of this process) with the stored
 * matrix. Returns this process's part of <tmp_v1|H|tmp_v1>; the caller sums it
 * over the processes (SumMPI_dc), as MatvecMode 0 does. Collective over the
 * partners when there is more than one process: every process must call it
 * the same number of times (also a process without states). The partner
 * blocks are added in the order their values arrive, so the result can
 * differ from call to call only by the rounding of the sum.
 */
double complex CsrMpiApply(const CsrMpi *M, double complex *tmp_v0, double complex *tmp_v1);

/** Free everything M owns and zero it. Safe on a zeroed M and twice. */
void CsrMpiFree(CsrMpi *M);

#endif /* HPHI_MLTPLY_CSR_MPI_H */
