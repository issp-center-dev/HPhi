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
#include "struct.h"

/**
 * @file mltply_csr_mpi.h
 *
 * MatvecMode 1 with several MPI processes: the stored Hamiltonian of one
 * process, split into
 *   - self: the block of terms inside this process (rows and columns are this
 *     process's basis states; the diagonal list_Diagonal is in it), and
 *   - blk[p]: one block per partner process partner[p], whose columns index
 *     the packed vector received from that partner.
 * For now the partner blocks hold the off-diagonal terms with exactly one
 * site on the process bits (Exchange and InterAll of the canonical S=1/2
 * Spin model); partner[p] = myrank ^ Tpow[u] for that site u. The partners
 * are ordered by u, which is the same order on every process, so a blocking
 * pairwise exchange in that order cannot deadlock. Every process has the
 * same number of partners (one per distinct u), also when it has no state.
 * Such a term always flips the spin on u, so its partner is never the
 * process itself.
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
} CsrMpi;

/**
 * An off-diagonal term with one site on the process bits, written as
 * child_general_int_spin_MPIsingle() takes it:
 *   J c^dag_{a,s1} c_{a,s2} c^dag_{u,s3} c_{u,s4} + h.c.,
 * a in the process (a < Nsite), u on the process bits (u >= Nsite).
 */
typedef struct {
  int a, s1, s2;
  int u, s3, s4;
  double complex J;
} CsrMpiOneSite;

/**
 * Classify ExchangeCoupling[i] (canonical S=1/2 Spin, more than one process).
 * Returns the number of its sites on the process bits (0, 1 or 2); for 1 it
 * fills *t as mltplyHalfSpin() passes the term to
 * child_general_int_spin_MPIsingle().
 */
int CsrMpiExchangeAcross(const struct BindStruct *X, unsigned int i, CsrMpiOneSite *t);

/**
 * Classify the Hermitian pair InterAll_OffDiagonal[i], [i + 1] (i even;
 * canonical S=1/2 Spin, more than one process). Returns 0 if no site of the
 * pair is on the process bits, 1 if the pair is a spin exchange with one
 * site there (then *t is the row mltplyHalfSpin() passes to
 * child_general_int_spin_MPIsingle()), and 2 for anything else (two sites on
 * the process bits, or a shape that is not a two-site spin exchange), which
 * the stored matrix does not support.
 */
int CsrMpiInterAllAcross(const struct BindStruct *X, unsigned int i, CsrMpiOneSite *t);

/**
 * Build the stored matrix of this process into M (M is overwritten; it need
 * not be initialized). Collective: every process must call it (the partner
 * blocks exchange basis lists and column indices pairwise, after one
 * agreement over the processes on the in-process block). The caller still
 * agrees on the result. Returns 1 on success, 0 if it would exceed
 * cap_bytes (in-process block, partner blocks, index lists and
 * communication buffers together) or an allocation failed (M is then freed
 * and zeroed). Clobbers the global v0 and v1 (makeHam() sets them to 1).
 * Test hook: with more than one process, HPHI_MATVEC_CSR_TEST_FAIL_RANK=r
 * makes the build on process r return 0.
 */
int CsrMpiBuild(struct BindStruct *X, size_t cap_bytes, CsrMpi *M);

/**
 * tmp_v0 += H tmp_v1 (1-based vectors of this process) with the stored
 * matrix. Returns this process's part of <tmp_v1|H|tmp_v1>; the caller sums it
 * over the processes (SumMPI_dc), as MatvecMode 0 does.
 */
double complex CsrMpiApply(const CsrMpi *M, double complex *tmp_v0, double complex *tmp_v1);

/** Free everything M owns and zero it. Safe on a zeroed M and twice. */
void CsrMpiFree(CsrMpi *M);

#endif /* HPHI_MLTPLY_CSR_MPI_H */
