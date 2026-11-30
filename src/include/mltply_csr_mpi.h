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
 * For now only the in-process block is built (npart == 0).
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
} CsrMpi;

/**
 * Build the stored matrix of this process into M (M is overwritten; it need
 * not be initialized). Not collective: the caller agrees on the result over
 * all processes. Returns 1 on success, 0 if it would exceed cap_bytes or an
 * allocation failed (M is then freed and zeroed). Clobbers the global v0 and
 * v1 (makeHam() sets them to 1).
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
