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
 * @file mpi_partner_basis.c
 * @brief Basis lists of partner processes for the canonical S=1/2 Spin model
 *
 * With MPI, the sites Nsite..NsiteMPI-1 are distributed over processes: the
 * bits of the rank are the spins on those sites (rank bit for site i is
 * Tpow[i]).  CheckMPI() lowers Nup and Ndown of each process by the number of
 * up and down spins in its rank, and sz() then builds list_1 from the local
 * Nsite, Nup and Ndown only.  The basis list of a process is therefore fixed
 * by the number of up spins in its rank, popcount(rank).
 *
 * An off-diagonal term that touches inter-process sites connects this
 * process with a partner whose popcount differs by 0 (both sites in the
 * inter-process region, Sz conserved there) or by +-1 (one site there).
 * The partner's list is then this process's own list_1, or one of two lists
 * received once per basis.  The H|v> routines use them instead of receiving
 * idim_max and list_1 with every product, which removes one third of the
 * transferred data (8 of 24 bytes per state).
 *
 * The lists are rebuilt after every call of sz() (iBasisGeneration), e.g.
 * for the excited-state basis of a spectrum calculation.
 * HPHI_MPI_NOBASISCACHE=1 disables the lists; every routine then falls back
 * to the exchange with each product.
 *
 * Consistency: PartnerBasisPrepare() is collective and is called from the
 * H|v> driver, which all processes enter together.  Whether
 * PartnerBasisList() returns a list depends only on state that is the same
 * on every process (the flag, the generation) and on popcounts, and for a
 * pair of partners it returns a list on both sides or on neither (a process
 * with a partner of popcount +1 has a 0 bit and therefore received the +1
 * list, and the partner has a 1 bit and received the -1 list).  Both
 * partners therefore skip, or both perform, the list exchange.
 */
#ifdef MPI
#include "mpi.h"
#endif
#include <stdio.h>
#include <stdlib.h>
#include "Common.h"
#include "global.h"
#include "wrapperMPI.h"
#include "mpi_partner_basis.h"

#ifdef MPI
static int basis_valid = 0;
static long unsigned int basis_generation = 0;
/* [0]: partner with one up spin fewer in its rank, [1]: one more */
static long unsigned int *partner_list[2] = {NULL, NULL};
static long unsigned int partner_idim[2] = {0, 0};
static int basis_reported = 0;
/* generation for which keeping the lists failed (no retry until sz() runs again) */
static int basis_failed = 0;
static long unsigned int basis_failed_generation = 0;

static void partner_basis_release(void) {
  int c;
  for (c = 0; c < 2; c++) {
    free(partner_list[c]);
    partner_list[c] = NULL;
    partner_idim[c] = 0;
  }
  basis_valid = 0;
}

static int bit_count(unsigned int x) {
  int n = 0;
  while (x) { n += (int)(x & 1u); x >>= 1; }
  return n;
}
#endif

/**
 * @brief Receive the basis lists of the neighbouring popcount classes.
 * Collective over MPI_COMM_WORLD. Does nothing when the lists are disabled,
 * not applicable, or already built for the current basis.
 * @return 0 (the caller falls back to the exchange when no list is kept)
 */
int PartnerBasisPrepare(struct BindStruct *X) {
#ifdef MPI
  int isite, c, have[2] = {0, 0}, fail = 0, ierr;
  long unsigned int idim_buf, *dst;
  MPI_Status status;

  if (nproc == 1 || iFlgMPIBasisCache == 0 ||
      X->Def.iCalcModel != Spin || X->Def.iFlgGeneralSpin != FALSE) {
    if (basis_valid) partner_basis_release();
    return 0;
  }
  if (basis_valid && basis_generation == iBasisGeneration) return 0;
  if (basis_failed && basis_failed_generation == iBasisGeneration) return 0;
  partner_basis_release();

  for (isite = (int)X->Def.Nsite; isite < (int)X->Def.NsiteMPI; isite++) {
    int mask = (int)X->Def.Tpow[isite];
    int origin = myrank ^ mask;
    c = (myrank & mask) ? 0 : 1;

    ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                        &idim_buf, 1, MPI_UNSIGNED_LONG, origin, 0,
                        MPI_COMM_WORLD, &status);
    if (ierr != 0) exitMPI(-1);
    dst = list_1buf;
    if (!have[c] && !fail) {
      partner_list[c] = (long unsigned int *)malloc(sizeof(long unsigned int) * (idim_buf + 1));
      if (partner_list[c] == NULL) fail = 1;
      else dst = partner_list[c];
    }
    ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                        dst, idim_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                        MPI_COMM_WORLD, &status);
    if (ierr != 0) exitMPI(-1);
    if (dst != list_1buf) {
      partner_idim[c] = idim_buf;
      have[c] = 1;
    }
  }

  if (SumMPI_i(fail) != 0) {
    partner_basis_release();
    basis_failed = 1;
    basis_failed_generation = iBasisGeneration;
    fprintf(stdoutMPI, "  MPI : not enough memory to keep the basis lists of partner processes;"
                       " they are sent with every H|v>.\n");
    return 0;
  }
  basis_valid = 1;
  basis_generation = iBasisGeneration;
  if (!basis_reported) {
    double mb = (double)(partner_idim[0] + partner_idim[1] + 2) * sizeof(long unsigned int) / 1.0e6;
    fprintf(stdoutMPI, "  MPI : basis lists of partner processes are kept in memory"
                       " (%.1f MB on process 0); set HPHI_MPI_NOBASISCACHE=1 to send them"
                       " with every H|v> instead.\n", mb);
    basis_reported = 1;
  }
#endif
  return 0;
}

/**
 * @brief Basis list of the partner process @p origin, if it is known here.
 * @param[out] idim number of states of the partner (valid when non-NULL)
 * @return 1-based list (like list_1), or NULL: the caller must then receive
 *         idim and list_1 from the partner as before.
 */
const long unsigned int *PartnerBasisList(struct BindStruct *X, int origin,
                                          long unsigned int *idim) {
#ifdef MPI
  int d;
  if (!basis_valid || basis_generation != iBasisGeneration) return NULL;
  d = bit_count((unsigned int)origin) - bit_count((unsigned int)myrank);
  if (d == 0) {
    *idim = X->Check.idim_max;
    return list_1;
  }
  if (d == -1 || d == 1) {
    *idim = partner_idim[(d + 1) / 2];
    return partner_list[(d + 1) / 2];
  }
#endif
  return NULL;
}
