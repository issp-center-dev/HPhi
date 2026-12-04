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
 * @file mltplyMPIHubbard.c
 *
 * @brief MPI communication functions for Hubbard model Hamiltonian
 *
 * Handles inter-process hopping and interaction terms when sites are
 * distributed across MPI ranks. Uses 2-bit-per-site representation:
 *   bit[2*i] = up-spin occupation, bit[2*i+1] = down-spin occupation
 *   (see CheckMPI.c: SpinNum==1 (binary 01) -> Nup; SpinNum==2 (binary 10) -> Ndown)
 *
 * MPI decomposition for Hubbard:
 * - Local sites: indices 1 to Nsite (enumerated in list_1)
 * - Inter-process sites: indices > Nsite (encoded in myrank)
 * - myrank encodes occupation of inter-process sites
 *
 * Hopping c†_{i,σ} c_{j,σ} between inter-process sites:
 * - Requires state where site j is occupied, site i is empty
 * - After hopping, the occupation pattern changes
 * - New state may belong to different MPI rank
 *
 * Communication pattern:
 * - origin = myrank XOR (mask_i + mask_j)
 *   (XOR flips both occupation bits)
 * - Validity check: site j must be occupied, site i empty
 * - MPI_Sendrecv exchanges data with origin rank
 *
 * Fermion sign:
 * - Computed from bits between sites i and j
 * - bitdiff = |mask_i - 2*mask_j| or |mask_j - 2*mask_i|
 * - sign = SgnBit(myrank & bitdiff) or SgnBit(origin & bitdiff)
 *
 * @author Mitsuaki Kawamura (The University of Tokyo)
 */
#ifdef MPI
#include "mpi.h"
#endif
#include "Common.h"
#include "bitcalc.h"
#include "wrapperMPI.h"
#include "mltplyCommon.h"
#include "mltplyMPIHubbard.h"

/**
 * @brief GC hopping when both sites are inter-process (wrapper)
 *
 * Applies c†_{i1,σ1} c_{i2,σ2} where both sites are in inter-process
 * region. Calls child function and accumulates energy contribution.
 *
 * @param itrans Transfer index in EDGeneralTransfer array [in]
 * @param X BindStruct with transfer parameters [inout]
 * @param tmp_v0 Output vector [out]
 * @param tmp_v1 Input vector [in]
 *
 * @author Mitsuaki Kawamura (The University of Tokyo)
 */
void GC_general_hopp_MPIdouble
(
 unsigned long int itrans,//!<[in] Transfer ID
 struct BindStruct *X,//!<[inout]
 double complex *tmp_v0,//!<[out] Result v0 = H v1
 double complex *tmp_v1//!<[in] v0 = H v1
){
#ifdef MPI
  double complex dam_pr = 0;
  dam_pr = child_GC_general_hopp_MPIdouble(
    X->Def.EDGeneralTransfer[itrans][0], X->Def.EDGeneralTransfer[itrans][1],
    X->Def.EDGeneralTransfer[itrans][2], X->Def.EDGeneralTransfer[itrans][3],
    X->Def.EDParaGeneralTransfer[itrans], X, tmp_v0, tmp_v1);
  X->Large.prdct += dam_pr;
#endif
}/*void GC_general_hopp_MPIdouble*/
/**
@brief Hopping term in Hubbard + GC
When both site1 and site2 are in the inter process region.
@author Mitsuaki Kawamura (The University of Tokyo)
@return fragment of @f$\langle v_1|{\hat H}|v_1\rangle@f$
*/
double complex child_GC_general_hopp_MPIdouble(
  int org_isite1,//!<[in] @f$i_1@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_ispin1,//!<[in] @f$\sigma_1@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_isite2,//!<[in] @f$i_2@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_ispin2,//!<[in] @f$\sigma_2@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  double complex tmp_trans,//!<[in] Transfer @f$t@f$
  struct BindStruct *X,//!< [inout]
  double complex *tmp_v0,//!< [out] Result v0 = H v1
  double complex *tmp_v1 //!< [in] v0 = H v1
) {
#ifdef MPI
  int mask1, mask2, state1, state2, ierr, origin, bitdiff, Fsgn;
  unsigned long int idim_max_buf, j;
  MPI_Status statusMPI;
  double complex trans, dmv, dam_pr;

  mask1 = (int)X->Def.Tpow[2 * org_isite1 + org_ispin1];
  mask2 = (int)X->Def.Tpow[2 * org_isite2 + org_ispin2];
  if (mask2 > mask1) bitdiff = mask2 - mask1 * 2;
  else bitdiff = mask1 - mask2 * 2;
  origin = myrank ^ (mask1 + mask2);

  state1 = origin & mask1;
  state2 = origin & mask2;

  SgnBit((unsigned long int) (origin & bitdiff), &Fsgn); // Fermion sign

  if (state1 == 0 && state2 == mask2) {
    trans = -(double)Fsgn * tmp_trans;
  }/*if (state1 == 0 && state2 == mask2)*/
  else if (state1 == mask1 && state2 == 0) {
    trans = -(double)Fsgn * conj(tmp_trans);
    if (X->Large.mode == M_CORR || X->Large.mode == M_CALCSPEC) trans = 0.0;
  }/*if (state1 == mask1 && state2 == 0)*/
  else return 0.0;

  ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                      &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0, 
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  ierr = MPI_Sendrecv(tmp_v1, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      v1buf,       idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0, 
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  dam_pr = 0.0;
#pragma omp parallel default(none) reduction(+:dam_pr) private(j, dmv) \
firstprivate(idim_max_buf, trans, X) shared(v1buf, tmp_v1, tmp_v0)
  {
    if (X->Large.mode == M_MLTPLY || X->Large.mode == M_CALCSPEC) {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {
        dmv = trans * v1buf[j];
        tmp_v0[j] += dmv;
        dam_pr += conj(tmp_v1[j]) * dmv;
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }/*if (X->Large.mode == M_MLTPLY || X->Large.mode == M_CALCSPEC)*/
    else {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {
        dmv = trans * v1buf[j];
        dam_pr += conj(tmp_v1[j]) * dmv;
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }
  }/*End of parallel region*/
  return (dam_pr);
#else
  return 0.0;
#endif
}/*void GC_general_hopp_MPIdouble*/
/**
@brief Hopping term in Hubbard + MPI
When both site1 and site2 are in the inter process region.
@author Mitsuaki Kawamura (The University of Tokyo)
@return fragment of @f$\langle v_1|{\hat H}|v_1\rangle@f$
*/
double complex child_CisAjt_MPIdouble(
  int org_isite1,//!<[in] @f$i_1@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_ispin1,//!<[in] @f$\sigma_1@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_isite2,//!<[in] @f$i_2@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  int org_ispin2,//!<[in] @f$\sigma_2@f$ of @f$c_{i_1 \sigma_1}^\dagger c_{i_2 \sigma_2}@f$
  double complex tmp_trans,//!<[in] Transfer @f$t@f$
  struct BindStruct *X,//!< [inout]
  double complex *tmp_v0,//!< [out] Result v0 = H v1
  double complex *tmp_v1,//!< [in] v0 = H v1
  double complex *v1buf,//!<[in]
  long unsigned int *list_1_org,//!<[in]
  long unsigned int *list_1buf_org,//!<[in]
  long unsigned int *list_2_1_target,//!<[in]
  long unsigned int *list_2_2_target//!<[in]
) {
#ifdef MPI
  int mask1, mask2, state1, state2, ierr, origin, bitdiff, Fsgn, only_send = 0;
  unsigned long int idim_max_buf, j, ioff;
  MPI_Status statusMPI;
  double complex trans, dmv;

  mask1 = (int) X->Def.Tpow[2 * org_isite1 + org_ispin1];
  mask2 = (int) X->Def.Tpow[2 * org_isite2 + org_ispin2];
  if (mask2 > mask1) bitdiff = mask2 - mask1 * 2;
  else bitdiff = mask1 - mask2 * 2;
  origin = myrank ^ (mask1 + mask2);

  state1 = origin & mask1;
  state2 = origin & mask2;

  SgnBit((unsigned long int) (origin & bitdiff), &Fsgn); // Fermion sign

  if (state1 == 0 && state2 == mask2) {
    trans = -(double) Fsgn * tmp_trans;
  }/*if (state1 == 0 && state2 == mask2)*/
  else if (state1 == mask1 && state2 == 0) {
    trans = -(double) Fsgn * conj(tmp_trans);
    if (X->Large.mode == M_CORR || X->Large.mode == M_CALCSPEC) only_send = 1;
  }/*if (state1 == mask1 && state2 == 0)*/
  else return 0;

  ierr = MPI_Sendrecv(&X->Check.idim_maxOrg, 1, MPI_UNSIGNED_LONG, origin, 0,
                      &idim_max_buf,         1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  ierr = MPI_Sendrecv(list_1_org, X->Check.idim_maxOrg + 1, MPI_UNSIGNED_LONG, origin, 0,
                      list_1buf_org,      idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  ierr = MPI_Sendrecv(tmp_v1, X->Check.idim_maxOrg + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      v1buf,          idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  if (only_send == 1)return 0;
  
  if (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC) {
#pragma omp parallel for default(none) private(j, dmv, ioff) \
  firstprivate(idim_max_buf, trans, X, list_2_1_target, list_2_2_target, list_1buf_org) \
  shared(v1buf, tmp_v0)
    for (j = 1; j <= idim_max_buf; j++){
      if (GetOffComp(list_2_1_target, list_2_2_target, list_1buf_org[j],
                     X->Large.irght, X->Large.ilft, X->Large.ihfbit, &ioff) != TRUE) {
        continue;
      }
      dmv = trans * v1buf[j];
      tmp_v0[ioff] += dmv;
    }/*for (j = 1; j <= idim_max_buf; j++)*/
  }/*if (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC)*/
  else return 0.0;
  
  return 1.0;
#else
  return 0.0;
#endif
}/*void CisAjt_MPIdouble*/
/**
@brief Hopping term in Hubbard + GC
 When only site2 is in the inter process region.
@author Mitsuaki Kawamura (The University of Tokyo)
*/
void GC_general_hopp_MPIsingle(
  unsigned long int itrans,//!<[in] Transfer ID
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
){
#ifdef MPI
  double complex dam_pr=0;
  dam_pr=child_GC_general_hopp_MPIsingle(
    X->Def.EDGeneralTransfer[itrans][0], X->Def.EDGeneralTransfer[itrans][1],
    X->Def.EDGeneralTransfer[itrans][2], X->Def.EDGeneralTransfer[itrans][3],
    X->Def.EDParaGeneralTransfer[itrans], X, tmp_v0, tmp_v1       );
  X->Large.prdct += dam_pr;
#endif
}/*void GC_general_hopp_MPIsingle*/
/**
@brief Hopping term in Hubbard + GC
 When only site2 is in the inter process region.
@return @f$\langle v_1|{\hat H}_{\rm this}|v_1\rangle@f$
@author Mitsuaki Kawamura (The University of Tokyo)
@author Kazuyoshi Yoshimi (The University of Tokyo)
*/
double complex child_GC_general_hopp_MPIsingle(
  int org_isite1,//!<[in] Site 1
  int org_ispin1,//!<[in] Spin 1
  int org_isite2,//!<[in] Site 2
  int org_ispin2,//!<[in] Spin 2
  double complex tmp_trans,//!<[in] Hopping integral
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
) {
#ifdef MPI
  int mask2, state1, state2, ierr, origin, bit2diff, Fsgn;
  unsigned long int idim_max_buf, j, mask1, state1check, bit1diff, ioff;
  MPI_Status statusMPI;
  double complex trans, dmv, dam_pr;
  /*
    Prepare index in the inter PE
  */
  mask2 = (int) X->Def.Tpow[2 * org_isite2 + org_ispin2];
  bit2diff = mask2 - 1;
  origin = myrank ^ mask2;
  state2 = origin & mask2;

  SgnBit((unsigned long int) (origin & bit2diff), &Fsgn); // Fermion sign

  ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                      &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  ierr = MPI_Sendrecv(tmp_v1, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      v1buf,       idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  /*
    Index in the intra PE
  */
  mask1 = X->Def.Tpow[2 * org_isite1 + org_ispin1];

  if (state2 == mask2) {
    trans = -(double) Fsgn * tmp_trans;
    state1check = 0;
  }/*if (state2 == mask2)*/
  else if (state2 == 0) {
    state1check = mask1;
    trans = -(double) Fsgn * conj(tmp_trans);
    if (X->Large.mode == M_CORR|| X->Large.mode == M_CALCSPEC) trans = 0;
  }/*if (state2 != mask2)*/
  else return 0;

  bit1diff = X->Def.Tpow[2 * X->Def.Nsite - 1] * 2 - mask1 * 2;

  dam_pr = 0.0;
#pragma omp parallel default(none) reduction(+:dam_pr) private(j, dmv, state1, Fsgn, ioff) \
  firstprivate(idim_max_buf, trans, X, mask1, state1check, bit1diff) shared(v1buf, tmp_v1, tmp_v0)
  {
    if (X->Large.mode == M_MLTPLY || X->Large.mode == M_CALCSPEC) {
#pragma omp for
      for (j = 0; j < idim_max_buf; j++) {

        state1 = j & mask1;

        if (state1 == state1check) {

          SgnBit(j & bit1diff, &Fsgn);
          ioff = j ^ mask1;

          dmv = (double)Fsgn * trans * v1buf[j + 1];
          tmp_v0[ioff + 1] += dmv;
          dam_pr += conj(tmp_v1[ioff + 1]) * dmv;
        }/*if (state1 == state1check)*/
      }/*for (j = 0; j < idim_max_buf; j++)*/
    }/*if (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC)*/
    else {
#pragma omp for
      for (j = 0; j < idim_max_buf; j++) {

        state1 = j & mask1;

        if (state1 == state1check) {

          SgnBit(j & bit1diff, &Fsgn);
          ioff = j ^ mask1;

          dmv = (double)Fsgn * trans * v1buf[j + 1];
          dam_pr += conj(tmp_v1[ioff + 1]) * dmv;
        }/*for (j = 0; j < idim_max_buf; j++)*/
      }/*for (j = 0; j < idim_max_buf; j++)*/
    }/*if (! (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC))*/
  }/*End of parallel region*/
  return (dam_pr);
#else
  return 0.0;
#endif
}/*void GC_general_hopp_MPIsingle*/
/**
@brief Hopping term in Hubbard (Kondo) + Canonical ensemble
 When both site1 and site2 are in the inter process region.
@author Mitsuaki Kawamura (The University of Tokyo)
*/
void general_hopp_MPIdouble(
  unsigned long int itrans,//!<[in] Transfer ID
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
){
#ifdef MPI
  double complex dam_pr;
  dam_pr =child_general_hopp_MPIdouble( 
    X->Def.EDGeneralTransfer[itrans][0], X->Def.EDGeneralTransfer[itrans][1],
    X->Def.EDGeneralTransfer[itrans][2], X->Def.EDGeneralTransfer[itrans][3],
    X->Def.EDParaGeneralTransfer[itrans], X, tmp_v0, tmp_v1);
  X->Large.prdct += dam_pr;
#endif
}/*void general_hopp_MPIdouble*/
/**
@brief Hopping term in Hubbard (Kondo) + Canonical ensemble
 When both site1 and site2 are in the inter process region.
@return @f$\langle v_1|{\hat H}_{\rm this}|v_1\rangle@f$
@author Mitsuaki Kawamura (The University of Tokyo)
*/
double complex child_general_hopp_MPIdouble(
  int org_isite1,//!<[in] Site 1
  int org_ispin1,//!<[in] Spin 1
  int org_isite2,//!<[in] Site 2
  int org_ispin2,//!<[in] Spin 2
  double complex tmp_trans,//!<[in] Hopping integral
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
) {
#ifdef MPI
  int mask1, mask2, state1, state2, ierr, origin, bitdiff, Fsgn, only_send = 0;
  unsigned long int idim_max_buf, j, ioff;
  MPI_Status statusMPI;
  double complex trans, dmv, dam_pr;

  mask1 = (int) X->Def.Tpow[2 * org_isite1 + org_ispin1];
  mask2 = (int) X->Def.Tpow[2 * org_isite2 + org_ispin2];

  if (mask2 > mask1) bitdiff = mask2 - mask1 * 2;
  else bitdiff = mask1 - mask2 * 2;
  origin = myrank ^ (mask1 + mask2);

  state1 = origin & mask1;
  state2 = origin & mask2;

  SgnBit((unsigned long int) (origin & bitdiff), &Fsgn); // Fermion sign

  if (state1 == 0 && state2 == mask2) {
    trans = -(double) Fsgn * tmp_trans;
  }
  else if (state1 == mask1 && state2 == 0) {
    trans = -(double) Fsgn * conj(tmp_trans);
    if (X->Large.mode == M_CORR|| X->Large.mode == M_CALCSPEC) only_send = 1;
  }
  else return 0;

  ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                      &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                      list_1buf,   idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  ierr = MPI_Sendrecv(tmp_v1, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      v1buf,       idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0, 
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);

  if (only_send == 1)return 0;

  dam_pr = 0.0;
#pragma omp parallel default(none) reduction(+:dam_pr) private(j, dmv, Fsgn, ioff) \
  firstprivate(idim_max_buf, trans, X) shared(list_2_1, list_2_2, list_1buf, v1buf, tmp_v1, tmp_v0)
  {
    if (X->Large.mode == M_MLTPLY || X->Large.mode == M_CALCSPEC) {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {
        if (GetOffComp(list_2_1, list_2_2, list_1buf[j],
          X->Large.irght, X->Large.ilft, X->Large.ihfbit, &ioff) != TRUE) {
          continue;
        }
        dmv = trans * v1buf[j];
        tmp_v0[ioff] += dmv;
        dam_pr += conj(tmp_v1[ioff]) * dmv;
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }/*if (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC)*/
    else {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {
        if (GetOffComp(list_2_1, list_2_2, list_1buf[j],
          X->Large.irght, X->Large.ilft, X->Large.ihfbit, &ioff) != TRUE) {
          continue;
        }
        dmv = trans * v1buf[j];
        dam_pr += conj(tmp_v1[ioff]) * dmv;
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }/*for (j = 1; j <= idim_max_buf; j++)*/
  }/*End of parallel region*/
  return (dam_pr);
#else
  return 0.0;
#endif
}/*void general_hopp_MPIdouble*/
/**
@brief Hopping term in Hubbard (Kondo) + Canonical ensemble
 When only site2 is in the inter process region.
@author Mitsuaki Kawamura (The University of Tokyo)
*/
void general_hopp_MPIsingle(
  unsigned long int itrans,//!<[in] Transfer ID
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
){
#ifdef MPI
  double complex dam_pr;
  dam_pr =child_general_hopp_MPIsingle(
    X->Def.EDGeneralTransfer[itrans][0], X->Def.EDGeneralTransfer[itrans][1],
    X->Def.EDGeneralTransfer[itrans][2], X->Def.EDGeneralTransfer[itrans][3],
    X->Def.EDParaGeneralTransfer[itrans], X, tmp_v0, tmp_v1);
  X->Large.prdct += dam_pr;
#endif
}/*void general_hopp_MPIsingle*/
/**
@brief Hopping term in Hubbard (Kondo) + Canonical ensemble
 When only site2 is in the inter process region.
@return @f$\langle v_1|{\hat H}_{\rm this}|v_1\rangle@f$
@author Mitsuaki Kawamura (The University of Tokyo)
*/
double complex child_general_hopp_MPIsingle(
  int org_isite1,//!<[in] Site 1
  int org_ispin1,//!<[in] Spin 1
  int org_isite2,//!<[in] Site 2
  int org_ispin2,//!<[in] Spin 2
  double complex tmp_trans,//!<[in] Hopping integral
  struct BindStruct *X,//!<[inout]
  double complex *tmp_v0,//!<[out] Result v0 = H v1
  double complex *tmp_v1//!<[in] v0 = H v1
) {
#ifdef MPI
  int mask2, state2, ierr, origin, bit2diff, Fsgn;
  unsigned long int mask1, state1, idim_max_buf, j, state1check, bit1diff, ioff, jreal;
  MPI_Status statusMPI;
  double complex trans, dmv, dam_pr;
  /*
    Prepare index in the inter PE
  */
  mask2 = (int)X->Def.Tpow[2 * org_isite2+org_ispin2];
  bit2diff = mask2 - 1;
  origin = myrank ^ mask2;

  state2 = origin & mask2;

  SgnBit((unsigned long int) (origin & bit2diff), &Fsgn); // Fermion sign

  ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                      &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                      list_1buf,   idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  ierr = MPI_Sendrecv(tmp_v1, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                      v1buf,       idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0, 
                      MPI_COMM_WORLD, &statusMPI);
  if (ierr != 0) exitMPI(-1);
  /*
    Index in the intra PE
  */
  mask1 = X->Def.Tpow[2 * org_isite1 + org_ispin1];
  if (state2 == mask2) {
    trans = -(double) Fsgn * tmp_trans;
    state1check = 0;
  }
  else if (state2 == 0) {
    state1check = mask1;
    trans = -(double) Fsgn * conj(tmp_trans);
    if (X->Large.mode == M_CORR || X->Large.mode == M_CALCSPEC) return 0;
  }
  else return 0;

  bit1diff = X->Def.Tpow[2 * X->Def.Nsite - 1] * 2 - mask1 * 2;

  dam_pr = 0.0;
#pragma omp parallel default(none) reduction(+:dam_pr) private(j, dmv, Fsgn, ioff, jreal, state1) \
  firstprivate(idim_max_buf, trans, X, mask1, state1check, bit1diff, myrank) shared(list_1, list_2_1, list_2_2, list_1buf, v1buf, tmp_v1, tmp_v0)
  {
    if (X->Large.mode == M_MLTPLY || X->Large.mode == M_CALCSPEC) {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {

        jreal = list_1buf[j];
        state1 = jreal & mask1;

        if (state1 == state1check) {
          SgnBit(jreal & bit1diff, &Fsgn);
          if (GetOffComp(list_2_1, list_2_2, jreal ^ mask1,
            X->Large.irght, X->Large.ilft, X->Large.ihfbit, &ioff) != TRUE) {
            continue;
          }

          dmv = (double)Fsgn * trans * v1buf[j];
          tmp_v0[ioff] += dmv;
          dam_pr += conj(tmp_v1[ioff]) * dmv;
        }/*if (state1 == state1check)*/
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }/*if (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC)*/
    else {
#pragma omp for
      for (j = 1; j <= idim_max_buf; j++) {

        jreal = list_1buf[j];
        state1 = jreal & mask1;

        if (state1 == state1check) {
          SgnBit(jreal & bit1diff, &Fsgn);
          if (GetOffComp(list_2_1, list_2_2, jreal ^ mask1,
            X->Large.irght, X->Large.ilft, X->Large.ihfbit, &ioff) != TRUE) {
            continue;
          }
/*
          if(X->Large.mode==M_CORR){
            printf("DEBUG: myrank=%d, org=%d, bit=%d, iexchg=%d, ioff=%d, list_1=%d\n", myrank, jreal, state1, jreal ^ mask1, ioff, list_1[ioff]);
          }
*/
          dmv = (double)Fsgn * trans * v1buf[j];
          dam_pr += conj(tmp_v1[ioff]) * dmv;
        }/*if (state1 == state1check)*/
      }/*for (j = 1; j <= idim_max_buf; j++)*/
    }/*if (! (X->Large.mode == M_MLTPLY|| X->Large.mode == M_CALCSPEC))*/
  }/*End of parallel region*/
  return (dam_pr);
#else
  return 0.0;
#endif
}/*double complex general_hopp_MPIsingle*/
/**
 * Apply one directed c^dagger_i c_j to a spectrum vector when exactly
 * one orbital is inter-process. The source and target bases can differ.
 */
double complex child_CisAjt_MPIsingle(
  int create_site, int create_spin, int annihilate_site, int annihilate_spin,
  double complex coefficient, struct BindStruct *X, double complex *output,
  const double complex *input, double complex *source_buf,
  const unsigned long *source_list, unsigned long *list_buf,
  unsigned long *target_list_2_1, unsigned long *target_list_2_2)
{
#ifdef MPI
  const int create_inter = (unsigned int)create_site >= X->Def.Nsite;
  const int create_orb = 2 * create_site + create_spin;
  const int annihilate_orb = 2 * annihilate_site + annihilate_spin;
  const unsigned long local_mask = X->Def.Tpow[create_inter ? annihilate_orb : create_orb];
  const int rank_mask = (int)X->Def.Tpow[create_inter ? create_orb : annihilate_orb];
  const int origin = myrank ^ rank_mask;
  const int raw_gc = X->Def.iCalcModel == HubbardGC;
  const unsigned long local_dim = X->Check.idim_maxOrg;
  unsigned long source_dim;
  if (MPI_Sendrecv(&local_dim, 1, MPI_UNSIGNED_LONG, origin, 0,
                   &source_dim, 1, MPI_UNSIGNED_LONG, origin, 0,
                   MPI_COMM_WORLD, MPI_STATUS_IGNORE) != MPI_SUCCESS) exitMPI(-1);
  if (!raw_gc) {
    if (MPI_Sendrecv(source_list + 1, local_dim, MPI_UNSIGNED_LONG, origin, 0,
                     list_buf + 1, source_dim, MPI_UNSIGNED_LONG, origin, 0,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE) != MPI_SUCCESS) exitMPI(-1);
  }
  if (MPI_Sendrecv(input + 1, local_dim, MPI_DOUBLE_COMPLEX, origin, 0,
                   source_buf + 1, source_dim, MPI_DOUBLE_COMPLEX, origin, 0,
                   MPI_COMM_WORLD, MPI_STATUS_IGNORE) != MPI_SUCCESS) exitMPI(-1);

  /* Partners must finish exchanging data even when this direction is blocked. */
  if (((origin & rank_mask) != 0) == create_inter || X->Check.idim_max == 0) return 1;
  /* The orbitals between the endpoints lie below the rank bit and above the local bit. */
  int rank_sign;
  SgnBit((unsigned long)origin & (rank_mask - 1), &rank_sign);
  const unsigned long above_local = 2 * (X->Def.Tpow[2 * X->Def.Nsite - 1] - local_mask);
#pragma omp parallel for
  for (unsigned long j = 1; j <= source_dim; ++j) {
    const unsigned long word = raw_gc ? j - 1 : list_buf[j];
    if (((word & local_mask) != 0) != create_inter) continue;
    const unsigned long target_word = word ^ local_mask;
    unsigned long target = target_word + 1;
    if (!raw_gc) {
      if (!GetOffComp(target_list_2_1, target_list_2_2, target_word,
                      X->Large.irght, X->Large.ilft, X->Large.ihfbit, &target)) continue;
      if (target == 0 || target > X->Check.idim_max || list_1[target] != target_word) continue;
    }
    int local_sign;
    SgnBit(word & above_local, &local_sign);
    output[target] += rank_sign * local_sign * coefficient * source_buf[j];
  }
  return 1;
#else
  return 0;
#endif
}
