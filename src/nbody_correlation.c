/* HPhi  -  Quantum Lattice Model Simulator */
/* Copyright (C) 2015 The University of Tokyo */

/* This program is free software: you can redistribute it and/or modify */
/* it under the terms of the GNU General Public License as published by */
/* the Free Software Foundation, either version 3 of the License, or */
/* (at your option) any later version. */

#ifdef MPI
#include <mpi.h>
#endif
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "bitcalc.h"
#include "nbody_correlation.h"
#include "FileIO.h"
#include "green_output.h"
#include "symmetry_correlation.h"
#include "symmetry_mpi_exchange.h"
#include "wrapperMPI.h"

static int parse_unsigned_token(const char **pp, unsigned int *value)
{
  char *end = NULL;
  unsigned long v;
  const char *p = *pp;
  while (isspace((unsigned char)*p)) p++;
  if (*p == '\0' || *p == '-' || *p == '+') return -1;
  errno = 0;
  v = strtoul(p, &end, 10);
  if (errno != 0 || end == p || v > UINT_MAX) return -1;
  *value = (unsigned int)v;
  *pp = end;
  return 0;
}

static int parse_int_token(const char **pp, int *value)
{
  char *end = NULL;
  long v;
  const char *p = *pp;
  while (isspace((unsigned char)*p)) p++;
  if (*p == '\0') return -1;
  errno = 0;
  v = strtol(p, &end, 10);
  if (errno != 0 || end == p || v < INT_MIN || v > INT_MAX) return -1;
  *value = (int)v;
  *pp = end;
  return 0;
}

int ParseNBodyGLine(
  const char *line,
  unsigned int *N,
  int **factors
) {
  const char *p = line;
  unsigned int n;
  unsigned int k;
  int *buf;
  size_t nints;

  if (parse_unsigned_token(&p, &n) != 0 || n == 0) {
    fprintf(stdoutMPI, "Error: NBodyG line has an invalid factor count.\n");
    return -1;
  }
  if (n > UINT_MAX / 4) {
    fprintf(stdoutMPI, "Error: NBodyG line is too large.\n");
    return -1;
  }
#if SIZE_MAX < UINT_MAX
  if ((size_t)n > SIZE_MAX / 4 / sizeof(int)) {
    fprintf(stdoutMPI, "Error: NBodyG line is too large.\n");
    return -1;
  }
#endif
  nints = (size_t)4 * n;
  buf = (int *)malloc(nints * sizeof(int));
  if (buf == NULL) {
    fprintf(stdoutMPI, "Error: Failed to allocate NBodyG parser buffer.\n");
    return -1;
  }
  for (k = 0; k < 4 * n; k++) {
    if (parse_int_token(&p, &buf[k]) != 0) {
      fprintf(stdoutMPI, "Error: NBodyG line has too few integer fields.\n");
      free(buf);
      return -1;
    }
  }
  while (isspace((unsigned char)*p)) p++;
  if (*p != '\0') {
    fprintf(stdoutMPI, "Error: NBodyG line has extra fields.\n");
    free(buf);
    return -1;
  }

  *N = n;
  *factors = buf;
  return 0;
}

static int nbodyg_is_hubbard_model(const struct DefineList *D)
{
  return D->iCalcModel == Hubbard ||
         D->iCalcModel == HubbardGC ||
         D->iCalcModel == HubbardNConserved;
}

static int nbodyg_is_tj_model(const struct DefineList *D)
{
  return D->iCalcModel == tJ ||
         D->iCalcModel == tJGC ||
         D->iCalcModel == tJNConserved;
}

static int nbodyg_is_kondo_model(const struct DefineList *D)
{
  return D->iCalcModel == Kondo ||
         D->iCalcModel == KondoGC ||
         D->iCalcModel == KondoNConserved;
}

static int nbodyg_is_spinless_model(const struct DefineList *D)
{
  return D->iCalcModel == SpinlessFermion || D->iCalcModel == SpinlessFermionGC;
}

static int nbodyg_is_spinful_raw_fermion_model(const struct DefineList *D)
{
  return nbodyg_is_hubbard_model(D) == TRUE ||
         nbodyg_is_tj_model(D) == TRUE ||
         nbodyg_is_kondo_model(D) == TRUE;
}

static int nbodyg_is_raw_fermion_model(const struct DefineList *D)
{
  return nbodyg_is_spinful_raw_fermion_model(D) == TRUE ||
         nbodyg_is_spinless_model(D) == TRUE;
}

static int nbodyg_is_supported_model(const struct DefineList *D)
{
  if (D->iCalcModel == SpinGC) return TRUE;
  if (D->iCalcModel == Spin) return TRUE;
  if (nbodyg_is_raw_fermion_model(D) == TRUE) return TRUE;
  return FALSE;
}

static int nbodyg_uses_hubbard_list_path(const struct DefineList *D)
{
  return D->iCalcModel == Hubbard ||
         D->iCalcModel == HubbardNConserved ||
         D->iCalcModel == tJ ||
         D->iCalcModel == tJGC ||
         D->iCalcModel == tJNConserved ||
         D->iCalcModel == Kondo ||
         D->iCalcModel == KondoGC ||
         D->iCalcModel == KondoNConserved;
}

static int nbodyg_requires_spinful_conservation(const struct DefineList *D)
{
  return D->iCalcModel == Hubbard ||
         D->iCalcModel == tJ ||
         D->iCalcModel == Kondo;
}

static int nbodyg_is_general_spin(const struct DefineList *D)
{
  return D->iFlgGeneralSpin == TRUE &&
         (D->iCalcModel == Spin || D->iCalcModel == SpinGC);
}

int ParseFixedBodyGLine(const struct DefineList *D, const char *keyword,
                        const char *line, unsigned int body_order, int *indices)
{
  for (unsigned int op = 0; op < 2 * body_order; ++op) {
    int site, spin;
    if (parse_int_token(&line, &site) != 0 || !isspace((unsigned char)*line) ||
        parse_int_token(&line, &spin) != 0 ||
        (*line != '\0' && *line != '#' && !isspace((unsigned char)*line))) {
      fprintf(stdoutMPI, "Error: %s operator %u requires integer site and spin indices.\n",
              keyword, op + 1);
      return -1;
    }
    if (site < 0 || (unsigned int)site >= D->Nsite) {
      fprintf(stdoutMPI, "Error: %s operator %u has site index %d outside [0, %u).\n",
              keyword, op + 1, site, D->Nsite);
      return -1;
    }
    int max_spin = D->LocSpn[site] == ITINERANT ? 1 : D->LocSpn[site];
    if (nbodyg_is_spinless_model(D)) max_spin = 0;
    if (spin < 0 || spin > max_spin) {
      fprintf(stdoutMPI, "Error: %s operator %u has spin index %d outside [0, %d] at site %d.\n",
              keyword, op + 1, spin, max_spin, site);
      return -1;
    }
    indices[2 * op] = site;
    indices[2 * op + 1] = spin;
  }
  return 0;
}

int ValidateNBodyGScope(const struct DefineList *D)
{
  unsigned int t, k;
  if (D->NNBodyG == 0) return 0;
  if (nbodyg_is_supported_model(D) == FALSE) {
    fprintf(stdoutMPI,
            "Error: NBodyG is currently supported only for SpinGC, Spin, "
            "HubbardGC, Hubbard, HubbardNConserved, SpinlessFermionGC, SpinlessFermion, "
            "tJGC, tJ, tJNConserved, KondoGC, Kondo, and KondoNConserved.\n");
    return -1;
  }
  if (D->iCalcModel == KondoNConserved && D->iFlgCalcSpec != CALCSPEC_NOT) {
    fprintf(stdoutMPI, "Error: NBodyG does not support KondoNConserved with CalcSpec.\n");
    return -1;
  }
  if (D->iCalcModel == HubbardNConserved && D->iFlgCalcSpec != CALCSPEC_NOT) {
    fprintf(stdoutMPI, "Error: NBodyG does not support HubbardNConserved with CalcSpec.\n");
    return -1;
  }
  if (D->iCalcModel == tJNConserved && D->iFlgCalcSpec != CALCSPEC_NOT) {
    fprintf(stdoutMPI, "Error: NBodyG does not support tJNConserved with CalcSpec.\n");
    return -1;
  }
  if (nbodyg_is_kondo_model(D) == TRUE) {
    unsigned int site;
    for (site = 0; site < D->Nsite; site++) {
      if (D->LocSpn[site] > LOCSPIN) {
        fprintf(stdoutMPI, "Error: NBodyG does not support general-spin Kondo local spins.\n");
        return -1;
      }
    }
  }
  for (t = 0; t < D->NNBodyG; t++) {
    const unsigned int off = D->NBodyG_Offset[t];
    for (k = 0; k < D->NBodyG_N[t]; k++) {
      const int *f = D->NBodyG_Factors[off + k];
      if (f[0] < 0 || f[0] >= (int)D->Nsite || f[2] < 0 || f[2] >= (int)D->Nsite) {
        fprintf(stdoutMPI, "Error: Site index of NBodyG is incorrect.\n");
        return -1;
      }
      if (nbodyg_is_raw_fermion_model(D) == FALSE && f[0] != f[2]) {
        fprintf(stdoutMPI, "Error: NBodyG currently requires site_out == site_in for every factor.\n");
        return -1;
      }
      if (nbodyg_is_kondo_model(D) == TRUE &&
          (D->LocSpn[f[0]] != ITINERANT || D->LocSpn[f[2]] != ITINERANT) &&
          f[0] != f[2]) {
        fprintf(stdoutMPI, "Error: Kondo local-spin NBodyG factors require site_out == site_in.\n");
        return -1;
      }
      if (nbodyg_is_spinless_model(D) == TRUE) {
        if (f[1] != 0 || f[3] != 0) {
          fprintf(stdoutMPI, "Error: Spin index of NBodyG is incorrect.\n");
          return -1;
        }
      }
      else {
        const int max_spin = (nbodyg_is_spinful_raw_fermion_model(D) == TRUE) ? 1 :
          (nbodyg_is_general_spin(D) ? D->LocSpn[f[0]] : 1);
        if (max_spin < 1 || f[1] < 0 || f[1] > max_spin || f[3] < 0 || f[3] > max_spin) {
          fprintf(stdoutMPI, "Error: Spin index of NBodyG is incorrect.\n");
          return -1;
        }
      }
    }
  }
  return 0;
}

static int find_site(const int *sites, unsigned int n, int site)
{
  unsigned int i;
  for (i = 0; i < n; i++) {
    if (sites[i] == site) return (int)i;
  }
  return -1;
}

static void sort_canonical(int *sites, int *outs, int *ins, unsigned int n)
{
  unsigned int i, j;
  for (i = 0; i < n; i++) {
    for (j = i + 1; j < n; j++) {
      if (sites[j] < sites[i]) {
        int ts = sites[i], to = outs[i], ti = ins[i];
        sites[i] = sites[j];
        outs[i] = outs[j];
        ins[i] = ins[j];
        sites[j] = ts;
        outs[j] = to;
        ins[j] = ti;
      }
    }
  }
}

int NormalizeNBodyGTerms(struct DefineList *D)
{
  unsigned int t, k;
  unsigned int total = 0;

  D->NBodyG_TotalCanonicalFactors = 0;
  for (t = 0; t < D->NNBodyG; t++) {
    const unsigned int nraw = D->NBodyG_N[t];
    const unsigned int off = D->NBodyG_Offset[t];
    if (nbodyg_is_raw_fermion_model(D) == TRUE) {
      D->NBodyG_IsZero[t] = FALSE;
      D->NBodyG_CanonicalOffset[t] = total;
      D->NBodyG_CanonicalN[t] = nraw;
      for (k = 0; k < nraw; k++) {
        const int *f = D->NBodyG_Factors[off + k];
        D->NBodyG_CanonicalFactors[total + k][0] = f[0];
        D->NBodyG_CanonicalFactors[total + k][1] = f[1];
        D->NBodyG_CanonicalFactors[total + k][2] = f[2];
        D->NBodyG_CanonicalFactors[total + k][3] = f[3];
      }
      total += nraw;
      continue;
    }

    int *sites = (int *)malloc(nraw * sizeof(int));
    int *outs = (int *)malloc(nraw * sizeof(int));
    int *ins = (int *)malloc(nraw * sizeof(int));
    unsigned int ncanon = 0;
    int is_zero = FALSE;
    if (sites == NULL || outs == NULL || ins == NULL) {
      fprintf(stdoutMPI, "Error: Failed to allocate NBodyG normalization buffer.\n");
      free(sites);
      free(outs);
      free(ins);
      return -1;
    }

    for (k = 0; k < nraw; k++) {
      const int *f = D->NBodyG_Factors[off + k];
      const int site = f[0];
      const int spin_out = f[1];
      const int spin_in = f[3];
      const int pos = find_site(sites, ncanon, site);
      if (pos < 0) {
        sites[ncanon] = site;
        outs[ncanon] = spin_out;
        ins[ncanon] = spin_in;
        ncanon++;
      }
      else {
        if (ins[pos] != spin_out) {
          is_zero = TRUE;
          break;
        }
        ins[pos] = spin_in;
      }
    }

    D->NBodyG_IsZero[t] = is_zero;
    D->NBodyG_CanonicalOffset[t] = total;
    if (is_zero == TRUE) {
      D->NBodyG_CanonicalN[t] = 0;
      free(sites);
      free(outs);
      free(ins);
      continue;
    }

    sort_canonical(sites, outs, ins, ncanon);
    D->NBodyG_CanonicalN[t] = ncanon;
    for (k = 0; k < ncanon; k++) {
      D->NBodyG_CanonicalFactors[total + k][0] = sites[k];
      D->NBodyG_CanonicalFactors[total + k][1] = outs[k];
      D->NBodyG_CanonicalFactors[total + k][2] = sites[k];
      D->NBodyG_CanonicalFactors[total + k][3] = ins[k];
    }
    total += ncanon;
    free(sites);
    free(outs);
    free(ins);
  }
  D->NBodyG_TotalCanonicalFactors = total;
  return 0;
}

int CheckNBodyGSpinConservation(const struct DefineList *D)
{
  unsigned int t, k;
  if (D->NNBodyG == 0) return 0;
  if (D->iCalcModel != Spin) return 0;

  for (t = 0; t < D->NNBodyG; t++) {
    const unsigned int n = D->NBodyG_CanonicalN[t];
    const unsigned int off = D->NBodyG_CanonicalOffset[t];
    int delta_nup = 0;
    if (D->NBodyG_IsZero[t] == TRUE) continue;
    for (k = 0; k < n; k++) {
      const int *f = D->NBodyG_CanonicalFactors[off + k];
      delta_nup += f[1] - f[3];
    }
    if (delta_nup != 0) {
      fprintf(stdoutMPI,
              "Error: NBodyG term %u does not conserve total Sz: delta2Sz=%d.\n",
              t + 1, 2 * delta_nup);
      return -1;
    }
  }
  return 0;
}

int CheckNBodyGHubbardConservation(const struct DefineList *D)
{
  unsigned int t, k;
  if (D->NNBodyG == 0) return 0;
  if (nbodyg_requires_spinful_conservation(D) == FALSE) return 0;

  for (t = 0; t < D->NNBodyG; t++) {
    const unsigned int n = D->NBodyG_CanonicalN[t];
    const unsigned int off = D->NBodyG_CanonicalOffset[t];
    int delta_nup = 0;
    int delta_ndown = 0;
    if (D->NBodyG_IsZero[t] == TRUE) continue;
    for (k = 0; k < n; k++) {
      const int *f = D->NBodyG_CanonicalFactors[off + k];
      if (f[1] == 0) delta_nup++;
      else delta_ndown++;
      if (f[3] == 0) delta_nup--;
      else delta_ndown--;
    }
    if (delta_nup != 0 || delta_ndown != 0) {
      fprintf(stdoutMPI,
              "Error: NBodyG term %u does not conserve particle numbers: delta_Nup=%d delta_Ndown=%d.\n",
              t + 1, delta_nup, delta_ndown);
      return -1;
    }
  }
  return 0;
}

static int apply_nbodyg_spingc(
  const struct BindStruct *X,
  unsigned int term,
  unsigned long int local_in,
  int rank_in,
  unsigned long int *local_out,
  int *rank_out
) {
  const struct DefineList *D = &X->Def;
  unsigned int k;
  unsigned long int lo = local_in;
  int ro = rank_in;
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];

  for (k = 0; k < n; k++) {
    const int *f = D->NBodyG_CanonicalFactors[off + k];
    const unsigned int site = (unsigned int)f[0];
    const int spin_out = f[1];
    const int spin_in = f[3];
    const unsigned long int mask = D->Tpow[site];
    int bit;

    if (site < D->Nsite) {
      bit = (lo & mask) ? 1 : 0;
      if (bit != spin_in) return 0;
      if (spin_out != spin_in) {
        if (spin_out == 1) lo |= mask;
        else lo &= ~mask;
      }
    }
    else {
      bit = (ro & (int)mask) ? 1 : 0;
      if (bit != spin_in) return 0;
      if (spin_out != spin_in) {
        if (spin_out == 1) ro |= (int)mask;
        else ro &= ~((int)mask);
      }
    }
  }

  *local_out = lo;
  *rank_out = ro;
  return 1;
}

static int apply_nbodyg_general_spin_gc(
  const struct BindStruct *X,
  unsigned int term,
  unsigned long int local_in,
  int rank_in,
  unsigned long int *local_out,
  int *rank_out
) {
  const struct DefineList *D = &X->Def;
  unsigned int k;
  unsigned long int lo = local_in;
  unsigned long int ro = (unsigned long int)rank_in;
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];

  for (k = 0; k < n; k++) {
    const int *f = D->NBodyG_CanonicalFactors[off + k];
    const unsigned int site = (unsigned int)f[0];
    const int spin_out = f[1];
    const int spin_in = f[3];
    unsigned long int next = 0;

    if (site < D->Nsite) {
      if (GetOffCompGeneralSpin(lo, (int)site + 1, spin_in, spin_out,
                                &next, D->SiteToBit, D->Tpow) == FALSE) {
        return 0;
      }
      lo = next;
    }
    else {
      if (GetOffCompGeneralSpin(ro, (int)site + 1, spin_in, spin_out,
                                &next, D->SiteToBit, D->Tpow) == FALSE) {
        return 0;
      }
      ro = next;
    }
  }

  *local_out = lo;
  *rank_out = (int)ro;
  return 1;
}

static int apply_hubbardgc_annihilate_mask(
  unsigned long int mask,
  unsigned long int *state,
  int *sign
) {
  int sgn = 1;
  if ((*state & mask) == 0) return 0;
  SgnBit(*state & (mask - 1), &sgn);
  *sign *= sgn;
  *state &= ~mask;
  return 1;
}

static int apply_hubbardgc_create_mask(
  unsigned long int mask,
  unsigned long int *state,
  int *sign
) {
  int sgn = 1;
  if ((*state & mask) != 0) return 0;
  SgnBit(*state & (mask - 1), &sgn);
  *sign *= sgn;
  *state |= mask;
  return 1;
}

static unsigned long int get_hubbardgc_local_block(
  const struct DefineList *D
) {
  if (D->Nsite == 0) return 1;
  return D->OrgTpow[2 * D->Nsite - 1] * 2;
}

static int apply_nbodyg_hubbardgc_full(
  const struct BindStruct *X,
  unsigned int term,
  unsigned long int local_in,
  int rank_in,
  unsigned long int *local_out,
  int *rank_out,
  int *sign
) {
  const struct DefineList *D = &X->Def;
  unsigned int k;
  unsigned long int state;
  const unsigned long int block = get_hubbardgc_local_block(D);
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];

  state = local_in + block * (unsigned long int)rank_in;
  *sign = 1;

  for (k = n; k > 0; k--) {
    const int *f = D->NBodyG_CanonicalFactors[off + k - 1];
    const unsigned int site_out = (unsigned int)f[0];
    const unsigned int spin_out = (unsigned int)f[1];
    const unsigned int site_in = (unsigned int)f[2];
    const unsigned int spin_in = (unsigned int)f[3];
    const unsigned long int mask_in = D->OrgTpow[2 * site_in + spin_in];
    const unsigned long int mask_out = D->OrgTpow[2 * site_out + spin_out];

    if (apply_hubbardgc_annihilate_mask(mask_in, &state, sign) == 0) return 0;
    if (apply_hubbardgc_create_mask(mask_out, &state, sign) == 0) return 0;
  }

  *local_out = state % block;
  *rank_out = (int)(state / block);
  return 1;
}

static int apply_hubbardgc_rank_annihilate(
  const struct DefineList *D,
  unsigned int site,
  unsigned int spin,
  unsigned long int *rank_state
) {
  unsigned long int mask;
  if (site < D->Nsite) return 1;
  mask = D->Tpow[2 * site + spin];
  if ((*rank_state & mask) == 0) return 0;
  *rank_state &= ~mask;
  return 1;
}

static int apply_hubbardgc_rank_create(
  const struct DefineList *D,
  unsigned int site,
  unsigned int spin,
  unsigned long int *rank_state
) {
  unsigned long int mask;
  if (site < D->Nsite) return 1;
  mask = D->Tpow[2 * site + spin];
  if ((*rank_state & mask) != 0) return 0;
  *rank_state |= mask;
  return 1;
}

static int apply_hubbardgc_rank_factor(
  const struct DefineList *D,
  const int *f,
  int dagger,
  unsigned long int *rank_state
) {
  const unsigned int site_out = (unsigned int)f[0];
  const unsigned int spin_out = (unsigned int)f[1];
  const unsigned int site_in = (unsigned int)f[2];
  const unsigned int spin_in = (unsigned int)f[3];

  if (dagger == FALSE) {
    if (apply_hubbardgc_rank_annihilate(D, site_in, spin_in, rank_state) == 0) return 0;
    if (apply_hubbardgc_rank_create(D, site_out, spin_out, rank_state) == 0) return 0;
  }
  else {
    if (apply_hubbardgc_rank_annihilate(D, site_out, spin_out, rank_state) == 0) return 0;
    if (apply_hubbardgc_rank_create(D, site_in, spin_in, rank_state) == 0) return 0;
  }
  return 1;
}

static int apply_hubbardgc_rank_part(
  const struct BindStruct *X,
  unsigned int term,
  int current_rank,
  int dagger,
  int *partner_rank
) {
  const struct DefineList *D = &X->Def;
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];
  unsigned int k;
  unsigned long int rank_state = (unsigned long int)current_rank;

  if (dagger == FALSE) {
    for (k = n; k > 0; k--) {
      if (apply_hubbardgc_rank_factor(D, D->NBodyG_CanonicalFactors[off + k - 1],
                                      FALSE, &rank_state) == 0) {
        return 0;
      }
    }
  }
  else {
    for (k = 0; k < n; k++) {
      if (apply_hubbardgc_rank_factor(D, D->NBodyG_CanonicalFactors[off + k],
                                      TRUE, &rank_state) == 0) {
        return 0;
      }
    }
  }

  *partner_rank = (int)rank_state;
  return 1;
}

static int nbodyg_hubbardgc_partner_rank(
  const struct BindStruct *X,
  unsigned int term,
  int current_rank,
  int *partner_rank,
  int *active
) {
  if (apply_hubbardgc_rank_part(X, term, current_rank, FALSE, partner_rank) == 1) {
    *active = TRUE;
    return 0;
  }
  if (apply_hubbardgc_rank_part(X, term, current_rank, TRUE, partner_rank) == 1) {
    *active = TRUE;
    return 0;
  }
  *active = FALSE;
  *partner_rank = current_rank;
  return 0;
}

static unsigned long int get_spinless_local_block(
  const struct DefineList *D
) {
  if (D->Nsite == 0) return 1;
  return 1UL << D->Nsite;
}

static int apply_nbodyg_spinless_full(
  const struct BindStruct *X,
  unsigned int term,
  unsigned long int local_in,
  int rank_in,
  unsigned long int *local_out,
  int *rank_out,
  int *sign
) {
  const struct DefineList *D = &X->Def;
  unsigned int k;
  unsigned long int state;
  const unsigned long int block = get_spinless_local_block(D);
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];

  state = local_in + block * (unsigned long int)rank_in;
  *sign = 1;

  for (k = n; k > 0; k--) {
    const int *f = D->NBodyG_CanonicalFactors[off + k - 1];
    const unsigned int site_out = (unsigned int)f[0];
    const unsigned int site_in = (unsigned int)f[2];
    const unsigned long int mask_in = 1UL << site_in;
    const unsigned long int mask_out = 1UL << site_out;

    if (apply_hubbardgc_annihilate_mask(mask_in, &state, sign) == 0) return 0;
    if (apply_hubbardgc_create_mask(mask_out, &state, sign) == 0) return 0;
  }

  *local_out = state % block;
  *rank_out = (int)(state / block);
  return 1;
}

static int apply_spinless_rank_annihilate(
  const struct DefineList *D,
  unsigned int site,
  unsigned long int *rank_state
) {
  unsigned long int mask;
  if (site < D->Nsite) return 1;
  mask = D->Tpow[site];
  if ((*rank_state & mask) == 0) return 0;
  *rank_state &= ~mask;
  return 1;
}

static int apply_spinless_rank_create(
  const struct DefineList *D,
  unsigned int site,
  unsigned long int *rank_state
) {
  unsigned long int mask;
  if (site < D->Nsite) return 1;
  mask = D->Tpow[site];
  if ((*rank_state & mask) != 0) return 0;
  *rank_state |= mask;
  return 1;
}

static int apply_spinless_rank_factor(
  const struct DefineList *D,
  const int *f,
  int dagger,
  unsigned long int *rank_state
) {
  const unsigned int site_out = (unsigned int)f[0];
  const unsigned int site_in = (unsigned int)f[2];

  if (dagger == FALSE) {
    if (apply_spinless_rank_annihilate(D, site_in, rank_state) == 0) return 0;
    if (apply_spinless_rank_create(D, site_out, rank_state) == 0) return 0;
  }
  else {
    if (apply_spinless_rank_annihilate(D, site_out, rank_state) == 0) return 0;
    if (apply_spinless_rank_create(D, site_in, rank_state) == 0) return 0;
  }
  return 1;
}

static int apply_spinless_rank_part(
  const struct BindStruct *X,
  unsigned int term,
  int current_rank,
  int dagger,
  int *partner_rank
) {
  const struct DefineList *D = &X->Def;
  const unsigned int n = D->NBodyG_CanonicalN[term];
  const unsigned int off = D->NBodyG_CanonicalOffset[term];
  unsigned int k;
  unsigned long int rank_state = (unsigned long int)current_rank;

  if (dagger == FALSE) {
    for (k = n; k > 0; k--) {
      if (apply_spinless_rank_factor(D, D->NBodyG_CanonicalFactors[off + k - 1],
                                     FALSE, &rank_state) == 0) {
        return 0;
      }
    }
  }
  else {
    for (k = 0; k < n; k++) {
      if (apply_spinless_rank_factor(D, D->NBodyG_CanonicalFactors[off + k],
                                     TRUE, &rank_state) == 0) {
        return 0;
      }
    }
  }

  *partner_rank = (int)rank_state;
  return 1;
}

static int nbodyg_spinless_partner_rank(
  const struct BindStruct *X,
  unsigned int term,
  int current_rank,
  int *partner_rank,
  int *active
) {
  if (apply_spinless_rank_part(X, term, current_rank, FALSE, partner_rank) == 1) {
    *active = TRUE;
    return 0;
  }
  if (apply_spinless_rank_part(X, term, current_rank, TRUE, partner_rank) == 1) {
    *active = TRUE;
    return 0;
  }
  *active = FALSE;
  *partner_rank = current_rank;
  return 0;
}

static int convert_nbodyg_general_spin_to_list1(
  const struct BindStruct *X,
  unsigned long int local_out,
  unsigned long int *j_out
) {
  return ConvertToList1GeneralSpin(local_out, X->Check.sdim, j_out);
}

static int nbodyg_rank_flip_mask(const struct BindStruct *X, unsigned int term, int *mask)
{
  unsigned int k;
  int m = 0;
  const unsigned int n = X->Def.NBodyG_CanonicalN[term];
  const unsigned int off = X->Def.NBodyG_CanonicalOffset[term];
  for (k = 0; k < n; k++) {
    const int *f = X->Def.NBodyG_CanonicalFactors[off + k];
    const unsigned int site = (unsigned int)f[0];
    if (site >= X->Def.Nsite && f[1] != f[3]) {
      m ^= (int)X->Def.Tpow[site];
    }
  }
  *mask = m;
  return 0;
}

static int nbodyg_general_spin_partner_rank(
  const struct BindStruct *X,
  unsigned int term,
  int current_rank,
  int *partner_rank,
  int *active
) {
  unsigned int k;
  unsigned long int partner = (unsigned long int)current_rank;
  int side = 0;
  const unsigned int n = X->Def.NBodyG_CanonicalN[term];
  const unsigned int off = X->Def.NBodyG_CanonicalOffset[term];

  *active = TRUE;
  for (k = 0; k < n; k++) {
    const int *f = X->Def.NBodyG_CanonicalFactors[off + k];
    const unsigned int site = (unsigned int)f[0];
    const int spin_out = f[1];
    const int spin_in = f[3];
    int digit;
    int this_side;

    if (site < X->Def.Nsite) continue;

    digit = GetBitGeneral(site + 1, (unsigned long int)current_rank,
                          X->Def.SiteToBit, X->Def.Tpow);
    if (spin_out == spin_in) {
      if (digit != spin_out) {
        *active = FALSE;
        *partner_rank = current_rank;
        return 0;
      }
      continue;
    }

    if (digit == spin_out) this_side = 1;
    else if (digit == spin_in) this_side = -1;
    else {
      *active = FALSE;
      *partner_rank = current_rank;
      return 0;
    }

    if (side == 0) side = this_side;
    else if (side != this_side) {
      *active = FALSE;
      *partner_rank = current_rank;
      return 0;
    }

    if (this_side == 1) {
      partner += ((long int)spin_in - (long int)spin_out) * X->Def.Tpow[site];
    }
    else {
      partner += ((long int)spin_out - (long int)spin_in) * X->Def.Tpow[site];
    }
  }

  *partner_rank = (int)partner;
  return 0;
}

static double complex expec_nbodyg_term_to_rank(
  struct BindStruct *X,
  unsigned int term,
  const double complex *src_vec,
  const double complex *bra_vec,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;
  const unsigned long int i_max = X->Check.idim_max;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_vec, bra_vec) firstprivate(i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= i_max; j++) {
    unsigned long int local_out = 0;
    int rank_out = 0;
    int ret = apply_nbodyg_spingc(X, term, j - 1, rank_in, &local_out, &rank_out);
    if (ret == 1 && rank_out == myrank) {
      dam_pr += conj(bra_vec[local_out + 1]) * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_general_spin_gc(
  struct BindStruct *X,
  unsigned int term,
  const double complex *src_vec,
  const double complex *bra_vec,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;
  const unsigned long int i_max = X->Check.idim_max;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_vec, bra_vec) firstprivate(i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= i_max; j++) {
    unsigned long int local_out = 0;
    int rank_out = 0;
    int ret = apply_nbodyg_general_spin_gc(X, term, j - 1, rank_in, &local_out, &rank_out);
    if (ret == 1 && rank_out == myrank) {
      dam_pr += conj(bra_vec[local_out + 1]) * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_spin(
  struct BindStruct *X,
  unsigned int term,
  const unsigned long int *src_list_1,
  const double complex *src_vec,
  const double complex *bra_vec,
  unsigned long int src_i_max,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_list_1, src_vec, bra_vec, list_2_1, list_2_2) \
  firstprivate(src_i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= src_i_max; j++) {
    unsigned long int local_out = 0;
    unsigned long int j_out = 0;
    int rank_out = 0;
    int ret = (X->Def.iFlgGeneralSpin == TRUE) ?
      apply_nbodyg_general_spin_gc(X, term, src_list_1[j], rank_in, &local_out, &rank_out) :
      apply_nbodyg_spingc(X, term, src_list_1[j], rank_in, &local_out, &rank_out);
    int in_sector = FALSE;
    if (ret == 1 && rank_out == myrank) {
      in_sector = (X->Def.iFlgGeneralSpin == TRUE) ?
        convert_nbodyg_general_spin_to_list1(X, local_out, &j_out) :
        GetOffComp(list_2_1, list_2_2, local_out,
                   X->Large.irght, X->Large.ilft, X->Large.ihfbit, &j_out);
    }
    if (in_sector == TRUE) {
      dam_pr += conj(bra_vec[j_out]) * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_hubbardgc(
  struct BindStruct *X,
  unsigned int term,
  const double complex *src_vec,
  const double complex *bra_vec,
  unsigned long int src_i_max,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_vec, bra_vec) firstprivate(src_i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= src_i_max; j++) {
    unsigned long int local_out = 0;
    int rank_out = 0;
    int sign = 1;
    int ret = apply_nbodyg_hubbardgc_full(X, term, j - 1, rank_in, &local_out, &rank_out, &sign);
    if (ret == 1 && rank_out == myrank) {
      dam_pr += conj(bra_vec[local_out + 1]) * sign * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_hubbard(
  struct BindStruct *X,
  unsigned int term,
  const unsigned long int *src_list_1,
  const double complex *src_vec,
  const double complex *bra_vec,
  unsigned long int src_i_max,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_list_1, src_vec, bra_vec, list_2_1, list_2_2) \
  firstprivate(src_i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= src_i_max; j++) {
    unsigned long int local_out = 0;
    unsigned long int j_out = 0;
    int rank_out = 0;
    int sign = 1;
    int ret = apply_nbodyg_hubbardgc_full(
      X, term, src_list_1[j], rank_in, &local_out, &rank_out, &sign);
    int in_sector = FALSE;
    if (ret == 1 && rank_out == myrank) {
      in_sector = GetOffComp(list_2_1, list_2_2, local_out,
                             X->Large.irght, X->Large.ilft, X->Large.ihfbit, &j_out);
    }
    if (in_sector == TRUE) {
      dam_pr += conj(bra_vec[j_out]) * sign * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_spinlessgc(
  struct BindStruct *X,
  unsigned int term,
  const double complex *src_vec,
  const double complex *bra_vec,
  unsigned long int src_i_max,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_vec, bra_vec) firstprivate(src_i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= src_i_max; j++) {
    unsigned long int local_out = 0;
    int rank_out = 0;
    int sign = 1;
    int ret = apply_nbodyg_spinless_full(X, term, j - 1, rank_in, &local_out, &rank_out, &sign);
    if (ret == 1 && rank_out == myrank) {
      dam_pr += conj(bra_vec[local_out + 1]) * sign * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex expec_nbodyg_term_to_rank_spinless(
  struct BindStruct *X,
  unsigned int term,
  const unsigned long int *src_list_1,
  const double complex *src_vec,
  const double complex *bra_vec,
  unsigned long int src_i_max,
  int rank_in
) {
  unsigned long int j;
  double complex dam_pr = 0.0;

#pragma omp parallel for default(none) reduction(+:dam_pr) \
  shared(X, src_list_1, src_vec, bra_vec, list_2_1, list_2_2) \
  firstprivate(src_i_max, term, rank_in, myrank) private(j)
  for (j = 1; j <= src_i_max; j++) {
    unsigned long int local_out = 0;
    unsigned long int j_out = 0;
    int rank_out = 0;
    int sign = 1;
    int ret = apply_nbodyg_spinless_full(
      X, term, src_list_1[j], rank_in, &local_out, &rank_out, &sign);
    int in_sector = FALSE;
    if (ret == 1 && rank_out == myrank) {
      in_sector = GetOffComp(list_2_1, list_2_2, local_out,
                             X->Large.irght, X->Large.ilft, X->Large.ihfbit, &j_out);
    }
    if (in_sector == TRUE) {
      dam_pr += conj(bra_vec[j_out]) * sign * src_vec[j];
    }
  }
  return dam_pr;
}

static double complex calc_nbodyg_term_hubbardgc(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (nbodyg_hubbardgc_partner_rank(X, term, myrank, &origin, &active) != 0) {
    return SumMPI_dc(0.0);
  }
  if (active == FALSE) {
    return SumMPI_dc(0.0);
  }
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_hubbardgc(
      X, term, vec, vec, X->Check.idim_max, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    unsigned long int idim_max_buf = 0;
    int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                            &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_hubbardgc(
      X, term, v1buf, vec, idim_max_buf, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term_hubbard(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (nbodyg_hubbardgc_partner_rank(X, term, myrank, &origin, &active) != 0) {
    return SumMPI_dc(0.0);
  }
  if (active == FALSE) {
    return SumMPI_dc(0.0);
  }
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_hubbard(
      X, term, list_1, vec, vec, X->Check.idim_max, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    unsigned long int idim_max_buf = 0;
    int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                            &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                        list_1buf, idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_hubbard(
      X, term, list_1buf, v1buf, vec, idim_max_buf, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term_spinlessgc(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (nbodyg_spinless_partner_rank(X, term, myrank, &origin, &active) != 0) {
    return SumMPI_dc(0.0);
  }
  if (active == FALSE) {
    return SumMPI_dc(0.0);
  }
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_spinlessgc(
      X, term, vec, vec, X->Check.idim_max, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    unsigned long int idim_max_buf = 0;
    int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                            &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_spinlessgc(
      X, term, v1buf, vec, idim_max_buf, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term_spinless(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (nbodyg_spinless_partner_rank(X, term, myrank, &origin, &active) != 0) {
    return SumMPI_dc(0.0);
  }
  if (active == FALSE) {
    return SumMPI_dc(0.0);
  }
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_spinless(
      X, term, list_1, vec, vec, X->Check.idim_max, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    unsigned long int idim_max_buf = 0;
    int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                            &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                        list_1buf, idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_spinless(
      X, term, list_1buf, v1buf, vec, idim_max_buf, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term_general_spin_gc(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (nbodyg_general_spin_partner_rank(X, term, myrank, &origin, &active) != 0) {
    return SumMPI_dc(0.0);
  }
  if (active == FALSE) {
    return SumMPI_dc(0.0);
  }
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_general_spin_gc(X, term, vec, vec, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    int ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                            v1buf, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_general_spin_gc(X, term, v1buf, vec, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int mask = 0;
  int origin;
  double complex dam_pr = 0.0;

  nbodyg_rank_flip_mask(X, term, &mask);
  origin = myrank ^ mask;
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank(X, term, vec, vec, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    int ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                            v1buf, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank(X, term, v1buf, vec, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static double complex calc_nbodyg_term_spin(struct BindStruct *X, unsigned int term, double complex *vec)
{
  int mask = 0;
  int origin = myrank;
  int active = TRUE;
  double complex dam_pr = 0.0;

  if (X->Def.iFlgGeneralSpin == TRUE) {
    if (nbodyg_general_spin_partner_rank(X, term, myrank, &origin, &active) != 0) {
      return SumMPI_dc(0.0);
    }
    if (active == FALSE) {
      return SumMPI_dc(0.0);
    }
    if (origin == myrank) {
      dam_pr = expec_nbodyg_term_to_rank_spin(
        X, term, list_1, vec, vec, X->Check.idim_max, myrank);
      return SumMPI_dc(dam_pr);
    }

    /* EXPEC_LOCAL_GUARDED_BEGIN */
    if (ExpecLocalActive()) {
      /* Cross-rank exchange is unreachable in the replicated FullDiag
         basis (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md
         §3); if we ever get here in local mode, fail this state instead
         of touching raw MPI, which would deadlock the state-parallel
         loop. */
      ExpecLocalSetError();
      fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
      return 0.0;
    }
#ifdef MPI
    {
      MPI_Status statusMPI;
      unsigned long int idim_max_buf = 0;
      int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                              &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                              MPI_COMM_WORLD, &statusMPI);
      if (ierr != 0) exitMPI(-1);
      ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                          list_1buf, idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                          MPI_COMM_WORLD, &statusMPI);
      if (ierr != 0) exitMPI(-1);
      ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                          v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                          MPI_COMM_WORLD, &statusMPI);
      if (ierr != 0) exitMPI(-1);
      dam_pr = expec_nbodyg_term_to_rank_spin(
        X, term, list_1buf, v1buf, vec, idim_max_buf, origin);
    }
#else
    fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
    return 0.0;
#endif
    /* EXPEC_LOCAL_GUARDED_END */
    return SumMPI_dc(dam_pr);
  }

  nbodyg_rank_flip_mask(X, term, &mask);
  origin = myrank ^ mask;
  if (origin == myrank) {
    dam_pr = expec_nbodyg_term_to_rank_spin(
      X, term, list_1, vec, vec, X->Check.idim_max, myrank);
    return SumMPI_dc(dam_pr);
  }

  /* EXPEC_LOCAL_GUARDED_BEGIN */
  if (ExpecLocalActive()) {
    /* Cross-rank exchange is unreachable in the replicated FullDiag basis
       (see docs/superpowers/specs/2026-07-11-expec-call-inventory.md §3);
       if we ever get here in local mode, fail this state instead of
       touching raw MPI, which would deadlock the state-parallel loop. */
    ExpecLocalSetError();
    fprintf(stdout, "  Error: cross-rank term reached in ExpecMode local loop.\n");
    return 0.0;
  }
#ifdef MPI
  {
    MPI_Status statusMPI;
    unsigned long int idim_max_buf = 0;
    int ierr = MPI_Sendrecv(&X->Check.idim_max, 1, MPI_UNSIGNED_LONG, origin, 0,
                            &idim_max_buf,      1, MPI_UNSIGNED_LONG, origin, 0,
                            MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(list_1, X->Check.idim_max + 1, MPI_UNSIGNED_LONG, origin, 0,
                        list_1buf, idim_max_buf + 1, MPI_UNSIGNED_LONG, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    ierr = MPI_Sendrecv(vec, X->Check.idim_max + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        v1buf, idim_max_buf + 1, MPI_DOUBLE_COMPLEX, origin, 0,
                        MPI_COMM_WORLD, &statusMPI);
    if (ierr != 0) exitMPI(-1);
    dam_pr = expec_nbodyg_term_to_rank_spin(
      X, term, list_1buf, v1buf, vec, idim_max_buf, origin);
  }
#else
  fprintf(stdoutMPI, "Error: NBodyG reached an MPI-only rank flip path without MPI.\n");
  return 0.0;
#endif
  /* EXPEC_LOCAL_GUARDED_END */
  return SumMPI_dc(dam_pr);
}

static int write_nbodyg_line(FILE *fp, const struct DefineList *D, unsigned int term, double complex value)
{
  unsigned int k;
  const unsigned int n = D->NBodyG_N[term];
  const unsigned int off = D->NBodyG_Offset[term];
  fprintf(fp, "%u", n);
  for (k = 0; k < n; k++) {
    const int *f = D->NBodyG_Factors[off + k];
    fprintf(fp, " %4d %4d %4d %4d", f[0], f[1], f[2], f[3]);
  }
  fprintf(fp, " %.10lf %.10lf\n", creal(value), cimag(value));
  return 0;
}

static int expec_nbodyg_symmetry(struct BindStruct *X, double complex *vec,
                                 FILE *fp)
{
  unsigned int t, k;
  size_t ints = 0, n = 0, off = 0;
  int *index = NULL;
  long *map = NULL;
  struct SymmetryCorrelationOperator *ops = NULL;
  double complex *values = NULL;
  int status = -1, local_error;
  for (t = 0; t < X->Def.NNBodyG; ++t)
    ints += 4U * (size_t)X->Def.NBodyG_CanonicalN[t];
  index = (int *)malloc((ints + 4U) * sizeof(*index));
  map = (long *)malloc(((size_t)X->Def.NNBodyG + 1U) * sizeof(*map));
  ops = (struct SymmetryCorrelationOperator *)calloc(
      (size_t)X->Def.NNBodyG + 1U, sizeof(*ops));
  values = (double complex *)calloc(
      (size_t)X->Def.NNBodyG + 1U, sizeof(*values));
  local_error = index == NULL || map == NULL || ops == NULL || values == NULL;
  if (SymmetryMpiAgreeError(SymmetryMpiCollectivesActive(), local_error) != 0)
    goto done;
  for (t = 0; t < X->Def.NNBodyG; ++t) {
    unsigned int count = X->Def.NBodyG_CanonicalN[t];
    if (X->Def.NBodyG_IsZero[t] != FALSE || count == 0U) {
      map[t] = -1L;
      continue;
    }
    for (k = 0; k < count; ++k)
      memcpy(index + off + 4U * k,
             X->Def.NBodyG_CanonicalFactors[
                 X->Def.NBodyG_CanonicalOffset[t] + k],
             4U * sizeof(*index));
    ops[n].factors = count;
    ops[n].index = index + off;
    map[t] = (long)n++;
    off += 4U * count;
  }
  if (n > 0U && SymmetryCorrelationExpectation(X, vec, ops, n, values) != 0)
    goto done;
  for (t = 0; t < X->Def.NNBodyG; ++t) {
    GreenOutputWriteIndexPrefix(fp, X);
    write_nbodyg_line(fp, &X->Def, t,
                      map[t] >= 0L ? values[map[t]] : 0.0);
  }
  status = 0;
done:
  free(index);
  free(map);
  free(ops);
  free(values);
  return status;
}

static int get_nbodyg_filename(struct BindStruct *X, char *sdt)
{
  switch (X->Def.iCalcType) {
  case Lanczos:
    sprintf(sdt, cFileNameNBodyG_Lanczos, X->Def.CDataFileHead);
    break;
  case TPQCalc:
  case cTPQ:
    sprintf(sdt, cFileNameNBodyG_TPQ, X->Def.CDataFileHead, X->Def.irand, X->Def.istep);
    break;
  case TimeEvolution:
    sprintf(sdt, cFileNameNBodyG_TE, X->Def.CDataFileHead, X->Def.istep);
    break;
  case FullDiag:
  case CG:
    sprintf(sdt, cFileNameNBodyG_FullDiag, X->Def.CDataFileHead, X->Phys.eigen_num);
    break;
  default:
    fprintf(stdoutMPI, "Error: NBodyG does not support this calculation type.\n");
    return -1;
  }
  return 0;
}

int expec_nbodyg(struct BindStruct *X, double complex *vec)
{
  FILE *fp = NULL;
  char sdt[D_FileNameMax];
  unsigned int t;
  int sector_status = 0;

  if (X->Def.NNBodyG < 1) return 0;
  if (nbodyg_is_supported_model(&X->Def) == FALSE) {
    fprintf(stdoutMPI,
            "Error: NBodyG is currently supported only for SpinGC, Spin, "
            "HubbardGC, Hubbard, HubbardNConserved, SpinlessFermionGC, SpinlessFermion, "
            "tJGC, tJ, tJNConserved, KondoGC, Kondo, and KondoNConserved.\n");
    return -1;
  }
  if (get_nbodyg_filename(X, sdt) != 0) return -1;
  {
    int open_failed = GreenOutputKindUsesAggregate(X, GreenOutputNBody)
        ? GreenOutputOpenAggregate(X, GreenOutputNBody, &fp) != 0
        : childfopenMPI(sdt, "w", &fp) != 0;
    /* Only rank 0 opens the real file; agree before any numerical collective. */
    if (GreenOutputAgreeError(X, open_failed) != 0) {
      if (fp != NULL) fclose(fp);
      GreenOutputReportFailure(X, GreenOutputNBody, sdt, "open");
      return -1;
    }
  }

  if (X->Def.iFlgSymmetryBasis == TRUE) {
    sector_status = expec_nbodyg_symmetry(X, vec, fp);
  } else for (t = 0; t < X->Def.NNBodyG; t++) {
    double complex value = 0.0;
    if (X->Def.NBodyG_IsZero[t] == FALSE) {
      if (X->Def.iCalcModel == Spin) value = calc_nbodyg_term_spin(X, t, vec);
      else if (X->Def.iCalcModel == HubbardGC) value = calc_nbodyg_term_hubbardgc(X, t, vec);
      else if (nbodyg_uses_hubbard_list_path(&X->Def) == TRUE) value = calc_nbodyg_term_hubbard(X, t, vec);
      else if (X->Def.iCalcModel == SpinlessFermion) value = calc_nbodyg_term_spinless(X, t, vec);
      else if (X->Def.iCalcModel == SpinlessFermionGC) value = calc_nbodyg_term_spinlessgc(X, t, vec);
      else if (nbodyg_is_general_spin(&X->Def) == TRUE) {
        value = calc_nbodyg_term_general_spin_gc(X, t, vec);
      }
      else value = calc_nbodyg_term(X, t, vec);
    }
    GreenOutputWriteIndexPrefix(fp, X);
    write_nbodyg_line(fp, &X->Def, t, value);
  }

  {
    int close_failed = GreenOutputKindUsesAggregate(X, GreenOutputNBody)
        ? GreenOutputCloseAggregate(GreenOutputNBody, fp) != 0
        : GreenOutputCloseChecked(fp) != 0;
    if (GreenOutputAgreeError(X, sector_status != 0 || close_failed) != 0) {
      if (close_failed) GreenOutputReportFailure(X, GreenOutputNBody, sdt, "close");
      return -1;
    }
  }
  if (sector_status != 0) return -1;
  return 0;
}
