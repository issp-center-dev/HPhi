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
#pragma once
#include "Common.h"

int SetupSpectrumBlock(const struct DefineList *X);

int CalcSpectrumByBlockBiCG(
  struct EDMainCalStruct *X,
  double complex *v1Org,
  double complex OmegaOrg,
  int idx,
  int Nomega,
  double complex *dcomega,
  int nKet,
  unsigned int *ket_N,
  int ***ket_ops,
  double complex **ket_para,
  int nBra,
  unsigned int *bra_N,
  int ***bra_ops,
  double complex **bra_para,
  int isPair,
  double complex *spec
);
