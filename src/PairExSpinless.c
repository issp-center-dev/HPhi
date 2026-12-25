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
/*-------------------------------------------------------------*/
#include "PairExSpinless.h"
#include "mltplyMPISpinlessFermion.h"

int GetPairExcitedState_SpinlessFermion(
    struct BindStruct *X, unsigned int count, int **operators,
    const double complex *coefficients, double complex *output,
    const double complex *vec)
{
  for (unsigned int i = 0; i < count; ++i) {
    const int create_site = operators[i][0];
    const int annihilate_site = operators[i][2];
    if (create_site != annihilate_site) {
      /* The reader already normal-orders type 0, swapping the two sites
       * and negating the coefficient. Do not add the adjoint. */
      ApplySpinlessOneBody(create_site, annihilate_site, X, coefficients[i], output, vec);
      continue;
    }

    /* For type 0, c_i c^dagger_i = 1 - n_i; restore its input coefficient. */
    const int want_occupied = operators[i][4] == 1;
    const double complex coefficient = want_occupied ? coefficients[i] : -coefficients[i];
    const unsigned long mask = X->Def.Tpow[create_site];
    const int inter = (unsigned int)create_site >= X->Def.Nsite;
    const int fixed_n = X->Def.iCalcModel == SpinlessFermion;
#pragma omp parallel for
    for (unsigned long j = 1; j <= X->Large.i_max; ++j) {
      const unsigned long word = inter ? (unsigned long)myrank : (fixed_n ? list_1[j] : j - 1);
      if (((word & mask) != 0) == want_occupied) output[j] += coefficient * vec[j];
    }
  }
  return TRUE;
}
