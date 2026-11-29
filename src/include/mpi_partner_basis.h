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
#ifndef HPHI_MPI_PARTNER_BASIS_H
#define HPHI_MPI_PARTNER_BASIS_H

#include "struct.h"

int PartnerBasisPrepare(struct BindStruct *X);
const long unsigned int *PartnerBasisList(struct BindStruct *X, int origin,
                                          long unsigned int *idim);

#endif /* HPHI_MPI_PARTNER_BASIS_H */
