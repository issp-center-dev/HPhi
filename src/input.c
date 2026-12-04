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
#include "input.h"
#include "wrapperMPI.h"

int inputHam(struct BindStruct *X)
{
  char name[D_FileNameMax], path[D_FileNameMax];
  int length = snprintf(name, sizeof(name), cFileNamePhys_FullDiag_Ham, X->Def.CDataFileHead);
  if (length < 0 || (size_t)length >= sizeof(name)) return -1;
  length = snprintf(path, sizeof(path), "%s%s", cParentOutputFolder, name);
  if (length < 0 || (size_t)length >= sizeof(path)) {
    fprintf(stdoutMPI, "Error: Hamiltonian input filename is too long.\n");
    return -1;
  }
  return ReadFullDiagHamiltonianMatrix(path, X->Check.idim_max, NULL);
}
