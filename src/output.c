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
#include "output.h"
#include "FileIO.h"
#include "wrapperMPI.h"


/* Only rank zero writes the gathered eigenstate observables. */
static int write_full_diag_observables(const struct BindStruct *X) {
  FILE *fp;
  char sdt[D_FileNameMax];
  int length;
  /* sz() maps number-only sectors to the corresponding fixed-Sz model
     for matrix operations. Keep the input sector in the output name. */
  switch (X->Def.iCalcModelInput) {
    case HubbardNConserved:
    case tJNConserved:
    case KondoNConserved:
      length = snprintf(sdt, sizeof(sdt), cFileNamePhys_FullDiag_NCond,
                        X->Def.CDataFileHead, X->Def.NCond);
      break;
    case Spin:
      if (X->Def.iFlgGeneralSpin == TRUE) {
        length = snprintf(sdt, sizeof(sdt), cFileNamePhys_FullDiag_GeneralSpin,
                          X->Def.CDataFileHead, X->Def.Total2SzMPI);
        break;
      }
      /* fall through */
    case Hubbard:
    case tJ:
    case Kondo:
    case SpinlessFermion: /* canonical: Nup=Ncond, Ndown=0 (readdef.c) */
      length = snprintf(sdt, sizeof(sdt), cFileNamePhys_FullDiag,
                        X->Def.CDataFileHead, X->Def.Nup, X->Def.Ndown);
      break;
    case SpinGC:
    case HubbardGC:
    case KondoGC:
    case tJGC:
    case SpinlessFermionGC:
      length = snprintf(sdt, sizeof(sdt), cFileNamePhys_FullDiag_GC, X->Def.CDataFileHead);
      break;
    default:
      /* Leaving sdt uninitialized here would open a garbage filename and
         fail the whole FullDiag run; the two spinless models were formerly
         missing above and hit exactly that. Any model reaching here is a
         genuine gap -- fail loudly instead of writing to random memory. */
      fprintf(stdoutMPI,
              "Error: output(): no FullDiag phys-output filename rule for "
              "CalcModel %d.\n", X->Def.iCalcModelInput);
      return -1;
  }
  if (length < 0 || (size_t)length >= sizeof(sdt) - strlen(cParentOutputFolder)) {
    fprintf(stdoutMPI, "Error: cannot format the FullDiag phys-output filename.\n");
    return -1;
  }
  if (childfopenMPI(sdt, "w", &fp) != 0) {
    return -1;
  }
  fprintf(fp, "  <H>         <N>        <Sz>       <S2>       <D> \n");
  for (unsigned long i = 0; i < X->Check.idim_max && !ferror(fp); ++i) {
    /* A spin model has one particle per site at every magnetization. */
    double particles = (X->Def.iCalcModel == Spin || X->Def.iCalcModel == SpinGC)
        ? X->Def.NsiteMPI : X->Phys.all_num_up[i] + X->Phys.all_num_down[i];
    fprintf(fp, " %10lf %10lf %10lf %10lf %10lf\n", X->Phys.all_energy[i], particles, X->Phys.all_sz[i],
            X->Phys.all_s2[i], X->Phys.all_doublon[i]);
  }
  int failed = ferror(fp) != 0;
  if (fclose(fp) != 0) failed = 1;
  if (failed) {
    fprintf(stdoutMPI, "Error: could not write FullDiag observables file %s.\n", sdt);
    return -1;
  }
  return 0;
}

int output(struct BindStruct *X) {
  if (X->Def.iCalcType != FullDiag) {
    fprintf(stdoutMPI, "Error: output function is used only for FullDiag mode.\n");
    return -1;
  }
  int failed = myrank == 0 && write_full_diag_observables(X) != 0;
  return SumMPI_i(failed) == 0 ? 0 : -1;
}

/// \brief output Hamiltonian only used for FullDiag mode
/// \note global: [in] Ham
/// \param [in] X Struct to get information about file header names, dimension of hirbert space.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.

int outputHam(struct BindStruct *X){
  long int i=0;
  long int j=0;
  long int imax = X->Check.idim_max;
  long int ihermite=0;
  FILE *fp;
  char sdt[D_FileNameMax];
  int length = snprintf(sdt, sizeof(sdt), cFileNamePhys_FullDiag_Ham, X->Def.CDataFileHead);
  if (length < 0 || (size_t)length >= sizeof(sdt) - strlen(cParentOutputFolder)) {
    fprintf(stdoutMPI, "Error: Hamiltonian output filename is too long.\n");
    return -1;
  }
  int failed = 0;
  if (myrank == 0) {
    if (childfopenMPI(sdt, "w", &fp) != 0) failed = 1;
  }
  if (SumMPI_i(failed) != 0) return -1;

  if (myrank == 0) {
#pragma omp parallel for default(none) reduction(+:ihermite) firstprivate(imax) private(i, j) shared(Ham)
    for (i = 1; i <= imax; ++i) {
      for (j = 1; j <= i; ++j) {
        if (Ham[i][j] != 0.0) ++ihermite;
      }
    }
    fputs("%%MatrixMarket matrix coordinate complex hermitian\n", fp);
    fprintf(fp, "%ld %ld %ld\n", imax, imax, ihermite);
    for (i = 1; i <= imax && !ferror(fp); ++i) {
      for (j = 1; j <= i; ++j) {
        if (Ham[i][j] != 0.0)
          fprintf(fp, "%ld %ld %.17g %.17g\n", i, j, creal(Ham[i][j]), cimag(Ham[i][j]));
      }
    }
    failed = ferror(fp) != 0;
    if (fclose(fp) != 0) failed = 1;
    if (failed) fprintf(stdoutMPI, "Error: could not write Hamiltonian file %s.\n", sdt);
  }
  return SumMPI_i(failed) == 0 ? 0 : -1;
}
