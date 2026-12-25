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
/*-------------------------------------------------------------
 *[ver.2008.11.4]
 *  Read Definition files
 *-------------------------------------------------------------
 * Copyright (C) 2007-2009 Daisuke Tahara. All rights reserved.
 *-------------------------------------------------------------*/


/*=================================================================================================*/

/**
 * @file   readdef.c
 * 
 * @brief  File to define functions of reading input files
 * 
 * 
 */


#include "Common.h"
#include "readdef.h"
#include "version.h"
#include "nbody_interall.h"
#include "nbody_correlation.h"
#include "anomalous_pair.h"
#include "symmetry_basis_io.h"
#include "symmetry_kondo.h"
#ifdef MPI
#include <mpi.h>
#endif
#include <ctype.h>
#include <limits.h>
#include "LogMessage.h"
#include "wrapperMPI.h"
#include "common/setmemory.h"

/**
 * Keyword List in NameListFile.
 **/

static char cKWListOfFileNameList[][D_CharTmpReadDef]={
  "CalcMod",
  "ModPara",
  "LocSpin",
  "Trans",
  "CoulombIntra",
  "CoulombInter",
  "Hund",
  "PairHop",
  "Exchange",
  "InterAll",
  "OneBodyG",
  "TwoBodyG",
  "PairLift",
  "Ising",
  "Boost",
  "SingleExcitation",
  "PairExcitation",
  "SpectrumVec",
  "Laser",
  "TEOneBody",
  "TETwoBody",
  "ThreeBodyG",
  "FourBodyG",
  "SixBodyG",
  "InvTemp",
  "SingleExcitationBra",
  "PairExcitationBra",
  "NBodyInterAll",
  "NBodyG",
  "AnomalousTerm",
  "AnomalousG",
  "TransSym"
};

int D_iKWNumDef = sizeof(cKWListOfFileNameList)/sizeof(cKWListOfFileNameList[0]);

/**
 * File Name List in NameListFile.
 **/
static char (*cFileNameListFile)[D_CharTmpReadDef];

/* Aggregate in the input convention H_1 = -sum(t_ij c_i^dagger c_j).
 * The caller reserves declared transfers + one row per InterAll row. */
static int AppendTransfer(unsigned int *count, unsigned int capacity,
                          int **indices, double complex *values,
                          int i, int s, int j, int t, double complex value)
{
  for (unsigned int p = 0; p < *count; ++p) {
    if (indices[p][0] == i && indices[p][1] == s &&
        indices[p][2] == j && indices[p][3] == t) {
      values[p] += value;
      return 0;
    }
  }
  if (*count >= capacity) {
    fprintf(stdoutMPI, "Error: insufficient transfer capacity during InterAll normalization.\n");
    return -1;
  }
  unsigned int p = (*count)++;
  indices[p][0] = i; indices[p][1] = s;
  indices[p][2] = j; indices[p][3] = t;
  values[p] = value;
  return 0;
}

/* Each factor is (site, spin_out, site, spin_in). Identical rows have
 * already been summed. Remove cancelled off-sector terms before the matvec. */
static int FilterFixedSzTerms(const char *keyword, int factors, unsigned int *count,
                              int **indices, double complex *values)
{
  unsigned int kept = 0;
  for (unsigned int i = 0; i < *count; ++i) {
    const int *row = indices[i];
    long long spin_change = 0;
    for (int f = 0; f < factors; ++f) {
      spin_change += (long long)row[4 * f + 1] - row[4 * f + 3];
    }
    if (spin_change != 0) {
      if (values[i] == 0.0) continue;
      fprintf(stdoutMPI, "Error: %s term does not conserve total Sz:", keyword);
      for (int j = 0; j < 4 * factors; ++j) fprintf(stdoutMPI, " %d", row[j]);
      fprintf(stdoutMPI, "\n");
      return -1;
    }
    if (kept != i) {
      memcpy(indices[kept], row, 4 * factors * sizeof(*row));
      values[kept] = values[i];
    }
    ++kept;
  }
  *count = kept;
  return 0;
}

int CheckTETransferHermite(struct DefineList *X,
                           const int NTETrans,
                           const int idx);


int CheckInterAllCondition(
        int iCalcModel,
        int Nsite,
        int iFlgGeneralSpin,
        int iFlgSymmetryBasis,
        int *iLocSpin,
        int isite1, int isigma1,
        int isite2, int isigma2,
        int isite3, int isigma3,
        int isite4, int isigma4
);

/* Hash table from the eight indices of an InterAll row to the row number,
 * so that InputInterAllInfo finds a repeated row without scanning all rows. */
struct InterAllRowIndex {
  unsigned int *slot; /* row number + 1; 0 marks an empty slot */
  unsigned long mask;
};

static int InterAllRowIndexInit(struct InterAllRowIndex *index, int capacity);
static void InterAllRowIndexFree(struct InterAllRowIndex *index);

int InputInterAllInfo(
        int *icnt_interall,
        int **iInterAllInfo,
        double complex *cInterAllValue,
        int isite1, int isigma1,
        int isite2, int isigma2,
        int isite3, int isigma3,
        int isite4, int isigma4,
        double re_value, double im_value,
        struct InterAllRowIndex *index
);


/**
 * @brief Error Function of reading def files.
 * @param[in] defname name of def file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int ReadDefFileError(
                     const char *defname
                     ){
  fprintf(stdoutMPI, cErrReadDefFile, defname);
  return (-1);
}

/**
 * @brief Function of Validating value.
 * @param[in] icheckValue value to validate.
 * @param[in] ilowestValue lowest value which icheckValue can be set.
 * @param[in] iHighestValue heighest value which icheckValue can be set.
 * @retval 0 value is correct.
 * @retval -1 value is incorrect.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int ValidateValue(
                  const int icheckValue,
                  const int ilowestValue, 
                  const int iHighestValue
                  ){

  if(icheckValue < ilowestValue || icheckValue > iHighestValue){
    return(-1);
  }
  return 0;
}

/**
 * @brief Function of Checking keyword in NameList file.
 * @param[in] cKW keyword candidate
 * @param[in] cKWList Reffercnce of keyword List
 * @param[in] iSizeOfKWidx number of keyword
 * @param[out] iKWidx index of keyword
 * @retval 0 keyword is correct.
 * @retval -1 keyword is incorrect.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckKW(
            const char* cKW,
            char  cKWList[][D_CharTmpReadDef],
            int iSizeOfKWidx,
            int* iKWidx
            ){
  *iKWidx=-1;
  int itmpKWidx;
  int iret=-1;
  for(itmpKWidx=0; itmpKWidx<iSizeOfKWidx; itmpKWidx++){
    if(strcmp(cKW,"")==0){
      break;
    }
    else if(CheckWords(cKW, cKWList[itmpKWidx])==0){
      iret=0;
      *iKWidx=itmpKWidx;
    }
  }
  return iret;
}

/**
 * @brief Function of Getting keyword and it's variable from characters.
 * @param[in] ctmpLine characters including keyword and it's variable 
 * @param[out] ctmp keyword
 * @param[out] itmp variable for a keyword
 * @retval 0 keyword and it's variable are obtained.
 * @retval 1 ctmpLine is a comment line.
 * @retval -1 format of ctmpLine is incorrect.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int GetKWWithIdx(
                 char *ctmpLine,
                 char *ctmp,
                 int *itmp
                 )
{
  char *ctmpRead;
  char *cerror;
  char csplit[] = " ,.\t\n";
  if(*ctmpLine=='\n') return 1;
  ctmpRead = strtok(ctmpLine, csplit);
  if(strncmp(ctmpRead, "=", 1)==0 || strncmp(ctmpRead, "#", 1)==0 || ctmpRead==NULL){
    return 1;
  }
  strcpy(ctmp, ctmpRead);
    
  ctmpRead = strtok( NULL, csplit );
  *itmp = strtol(ctmpRead, &cerror, 0);
  //if ctmpRead is not integer type
  if(*cerror != '\0'){
    fprintf(stdoutMPI, cErrDefFileFormat, cerror);
    return(-1);
  }

  ctmpRead = strtok( NULL, csplit );
  if(ctmpRead != NULL){
    fprintf(stdoutMPI, cErrDefFileFormat, ctmpRead);
    return(-1);
  }
    
  return 0;
}

/**
 * @brief Resolve the FullDiag solver backend from the Solver keyword and
 * legacy keywords (ScaLAPACK, NGPU), following the precedence table in
 * docs/superpowers/specs/2026-07-10-elpa-fulldiag-design.md section 2.
 * On return X->iSolver is one of SOLVER_*, and X->iNGPU has its
 * solver-dependent default applied when NGPU was not explicitly given.
 */
static int ResolveSolver(struct DefineList *X, const char *defname) {
  if (X->iFlgSolverSpec == 0) {
    /* Legacy resolution preserves the established FullDiag precedence.
       Compile-time NGPU default (2 on _MAGMA builds) applies here. For a
       non-FullDiag calculation, the deprecated ScaLAPACK flag is ignored
       below so it cannot disable MPI site decomposition. */
    if (X->iNGPU > 0) {
#ifdef _MAGMA
      X->iSolver = SOLVER_MAGMA;
#else
      fprintf(stdoutMPI, "Warning: MAGMA is not used in this calculation.");
      X->iSolver = SOLVER_LAPACK;
#endif
    }
    else if (X->iFlgScaLAPACK == 1) {
      X->iSolver = SOLVER_SCALAPACK;
    }
    else {
      X->iSolver = SOLVER_LAPACK;
    }
    /* Unlike an explicit Solver value, keep legacy inputs runnable: outside
       FullDiag, warn and ignore ScaLAPACK instead of turning an input that
       previously ran into a hard error. Clearing the internal flag restores
       the normal MPI site decomposition for Lanczos/LOBPCG/TPQ. */
    if (X->iCalcType != FullDiag && X->iFlgScaLAPACK == 1) {
      fprintf(stdoutMPI, cWarnScaLAPACKCalcType, defname, X->iCalcType);
      X->iFlgScaLAPACK = 0;
      if (X->iSolver == SOLVER_SCALAPACK) X->iSolver = SOLVER_LAPACK;
    }
    return 0;
  }

  /* Explicit Solver always wins; warn about conflicting legacy keywords. */
  if (ValidateValue(X->iSolver, 0, NUM_SOLVER - 1)) {
    fprintf(stdoutMPI, cErrSolver, defname);
    return -1;
  }
  /* Solver is an explicit FullDiag backend selector. Without this guard,
     Solver 1/3 on Lanczos/LOBPCG/TPQ never invokes that backend but still
     sets iFlgScaLAPACK below, silently disabling MPI site decomposition and
     replicating the Hilbert space on every rank. Solver 0 remains accepted
     for compatibility because it is also the default/no-op value. */
  if (X->iCalcType != FullDiag && X->iSolver != SOLVER_LAPACK) {
    fprintf(stdoutMPI, cErrSolverCalcType, defname, X->iSolver);
    return -1;
  }
  if (X->iFlgScaLAPACK == 1 && X->iSolver != SOLVER_SCALAPACK) {
    fprintf(stdoutMPI, cWarnSolverConflict, defname, "ScaLAPACK");
    X->iFlgScaLAPACK = 0;
  }
  if (X->iFlgNGPUSpec == 0) {
    X->iNGPU = (X->iSolver == SOLVER_MAGMA) ? 2 : 0;
  }
#ifndef _SCALAPACK
  if (X->iSolver == SOLVER_SCALAPACK) {
    fprintf(stdoutMPI, cErrSolverBuild, defname, X->iSolver, "ScaLAPACK");
    return -1;
  }
#endif
#ifndef _MAGMA
  if (X->iSolver == SOLVER_MAGMA) {
    fprintf(stdoutMPI, cErrSolverBuild, defname, X->iSolver, "MAGMA");
    return -1;
  }
#endif
#ifndef _ELPA
  if (X->iSolver == SOLVER_ELPA) {
    fprintf(stdoutMPI, cErrSolverBuild, defname, X->iSolver, "ELPA (USE_ELPA=ON)");
    return -1;
  }
#endif
#ifndef _ELPA_GPU
  if (X->iSolver == SOLVER_ELPA && X->iNGPU >= 1) {
    fprintf(stdoutMPI, cErrElpaGPUBuild, defname);
    return -1;
  }
#endif
  /* Explicit Solver 2 (MAGMA) with explicit NGPU 0 passes the generic
     X->iNGPU < 0 check further below (0 is not negative) but would then
     fail later inside diag_magma_cmp() at runtime. Reject it here instead.
     Only reachable on _MAGMA builds: on non-MAGMA builds the #ifndef _MAGMA
     block above already returns -1 for SOLVER_MAGMA. */
  if (X->iSolver == SOLVER_MAGMA && X->iNGPU == 0) {
    fprintf(stdoutMPI, cErrCUDA, defname);
    return -1;
  }
  /* iFlgScaLAPACK now doubles as the internal "distributed-eigenvector
     FullDiag" flag consumed by the multi-process gates in HPhiMain.c
     (iCalcType==FullDiag && iFlgScaLAPACK==0 && nproc!=1 -> error),
     check.c, and CheckMPI.c (iFlgScaLAPACK==1 -> replicated Hilbert-space
     treatment, NsiteMPI=Nsite, no site separation). The user-facing
     ScaLAPACK keyword is deprecated in favor of Solver, but this flag must
     still be derived from the resolved solver so Solver 1 (ScaLAPACK) and
     Solver 3 (ELPA) reach those gates the same way the legacy ScaLAPACK
     keyword did. This assignment runs after the conflict-normalization
     branch above, so an explicit conflicting legacy ScaLAPACK keyword does
     not survive into the final value. */
  X->iFlgScaLAPACK = (X->iSolver == SOLVER_SCALAPACK || X->iSolver == SOLVER_ELPA) ? 1 : 0;
  return 0;
}

/**
 * @brief Function of Reading calcmod file.
 * @param[in] defname file name to read.
 * @param[out] X Define List for getting flags of calc-mode.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int ReadcalcmodFile(
                    const char *defname,
                    struct DefineList *X
                    )
{
  FILE *fp;
  int itmp, iret;
  char ctmpLine[D_CharTmpReadDef+D_CharKWDMAX];
  char ctmp[D_CharKWDMAX];
  X->iCalcType=0;
  X->iFlgFiniteTemperature=0;
  X->iCalcModel=0;
  X->iOutputMode=0;
  X->iCalcEigenVec=0;
  X->iInitialVecType=0;
  X->iOutputEigenVec=0;
  X->iInputEigenVec=0;
  X->iOutputHam=0;
  X->iInputHam=0;
  X->iOutputExVec = 0;
  X->iOutputDataHead=0;
  X->iOutputGreenFormat=OUTPUTGREENFORMAT_SPLIT;
  X->iFlgCalcSpec=0;
  X->iReStart=0;
  X->iFlgMPI=0;
  X->iFlgScaLAPACK=0;
  X->iFlgInvalidProc=0;
#ifdef _MAGMA
  X->iNGPU=2;
#else
  X->iNGPU=0;
#endif
  X->iSolver = -1;      /* unresolved; fixed up by ResolveSolver() below */
  X->iFlgSolverSpec = 0;
  X->iFlgNGPUSpec = 0;
  X->iExpecMode = EXPECMODE_SERIAL;
  X->iMatvecMode = MATVECMODE_ONTHEFLY;
  /*=======================================================================*/
  fp = fopenMPI(defname, "r");
  if(fp==NULL) return ReadDefFileError(defname);
  /* read Parameters from calcmod.def*/
  while( fgetsMPI(ctmpLine, D_CharTmpReadDef+D_CharKWDMAX, fp)!=NULL ){
    if( (iret=GetKWWithIdx(ctmpLine, ctmp, &itmp)) !=0){
      if(iret==1) continue;
      return(-1);
    }   
    if(CheckWords(ctmp, "CalcType")==0){
      X->iCalcType=itmp;
    }
    else if(CheckWords(ctmp, "FlgFiniteTemperature")==0){
      X->iFlgFiniteTemperature = itmp;
    }
    else if(CheckWords(ctmp, "CalcModel")==0){
      X->iCalcModel=itmp;
    }
    else if(CheckWords(ctmp, "OutputMode")==0){
      X->iOutputMode=itmp;
    }
    else if(CheckWords(ctmp, "CalcEigenVec")==0){
      X->iCalcEigenVec=itmp;
    }
    else if(CheckWords(ctmp, "InitialVecType")==0){
      X->iInitialVecType=itmp;
    }
    else if(CheckWords(ctmp, "OutputEigenVec")==0 || CheckWords(ctmp, "OEV")==0){
      X->iOutputEigenVec=itmp;
    }
    else if(CheckWords(ctmp, "InputEigenVec")==0 || CheckWords(ctmp, "IEV")==0){
      X->iInputEigenVec=itmp;
    }
    else if(CheckWords(ctmp, "OutputHam")==0){
      X->iOutputHam=itmp;
    }
    else if(CheckWords(ctmp, "InputHam")==0){
      X->iInputHam=itmp;
    }
    else if(CheckWords(ctmp, "OutputExcitedVec")==0|| CheckWords(ctmp, "OutputExVec")==0){
      X->iOutputExVec=itmp;
    }
    else if(CheckWords(ctmp, "OutputDataHead")==0){
      X->iOutputDataHead=itmp;
    }
    else if(CheckWords(ctmp, "OutputGreenFormat")==0){
      X->iOutputGreenFormat=itmp;
    }
    else if(CheckWords(ctmp, "CalcSpec")==0 || CheckWords(ctmp, "CalcSpectrum")==0){
      X->iFlgCalcSpec=itmp;
    }
    else if(CheckWords(ctmp, "ReStart")==0){
      X->iReStart=itmp;
    }
    else if(CheckWords(ctmp, "NGPU")==0){
        X->iNGPU=itmp;
        X->iFlgNGPUSpec=1;
    }
    else if(CheckWords(ctmp, "Solver")==0){
        X->iSolver=itmp;
        X->iFlgSolverSpec=1;
    }
    else if(CheckWords(ctmp, "ExpecMode")==0){
        X->iExpecMode=itmp;
    }
    else if(CheckWords(ctmp, "MatvecMode")==0){
        X->iMatvecMode=itmp;
    }
    else if(CheckWords(ctmp, "ScaLAPACK")==0){
      fprintf(stdoutMPI, cWarnScaLAPACKDep, defname);
#ifdef _SCALAPACK
      X->iFlgScaLAPACK=itmp;
#endif
    }
    else{
      fprintf(stdoutMPI, cErrDefFileParam, defname, ctmp);
      return(-1);
    }
  }
  fclose(fp);
    
  /* Check values*/
  if(ValidateValue(X->iCalcModel, 0, NUM_CALCMODEL-1)){
    fprintf(stdoutMPI,cErrCalcModel, defname);
    return (-1);
  }
  if(X->iCalcModel == HubbardNConserved ||
     X->iCalcModel == tJNConserved ||
     X->iCalcModel == KondoNConserved){
    fprintf(stdoutMPI,
            "Error in %s\n CalcModel %d is reserved for internal use. "
            "Specify the base model and let HPhi choose the number-conserved variant from the conserved quantities.\n",
            defname, X->iCalcModel);
    return (-1);
  }
  if(ValidateValue(X->iCalcType, 0, NUM_CALCTYPE-1)){
    fprintf(stdoutMPI, cErrCalcType, defname);
    return (-1);
  }
  if(ValidateValue(X->iOutputMode, 0, NUM_OUTPUTMODE-1)){
    fprintf(stdoutMPI, cErrOutputMode, defname);
    return (-1);
  }
  if(ValidateValue(X->iOutputGreenFormat, 0, NUM_OUTPUTGREENFORMAT-1)){
    fprintf(stdoutMPI, cErrOutputGreenFormat, defname);
    return (-1);
  }
  
  if(ValidateValue(X->iCalcEigenVec, -1, NUM_CALCEIGENVEC-1)){
    fprintf(stdoutMPI, cErrCalcEigenVec, defname);
    return (-1);
  }
  
  if(ValidateValue(X->iInitialVecType, -1, NUM_SETINITAILVEC-1)){
    fprintf(stdoutMPI, cErrSetIniVec, defname);
    return (-1);
  }

  if(ValidateValue(X->iOutputHam, 0, NUM_OUTPUTHAM-1)){
    fprintf(stdoutMPI, cErrOutputHam, defname);
    return (-1);
  }
  if(ValidateValue(X->iInputHam, 0, NUM_INPUTHAM-1)){
    fprintf(stdoutMPI, cErrInputHam, defname);
    return (-1);
  }
  if(X->iInputHam == 1 && X->iOutputHam==1){
    fprintf(stdoutMPI, cErrInputOutputHam, defname);
    return (-1);
  }
  if(ValidateValue(X->iReStart, 0, NUM_RESTART-1)){
    fprintf(stdoutMPI, cErrRestart, defname);
    return (-1);
  }
  if (ResolveSolver(X, defname) != 0) {
    return (-1);
  }
  if(X->iNGPU < 0){
    fprintf(stdoutMPI, cErrCUDA, defname);
    return (-1);
  }
  if(ValidateValue(X->iFlgScaLAPACK, 0, 1)){
    fprintf(stdoutMPI, cErrCUDA, defname);
    return (-1);
  }

  /* In the case of Full Diagonalization method(iCalcType=2)*/
  if(X->iCalcType==2 && ValidateValue(X->iFlgFiniteTemperature, 0, 1)){
    fprintf(stdoutMPI, cErrFiniteTemp, defname);
    return (-1);
  }

  if(X->iCalcType !=2 && X->iOutputHam ==TRUE) {
    fprintf(stdoutMPI, cErrOutputHamForFullDiag, defname);
    return (-1);
  }

  /* CalcSpectrumByFullDiag() (src/CalcSpectrumByFullDiag.c) reads eigenvectors
     out of L_vec after calling lapack_diag(). SOLVER_ELPA never fills L_vec
     (eigenvectors stay distributed in Z_vec; see lapack_diag_elpa()), and
     SOLVER_SCALAPACK with nproc>1 takes the same distributed-Z_vec path
     (diag_scalapack_cmp() in lapack_diag()), so both would silently read
     stale/garbage L_vec. Reject at startup rather than compute wrong spectra.
     SOLVER_SCALAPACK with nproc==1 is fine: lapack_diag() falls back to the
     replicated ZHEEVall()/L_vec path in that case. */
  if (X->iCalcType == FullDiag && X->iFlgCalcSpec != CALCSPEC_NOT) {
    /* The Lehmann solver reads an excited vector and diagonalizes the
       Hamiltonian directly. It has no Krylov restart data to read or save. */
    if (X->iFlgCalcSpec != RECALC_NOT) {
      fprintf(stdoutMPI, "Error: FullDiag spectra require CalcSpec=1 and an input eigenvector. "
              "CalcSpec=%d requests Krylov restart data.\n", X->iFlgCalcSpec);
      return -1;
    }
    if (X->iSolver == SOLVER_ELPA ||
        (X->iSolver == SOLVER_SCALAPACK && nproc > 1)) {
      fprintf(stdoutMPI, cErrSpectrumFullDiagSolver, defname, X->iSolver);
      return (-1);
    }
  }

  /* ExpecMode selects the observable-evaluation kernel for FullDiag
     (distributed-eigenvector solvers only). readdef checks range and
     CalcType/Solver eligibility, and demotes nproc==1 runs to serial here
     (single-process results are identical either way). The 3a "trace
     kernels not available -> demote 2 to 1" downgrade is NOT done here: it
     happens at the phys dispatch level (Task 6) so that 3b's introduction of
     real trace kernels does not require touching readdef again. */
  /* MatvecMode: only the range is checked here; eligibility (single process,
     CalcType, ...) and the memory limit are decided in MltplyCsrSetup(),
     which reverts to 0 with an INFO line. */
  if (ValidateValue(X->iMatvecMode, 0, NUM_MATVECMODE - 1)) {
    fprintf(stdoutMPI, cErrMatvecMode, defname);
    return (-1);
  }

  if (ValidateValue(X->iExpecMode, 0, NUM_EXPECMODE - 1)) {
    fprintf(stdoutMPI, cErrExpecMode, defname);
    return (-1);
  }
  if (X->iExpecMode != EXPECMODE_SERIAL) {
    if (X->iCalcType != FullDiag ||
        (X->iSolver != SOLVER_SCALAPACK && X->iSolver != SOLVER_ELPA)) {
      fprintf(stdoutMPI, cErrExpecMode, defname);
      return (-1);
    }
    if (nproc == 1) {
      fprintf(stdoutMPI,
        "  INFO: ExpecMode reverts to 0 for a single process (results are identical).\n");
      X->iExpecMode = EXPECMODE_SERIAL;
    }
  }

  return 0;
}

/**
 * @brief Function of Fitting FileName
 * @param[in]  cFileListNameFile file for getting names of input files.
 * @param[out] cFileNameList arrays for getting names of input files.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int GetFileName(
                const char* cFileListNameFile,
                char cFileNameList[][D_CharTmpReadDef]
                )
{
  FILE *fplist;
  int itmpKWidx=-1;
  const char *whitespace = " \t\r\n\v\f";
  char *ctmpKW, *ctmpFileName;
  /* Room for 255 bytes of content, CRLF, and the terminating NUL. */
  char ctmp2[258] = {0};
  int i;
  for(i=0; i< D_iKWNumDef; i++){
    strcpy(cFileNameList[i],"");
  }

  fplist = fopenMPI(cFileListNameFile, "r");
  if(fplist==NULL) return ReadDefFileError(cFileListNameFile);

  while(fgetsMPIAllowComments(ctmp2, sizeof(ctmp2), fplist) != NULL){
    size_t line_len = strlen(ctmp2);
    if(line_len > 0 && ctmp2[line_len - 1] == '\n') line_len--;
    if(line_len > 0 && ctmp2[line_len - 1] == '\r') line_len--;
    /* Never interpret a truncated line as a complete keyword/file pair. */
    if(line_len > 255){
      fprintf(stdoutMPI, "Error: namelist line exceeds 255 bytes in %s.\n",
              cFileListNameFile);
      fclose(fplist);
      return(-1);
    }
    ctmpKW = ctmp2 + strspn(ctmp2, whitespace);
    if(*ctmpKW == '#' || *ctmpKW == '\0'){
      continue;
    }
    /* Split the first two whitespace-delimited words in the initialized line.
       As before, trailing words (including inline comments) are ignored. */
    ctmpFileName = ctmpKW + strcspn(ctmpKW, whitespace);
    if(*ctmpFileName != '\0') *ctmpFileName++ = '\0';
    ctmpFileName += strspn(ctmpFileName, whitespace);
    if(*ctmpFileName == '\0'){
      fprintf(stdoutMPI, cErrKW_InCorPair, cFileListNameFile);
      fclose(fplist);
      return(-1);
    }
    ctmpFileName[strcspn(ctmpFileName, whitespace)] = '\0';
    if(strlen(ctmpFileName) >= sizeof(cFileNameList[0])){
      fprintf(stdoutMPI, "Error: namelist filename exceeds %zu bytes in %s.\n",
              sizeof(cFileNameList[0]) - 1, cFileListNameFile);
      fclose(fplist);
      return(-1);
    }
    /*!< Check KW */
    if( CheckKW(ctmpKW, cKWListOfFileNameList, D_iKWNumDef, &itmpKWidx)!=0 ){
      fprintf(stdoutMPI, cErrKW, ctmpKW, cFileListNameFile);
      fprintf(stdoutMPI, "%s", cErrKW_ShowList);
      for(i=0; i<D_iKWNumDef;i++){
        fprintf(stdoutMPI, "%s \n", cKWListOfFileNameList[i]);
      }
      fclose(fplist);
      return(-1);
    }
    /*!< Check cFileNameList to prevent from double registering the file name */
    if(strcmp(cFileNameList[itmpKWidx], "") !=0){
      fprintf(stdoutMPI, cErrKW_Same, cFileListNameFile);
      fclose(fplist);
      return(-1);
    }

    /*!< Copy FileName */
    strcpy(cFileNameList[itmpKWidx], ctmpFileName);
  }
  fclose(fplist);  
  return 0;
}

static int IsSkippableNBodyLine(const char *line)
{
  const unsigned char *p = (const unsigned char *)line;
  while (isspace(*p)) p++;
  return (*p == '\0' || *p == '#');
}

static char *ReadNBodyLineMPI(FILE *fp, size_t *len)
{
  char *line = NULL;
  size_t cap = 0;
  size_t n = 0;
  unsigned long blen = 0;

  if (myrank == 0) {
    for (;;) {
      int ch;
      n = 0;
      if (cap == 0) {
        cap = 256;
        line = (char *)malloc(cap);
        if (line == NULL) {
          fprintf(stdoutMPI, "Error: Failed to allocate NBody line buffer.\n");
          exitMPI(-1);
        }
      }
      while ((ch = fgetc(fp)) != EOF) {
        if (n + 2 > cap) {
          char *tmp;
          cap *= 2;
          tmp = (char *)realloc(line, cap);
          if (tmp == NULL) {
            fprintf(stdoutMPI, "Error: Failed to grow NBody line buffer.\n");
            free(line);
            exitMPI(-1);
          }
          line = tmp;
        }
        line[n++] = (char)ch;
        if (ch == '\n') break;
      }
      if (n == 0 && ch == EOF) {
        free(line);
        line = NULL;
        blen = 0;
        break;
      }
      line[n] = '\0';
      if (IsSkippableNBodyLine(line)) continue;
      blen = (unsigned long)(n + 1);
      break;
    }
  }

#ifdef MPI
  if (blen > (unsigned long)INT_MAX) {
    fprintf(stdoutMPI, "Error: NBody line is too long for MPI broadcast.\n");
    free(line);
    exitMPI(-1);
  }
  if (MPI_Bcast(&blen, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD) != 0) exitMPI(-1);
  if (blen == 0) {
    if (len != NULL) *len = 0;
    return NULL;
  }
  if (myrank != 0) {
    line = (char *)malloc((size_t)blen);
    if (line == NULL) exitMPI(-1);
  }
  if (MPI_Bcast(line, (int)blen, MPI_CHAR, 0, MPI_COMM_WORLD) != 0) exitMPI(-1);
#else
  if (blen == 0) {
    if (len != NULL) *len = 0;
    return NULL;
  }
#endif
  if (len != NULL) *len = (size_t)blen - 1;
  return line;
}

static int ReadFixedBodyG(FILE *fp, const struct DefineList *X, const char *keyword,
                          unsigned int body_order, unsigned int count, int **rows)
{
  unsigned int idx = 0;
  char *line;
  while ((line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
    if (idx == count) {
      free(line);
      fprintf(stdoutMPI, "Error: %s has more than %u rows.\n", keyword, count);
      return -1;
    }
    int *row = rows[idx];
    int status = ParseFixedBodyGLine(X, keyword, line, body_order, row);
    free(line);
    if (status != 0) return -1;

    if (body_order == 3 && (X->iCalcModel == Spin || X->iCalcModel == SpinGC)) {
      if (CheckFormatForSpinInt(row[0], row[2], row[4], row[6]) != 0) return -1;
      if (row[8] != row[10]) {
        fprintf(stdoutMPI,
                "Error: ThreeBodyG for Spin/SpinGC requires the 5th and 6th operators to be on the same site.\n");
        return -1;
      }
    }
    ++idx;
  }
  if (idx != count) {
    fprintf(stdoutMPI, "Error: %s declares %u rows but contains %u.\n", keyword, count, idx);
    return -1;
  }
  return 0;
}

/* Restart identity words are normalized here, after every definition file was interpreted and
   before CheckMPI reduces the quantum numbers or sz() rewrites NConserved models. */
void SetRestartIdentity(struct DefineList *X)
{
  int model = X->iCalcModel, flags = 0;
  int ne_fixed = model == Hubbard || model == HubbardNConserved || model == Kondo || model == KondoNConserved ||
                 model == tJ || model == tJNConserved || model == SpinlessFermion;
  int nconserved = model == HubbardNConserved || model == KondoNConserved || model == tJNConserved;
  if (ne_fixed) flags |= 1;
  if (model == Spin || (ne_fixed && !nconserved && model != SpinlessFermion)) flags |= 2;   /* Spin covers general spin (iFlgGeneralSpin) */
  X->iCalcModelInput = model;
  X->iRestartFixedFlags = flags;
}

/// \brief Validate the TEKrylov* parameters of ModPara.
///
/// Called on every process with the same input. A keyword that would have no
/// effect is refused, so that a run cannot silently use another propagator
/// than the one the input asks for.
/// \retval 0 valid
/// \retval -1 invalid (already reported)
int ValidateTEKrylovKeys(const struct DefineList *X)
{
  if (X->iTEKrylovDim == 0) {
    if (X->iFlgTEKrylovTol == TRUE || X->iFlgTEKrylovMaxIter == TRUE) {
      fprintf(stdoutMPI, "Error: TEKrylovTol and TEKrylovMaxIter are used only with TEKrylovDim > 0.\n");
      return -1;
    }
    return 0;
  }
  if (X->iCalcType != TimeEvolution) {
    fprintf(stdoutMPI, "Error: TEKrylovDim is used only by the real-time evolution (CalcType 4).\n");
    return -1;
  }
  /* (2 * TEKrylovDim + 16 must fit in an int: the work array of the library) */
  if (X->iTEKrylovDim < 2 || X->iTEKrylovDim > (INT_MAX - 16) / 2) {
    fprintf(stdoutMPI, "Error: TEKrylovDim must be 0 (off) or an integer from 2 to %d (got %d).\n",
            (INT_MAX - 16) / 2, X->iTEKrylovDim);
    return -1;
  }
  if (!(X->dTEKrylovTol > 0.0) || !isfinite(X->dTEKrylovTol)) {
    fprintf(stdoutMPI, "Error: TEKrylovTol must be a positive number (got %g).\n", X->dTEKrylovTol);
    return -1;
  }
  /* (0: the default, 100 * TEKrylovDim) */
  if (X->iFlgTEKrylovMaxIter == TRUE && X->iTEKrylovMaxIter < 1) {
    fprintf(stdoutMPI, "Error: TEKrylovMaxIter must be a positive integer less than INT_MAX (got %d).\n", X->iTEKrylovMaxIter);
    return -1;
  }
  return 0;
}

int ValidateRestartKeys(const struct DefineList *X)
{
  if (X->Param.CheckpointInterval > 0 && X->iCalcType == TimeEvolution) {
    fprintf(stdoutMPI, "Error: CheckpointInterval is not used by TimeEvolution; use OutputInterval.\n");
    return -1;
  }
  if (X->Param.CheckpointInterval > 0 &&
      X->iReStart != RESTART_OUT && X->iReStart != RESTART_INOUT) {
    fprintf(stdoutMPI, "Error: CheckpointInterval requires ReStart=1 or 2.\n");
    return -1;
  }
  return 0;
}

/* TransSym Hubbard/tJ with Ncond and no 2Sz. Consistent Nup/Ndown (given
 * together, checked earlier) keep the fixed-Sz canonical model; Ncond alone
 * fixes only N. Raw input is unchanged. */
static int normalize_symmetry_fixed_n(struct DefineList *X, int has_spin_numbers)
{
  const char *model = X->iCalcModel == tJ ? "tJ" : "Hubbard";
  unsigned int maximum = X->iCalcModel == tJ ? X->Nsite : 2U * X->Nsite;
  if (has_spin_numbers) {
    if (X->Nup + X->Ndown != X->NCond) {
      fprintf(stdoutMPI, "Error: TransSym %s Ncond=%u conflicts with Nup+Ndown=%u.\n",
              model, X->NCond, X->Nup + X->Ndown);
      return -1;
    }
    X->Ne = X->NCond;
    return 0;
  }
  /* Nsite<=0 is diagnosed after all ModPara keys. */
  if (X->NCond < 1U || (X->Nsite > 0U && X->NCond > maximum)) {
    fprintf(stdoutMPI, "Error: TransSym %sNConserved requires 1 <= Ncond <= %u.\n",
            model, maximum);
    return -1;
  }
  X->Ne = X->NCond;
  X->Nup = X->Ndown = 0U;
  X->iCalcModel = X->iCalcModel == tJ ? tJNConserved : HubbardNConserved;
  return 0;
}

/** 
 * @brief  Function of reading information about "ModPara" file and total number of parameters from other def files.
 *
 * @param[in] xNameListFile List of Input File names.
 * @param[out] X Define List for getting flags of calc-mode.
 * @param[out] xBoost Define List for getting flags of Boost calc-mode.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int ReadDefFileNInt(
                    char *xNameListFile, 
                    struct DefineList *X,
                    struct BoostList *xBoost
                    )
{
  FILE *fp;
  char defname[D_FileNameMaxReadDef];
  char ctmp[D_CharTmpReadDef], ctmp2[256];
  int i,itmp;
  unsigned int iline=0;
  char *nbody_line=NULL;
  int *nbody_factors=NULL;
  unsigned int nbody_N=0;
  unsigned int nbody_count=0;
  double nbody_re=0.0, nbody_im=0.0;
  X->nvec=0;
  X->iFlgSpecOmegaMax=FALSE;
  X->iFlgSpecOmegaMin=FALSE;
  X->iFlgSpecOmegaOrg=FALSE;
  X->iSpectrumLoopExct=0;
  X->iSpectrumNumOp=1;
  X->iSpectrumNumBra=1;
  X->iSpectrumBlock=0;
  X->dSpectrumProjectWindow=0.0;
  X->iSSNumQuad=0;
  X->iSSNumMoment=0;
  X->dcSSCenter=0.0;
  X->dSSRadius=0.0;
  X->dSSTol=1e-12;
  X->iKPMNumMoment=0;
  X->iKPMKernel=1;
  X->dKPMLambda=4.0;
  X->dKPMEmin=0.0;
  X->dKPMEmax=0.0;
  X->iFlgKPMEmin=FALSE;
  X->iFlgKPMEmax=FALSE;
  X->dKPMMargin=0.01;
  X->iTEKrylovDim=0;
  X->dTEKrylovTol=1e-12;
  X->iTEKrylovMaxIter=0;
  X->iFlgTEKrylovTol=FALSE;
  X->iFlgTEKrylovMaxIter=FALSE;
  X->iNOmega=1000;
  double n_omega = X->iNOmega;
  X->NCond=0;
  X->iFlgSzConserved=FALSE;
  X->iFlgSymmetryBasis=FALSE;
  X->NSymTrans=0;
  X->NSymTransInput=0;
  X->NSymTransCapacity=0;
  X->iSymMomentumIndex=-1;
  X->iParticleParity=0;
  X->iSpinFlipParity=0;
  X->dcOmegaOrg=0;
  int iReadNCond=FALSE;
  int iReadNup=FALSE;
  int iReadNdown=FALSE;
  xBoost->flgBoost=FALSE;
  InitializeInteractionNum(X);
  NumAve=1;
  X->Param.ExpecInterval=1;
  X->Param.CheckpointInterval=0;
  X->RestartSourceRanks=0;
  cFileNameListFile = malloc(sizeof(char)*D_CharTmpReadDef*D_iKWNumDef);
  X->PreCG = 0;

  fprintf(stdoutMPI, cReadFileNamelist, xNameListFile); 
  if(GetFileName(xNameListFile, cFileNameListFile)!=0){
    return(-1);
  }

  /*=======================================================================*/
  int iKWidx=0;
  //Check the existence of Essensial Files.
  X->READ=0;
  X->WRITE=0;

  for(iKWidx=0; iKWidx< D_iKWNumDef; iKWidx++){ 
    strcpy(defname, cFileNameListFile[iKWidx]);
    if(strcmp(defname,"")==0){
      switch (iKWidx){
      case KWCalcMod:
      case KWModPara:
      case KWLocSpin:
        fprintf(stdoutMPI, cErrMakeDef, cKWListOfFileNameList[iKWidx]);
        return(-1);
      default:
        break;
      }
    }
  } 

  
  for(iKWidx=0; iKWidx< D_iKWNumDef; iKWidx++) {
    strcpy(defname, cFileNameListFile[iKWidx]);

    if (strcmp(defname, "") == 0) continue;
    if(iKWidx==KWSpectrumVec){
      continue;
    }
    fprintf(stdoutMPI, cReadFile, defname, cKWListOfFileNameList[iKWidx]);
    fp = fopenMPI(defname, "r");
    if (fp == NULL) return ReadDefFileError(defname);
    switch (iKWidx) {
      case KWCalcMod:
        /* Read calcmod.def---------------------------------------*/
        if (ReadcalcmodFile(defname, X) != 0) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
            break;

      case KWModPara:
        /* Read modpara.def---------------------------------------*/
        //TODO: add error procedure here when parameters are not enough.
        //! Read Header (5 lines).
          fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &itmp); //2
            fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //3
            fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //4
            fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //5
        //! Read header name for files about data
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %s\n", ctmp, X->CDataFileHead); //6
        //! Read header name for files about parameters
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %s\n", ctmp, X->CParaFileHead); //7
        //! Read header (1 line).
            fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);   //8
            double dtmp, dtmp2;
            int nread;
            X->read_hacker = 1;
        //! Read lines.
            while (fgetsMPI(ctmp2, 256, fp) != NULL) {
              if (*ctmp2 == '\n') continue;
              dtmp = 0.0;
              dtmp2 = 0.0;
              nread = sscanf(ctmp2, "%199s %lf %lf", ctmp, &dtmp, &dtmp2);
              if (nread < 2) {
                fprintf(stdoutMPI,
                        "Error in %s\n ModPara line must contain a keyword and numeric value: %s",
                        defname, ctmp2);
                fclose(fp);
                return (-1);
              }
              if (CheckWords(ctmp, "Nsite") == 0) {
                X->Nsite = (int) dtmp;
              }
              else if (CheckWords(ctmp, "Nup") == 0) {
                if (dtmp < 0.0) {
                  fprintf(stdoutMPI, "Error in %s\n Nup must be non-negative.\n", defname);
                  return (-1);
                }
                X->Nup = (int) dtmp;
                iReadNup = TRUE;
              }
              else if (CheckWords(ctmp, "Ndown") == 0) {
                if (dtmp < 0.0) {
                  fprintf(stdoutMPI, "Error in %s\n Ndown must be non-negative.\n", defname);
                  return (-1);
                }
                X->Ndown = (int) dtmp;
                iReadNdown = TRUE;
              }
              else if (CheckWords(ctmp, "2Sz") == 0) {
                X->Total2Sz = (int) dtmp;
                X->iFlgSzConserved = TRUE;
              }
              else if (CheckWords(ctmp, "Ncond") == 0) {
                if((int) dtmp <0) {
                  fprintf(stdoutMPI, cErrNcond, defname);
                  return (-1);
                }
                X->NCond = (int) dtmp;
                iReadNCond = TRUE;
              }
              else if (CheckWords(ctmp, "ParticleParity") == 0) {
                if (dtmp != 0.0 && dtmp != 1.0 && dtmp != -1.0) {
                  fprintf(stdoutMPI, "Error: ParticleParity must be 0 (all N), 1 (even N) or -1 (odd N).\n");
                  fclose(fp);
                  return -1;
                }
                X->iParticleParity = (int) dtmp;
              }
              else if (CheckWords(ctmp, "SpinFlipParity") == 0) {
                if (dtmp != 0.0 && dtmp != 1.0 && dtmp != -1.0) {
                  fprintf(stdoutMPI, "Error: SpinFlipParity must be 0 (no Px sector), 1 (Px=+1) or -1 (Px=-1).\n");
                  fclose(fp);
                  return -1;
                }
                X->iSpinFlipParity = (int) dtmp;
              }
              else if (CheckWords(ctmp, "Lanczos_max") == 0) {
                if (!isfinite(dtmp) || dtmp < 1 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: Lanczos_max must be a positive integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->Lanczos_max = (int) dtmp;
              }
              else if (CheckWords(ctmp, "initial_iv") == 0) {
                X->initial_iv = (int) dtmp;
              }
              else if (CheckWords(ctmp, "nvec") == 0) {
                X->nvec = (int) dtmp;
              }
              else if (CheckWords(ctmp, "exct") == 0) {
                X->k_exct = (int) dtmp;
              }
              else if (CheckWords(ctmp, "LanczosEps") == 0) {
                X->LanczosEps = (int) dtmp;
              }
              else if (CheckWords(ctmp, "LanczosTarget") == 0) {
                X->LanczosTarget = (int) dtmp;
              }
              else if (CheckWords(ctmp, "LargeValue") == 0) {
                LargeValue = dtmp;
              }
              else if (CheckWords(ctmp, "NumAve") == 0) {
                NumAve = (int) dtmp;
              }
              else if(strcmp(ctmp, "TimeSlice")==0){
                X->Param.TimeSlice=dtmp;
              }
              else if(strcmp(ctmp, "ExpandCoef")==0){
                if (!isfinite(dtmp) || dtmp < 1 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: ExpandCoef must be a positive integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->Param.ExpandCoef=(int)dtmp;
              }
              else if(strcmp(ctmp, "OutputInterval")==0){
                if (!isfinite(dtmp) || dtmp < 1 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: OutputInterval must be a positive integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->Param.OutputInterval=(int)dtmp;
              }
              else if(strcmp(ctmp, "CheckpointInterval")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: CheckpointInterval must be a non-negative integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->Param.CheckpointInterval=(int)dtmp;
              }
              else if(strcmp(ctmp, "RestartSourceRanks")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: RestartSourceRanks must be a non-negative integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->RestartSourceRanks=(int)dtmp;
              }
              else if (CheckWords(ctmp, "ExpecInterval") == 0) {
                X->Param.ExpecInterval = (int) dtmp;
              }
              else if(strcmp(ctmp, "Tinit")==0){
                X->Param.Tinit=dtmp;
              }
              else if (CheckWords(ctmp, "CalcHS") == 0) {
                X->read_hacker = (int) dtmp;
              }
              else if(CheckWords(ctmp, "OmegaMax")==0){
                X->dcOmegaMax=dtmp+dtmp2*I;
                X->iFlgSpecOmegaMax=TRUE;
              }
              else if(CheckWords(ctmp, "OmegaMin")==0){
                X->dcOmegaMin =dtmp+dtmp2*I;
                X->iFlgSpecOmegaMin=TRUE;
              }
              else if(CheckWords(ctmp, "OmegaIm")==0){
                X->dcOmegaOrg +=dtmp*I;
                X->iFlgSpecOmegaOrg=TRUE;
              }
                else if(CheckWords(ctmp, "OmegaOrg")==0){
                X->dcOmegaOrg +=dtmp+dtmp2*I;
                X->iFlgSpecOmegaOrg=TRUE;
              }
              else if(CheckWords(ctmp, "NOmega")==0){
                n_omega=dtmp;
              }
              else if(CheckWords(ctmp, "SpectrumLoopExct")==0){
                X->iSpectrumLoopExct=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SpectrumNumOp")==0){
                X->iSpectrumNumOp=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SpectrumNumBra")==0){
                X->iSpectrumNumBra=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SpectrumBlock")==0){
                if(!(dtmp == 0.0 || dtmp == 1.0)){
                  fprintf(stdoutMPI, "Error: SpectrumBlock must be 0 (off) or 1 (shifted block BiCG).\n");
                  fclose(fp);
                  return -1;
                }
                X->iSpectrumBlock=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SpectrumProjectWindow")==0){
                X->dSpectrumProjectWindow=dtmp;
              }
              else if(CheckWords(ctmp, "SSNumQuad")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: SSNumQuad must be a non-negative integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->iSSNumQuad=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SSNumMoment")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: SSNumMoment must be a non-negative integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->iSSNumMoment=(int)dtmp;
              }
              else if(CheckWords(ctmp, "SSCenter")==0){
                X->dcSSCenter=dtmp+dtmp2*I;
              }
              else if(CheckWords(ctmp, "SSRadius")==0){
                X->dSSRadius=dtmp;
              }
              else if(CheckWords(ctmp, "SSTol")==0){
                X->dSSTol=dtmp;
              }
              else if(CheckWords(ctmp, "KPMNumMoment")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: KPMNumMoment must be a non-negative integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->iKPMNumMoment=(int)dtmp;
              }
              else if(CheckWords(ctmp, "KPMKernel")==0){
                if (!(dtmp == 0 || dtmp == 1 || dtmp == 2)) {
                  fprintf(stdoutMPI, "Error: KPMKernel must be 0 (none), 1 (Jackson) or 2 (Lorentz).\n");
                  fclose(fp);
                  return -1;
                }
                X->iKPMKernel=(int)dtmp;
              }
              else if(CheckWords(ctmp, "KPMLambda")==0){
                X->dKPMLambda=dtmp;
              }
              else if(CheckWords(ctmp, "KPMEmin")==0){
                X->dKPMEmin=dtmp;
                X->iFlgKPMEmin=TRUE;
              }
              else if(CheckWords(ctmp, "KPMEmax")==0){
                X->dKPMEmax=dtmp;
                X->iFlgKPMEmax=TRUE;
              }
              else if(CheckWords(ctmp, "KPMMargin")==0){
                X->dKPMMargin=dtmp;
              }
              else if(CheckWords(ctmp, "TEKrylovDim")==0){
                if (!isfinite(dtmp) || dtmp < 0 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: TEKrylovDim must be 0 (off) or an integer from 2 to %d.\n", (INT_MAX - 16) / 2);
                  fclose(fp);
                  return -1;
                }
                X->iTEKrylovDim=(int)dtmp;
              }
              else if(CheckWords(ctmp, "TEKrylovTol")==0){
                X->dTEKrylovTol=dtmp;
                X->iFlgTEKrylovTol=TRUE;
              }
              else if(CheckWords(ctmp, "TEKrylovMaxIter")==0){
                if (!isfinite(dtmp) || dtmp < 1 || dtmp >= INT_MAX || floor(dtmp) != dtmp) {
                  fprintf(stdoutMPI, "Error: TEKrylovMaxIter must be a positive integer less than INT_MAX.\n");
                  fclose(fp);
                  return -1;
                }
                X->iTEKrylovMaxIter=(int)dtmp;
                X->iFlgTEKrylovMaxIter=TRUE;
              }
              else if(CheckWords(ctmp, "TargetTPQRand")==0) {
                X->irand=(int)dtmp;
              }
              else if (CheckWords(ctmp, "PreCG") == 0) {
                X->PreCG = (int)dtmp;
              }
              else {
                return (-1);
              }
            }
            break;

      case KWLocSpin:
        // Read locspn.def
        X->iFlgGeneralSpin = FALSE;
            fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NLocSpn));
            break;
      case KWTrans:
        // Read transfer.def
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NTransfer));
            break;
      case KWCoulombIntra:
        /* Read coulombintra.def----------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NCoulombIntra));
            break;
      case KWCoulombInter:
        /* Read coulombinter.def----------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NCoulombInter));
            break;
      case KWHund:
        /* Read hund.def------------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NHundCoupling));
            break;
      case KWPairHop:
        /* Read pairhop.def---------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NPairHopping));
            X->NPairHopping*=2;
            break;
      case KWExchange:
        /* Read exchange.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NExchangeCoupling));
            break;
      case KWIsing:
        /* Read ising.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NIsingCoupling));
            break;
      case KWPairLift:
        /* Read exchange.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NPairLiftCoupling));
            break;
      case KWInterAll:
        /* Read InterAll.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NInterAll));
            break;
      case KWNBodyInterAll:
        /* Read NBodyInterAll.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2, "%s %u\n", ctmp, &(X->NNBodyInterAll));
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        X->NBodyInterAll_TotalFactors = 0;
        X->NBodyInterAll_MaxN = 0;
        nbody_count = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          if (nbody_count == X->NNBodyInterAll) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseNBodyInterAllLine(nbody_line, &nbody_N, &nbody_factors, &nbody_re, &nbody_im) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (X->NBodyInterAll_TotalFactors > UINT_MAX - nbody_N) {
            fprintf(stdoutMPI, "Error: NBodyInterAll factor count overflow.\n");
            free(nbody_factors);
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->NBodyInterAll_TotalFactors += nbody_N;
          if (X->NBodyInterAll_MaxN < nbody_N) X->NBodyInterAll_MaxN = nbody_N;
          nbody_count++;
          free(nbody_factors);
          free(nbody_line);
        }
        if (nbody_count != X->NNBodyInterAll) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
        break;
      case KWNBodyG:
        /* Read NBodyG.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2, "%s %u\n", ctmp, &(X->NNBodyG));
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        X->NBodyG_TotalFactors = 0;
        X->NBodyG_MaxN = 0;
        nbody_count = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          if (nbody_count == X->NNBodyG) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseNBodyGLine(nbody_line, &nbody_N, &nbody_factors) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (X->NBodyG_TotalFactors > UINT_MAX - nbody_N) {
            fprintf(stdoutMPI, "Error: NBodyG factor count overflow.\n");
            free(nbody_factors);
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->NBodyG_TotalFactors += nbody_N;
          if (X->NBodyG_MaxN < nbody_N) X->NBodyG_MaxN = nbody_N;
          nbody_count++;
          free(nbody_factors);
          free(nbody_line);
        }
        if (nbody_count != X->NNBodyG) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
        break;
      case KWAnomalousTerm:
        /* Read anomalousterm.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2, "%s %u\n", ctmp, &(X->NAnomalousTerm));
        break;
      case KWAnomalousG:
        /* Read anomalousg.def--------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2, "%s %u\n", ctmp, &(X->NAnomalousG));
        break;
      case KWTransSym:
        if (ReadTransSymNInt(defname, X) != 0) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
        break;
      case KWOneBodyG:
        /* Read cisajs.def----------------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NCisAjt));
            break;
      case KWTwoBodyG:
        /* Read cisajscktaltdc.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NCisAjtCkuAlvDC));
            break;
      case KWThreeBodyG:
        /* Read cisajscktaltdc.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NTBody));
            break;
      case KWFourBodyG:
        /* Read cisajscktaltdc.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NFBody));
            break;
      case KWSixBodyG:
        /* Read cisajscktaltdc.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%s %d\n", ctmp, &(X->NSBody));
            break;

      case KWInvTemp:
        X->flag_read_invtemp = 1;
        strcpy(X->file_invtemp,defname);
        break;

      case KWLaser:
        /* Read laser.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2,"%s %d\n", ctmp, &(X->NLaser));
        break;

      case KWTEOneBody:
        if(X->iCalcType != TimeEvolution) break;
        /* Read TEOnebody.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2,"%s %d\n", ctmp, &(X->NTETimeSteps));
        fgetsMPI(ctmp2, 256, fp);
        fgetsMPI(ctmp2, 256, fp);
        fgetsMPI(ctmp2, 256, fp);
        int iTETransMax=0;
        if(X->NTETimeSteps>0) {
          while (fgetsMPI(ctmp2, 256, fp) != NULL) {
            sscanf(ctmp2, "%lf %d \n", &dtmp, &itmp);
            for (i = 0; i < itmp; ++i) {
              fgetsMPI(ctmp2, 256, fp);
            }
            if(iTETransMax < itmp) iTETransMax=itmp;
          }
        }
      X->NTETransferMax=iTETransMax;
      break;

      case KWTETwoBody:
        if(X->iCalcType != TimeEvolution) break;
        /* Read TETwobody.def--------------------------------*/
        fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
        fgetsMPI(ctmp2, 256, fp);
        sscanf(ctmp2,"%s %d\n", ctmp, &(X->NTETimeSteps));
        fgetsMPI(ctmp2, 256, fp);
        fgetsMPI(ctmp2, 256, fp);
        fgetsMPI(ctmp2, 256, fp);
        int iTEInterAllMax=0;
        if(X->NTETimeSteps>0) {
          while (fgetsMPI(ctmp2, 256, fp) != NULL) {
            sscanf(ctmp2, "%lf %d \n", &dtmp, &itmp);
            for (i = 0; i < itmp; ++i) {
              fgetsMPI(ctmp2, 256, fp);
            }
            if(iTEInterAllMax < itmp) iTEInterAllMax=itmp;
          }
        }
        X->NTEInterAllMax=iTEInterAllMax;
        break;


      case KWBoost:
        /* Read boost.def--------------------------------*/
        xBoost->NumarrayJ = 0;
            xBoost->W0 = 0;
            xBoost->R0 = 0;
            xBoost->num_pivot = 0;
            xBoost->ishift_nspin = 0;
            xBoost->flgBoost = TRUE;
            //first line is skipped
            fgetsMPI(ctmp2, 256, fp);
            //read numarrayJ
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%d\n", &(xBoost->NumarrayJ));
            //skipp arrayJ
            for (iline = 0; iline < xBoost->NumarrayJ * 3; iline++) {
              fgetsMPI(ctmp2, 256, fp);
            }
            //read W0 R0 num_pivot ishift_nspin
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%ld %ld %ld %ld\n", &(xBoost->W0), &(xBoost->R0), &(xBoost->num_pivot),
                   &(xBoost->ishift_nspin));

            break;

    case KWSingleExcitation:
      /* Read singleexcitation.def----------------------------------------*/
      fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
      fgetsMPI(ctmp2, 256, fp);
      sscanf(ctmp2,"%s %d\n", ctmp, &(X->NSingleExcitationOperator));
      break;

    case KWPairExcitation:
    case KWPairExcitationBra: {
      long count;
      if (fgetsMPI(ctmp, sizeof(ctmp), fp) == NULL ||
          fgetsMPI(ctmp2, sizeof(ctmp2), fp) == NULL ||
          sscanf(ctmp2, "%*s %ld", &count) != 1 || count < 0 || count > INT_MAX) {
        fprintf(stdoutMPI, "Error: invalid pair operator count in %s.\n", defname);
        fclose(fp);
        return ReadDefFileError(defname);
      }
      if (iKWidx == KWPairExcitation) X->NPairExcitationOperator = (unsigned int)count;
      else X->NPairExcitationOperatorBra = (unsigned int)count;
      break;
    }

    case KWSingleExcitationBra:
      /* Read singleexcitationbra.def-----------------------------------*/
      fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
      fgetsMPI(ctmp2, 256, fp);
      sscanf(ctmp2,"%s %d\n", ctmp, &(X->NSingleExcitationOperatorBra));
      break;

    default:
      fprintf(stdoutMPI, "%s", cErrIncorrectDef);
      fclose(fp);
      return (-1);
    }
    /*=======================================================================*/
    fclose(fp);
  }

  /* SSNumQuad may follow NOmega and replaces the frequency grid. Validate
     the original value before converting it or computing a grid spacing. */
  if (X->iFlgCalcSpec != CALCSPEC_NOT && X->iSSNumQuad == 0) {
    if (!isfinite(n_omega) || n_omega < 1 || n_omega >= INT_MAX || floor(n_omega) != n_omega) {
      fprintf(stdoutMPI, "Error: NOmega must be a positive integer less than INT_MAX.\n");
      return -1;
    }
    X->iNOmega = (int)n_omega;
  }

  /* Solver 3 (ELPA) with more than one MPI process generates the Hamiltonian
     as a distributed column panel rather than the full replicated matrix.
     The raw OutputHam/InputHam need the full replicated matrix, so that
     combination is rejected at startup; the TransSym sector reader/writer
     works on the panel. Checked after TransSym is known. Serial (nproc==1)
     runs are unaffected, and other calc types keep their previous (ignored)
     behavior. */
  if (X->iCalcType == FullDiag && X->iSolver == SOLVER_ELPA && nproc > 1 &&
      X->iFlgSymmetryBasis == FALSE &&
      (X->iOutputHam == TRUE || X->iInputHam == TRUE)) {
    fprintf(stdoutMPI, cErrElpaHamIO, cFileNameListFile[KWCalcMod]);
    return (-1);
  }

  if (iReadNup != iReadNdown) {
    fprintf(stdoutMPI, "Error in %s\n Nup and Ndown must be specified together.\n",
            cFileNameListFile[KWModPara]);
    return (-1);
  }
  if (iReadNup == TRUE && iReadNdown == TRUE) {
    int total2SzFromNupNdown = (int)X->Nup - (int)X->Ndown;
    if (X->Nup > X->Nsite || X->Ndown > X->Nsite) {
      fprintf(stdoutMPI, "Error in %s\n Nup and Ndown must not exceed Nsite.\n",
              cFileNameListFile[KWModPara]);
      return (-1);
    }
    if (X->iFlgSzConserved == TRUE && X->Total2Sz != total2SzFromNupNdown) {
      fprintf(stdoutMPI,
              "Error in %s\n 2Sz=%d conflicts with Nup-Ndown=%d.\n",
              cFileNameListFile[KWModPara], X->Total2Sz, total2SzFromNupNdown);
      return (-1);
    }
    X->Total2Sz = total2SzFromNupNdown;
  }

  //Sz, Ncond
  switch(X->iCalcModel){
  case Kondo:
    if (X->iFlgSymmetryBasis == TRUE) {
      if (NormalizeSymmetryKondoQuantumNumbers(
              X, iReadNCond, X->iFlgSzConserved, iReadNup, iReadNdown) != 0)
        return -1;
      break;
    }
    /* Preserve the raw Kondo normalization below. */
    /* fall through */
  case Spin:
  case Hubbard:
  case tJ:
  case SpinlessFermion:
   
    if(iReadNCond==TRUE){
      if(X->iCalcModel==Spin){
        fprintf(stdoutMPI, "For Spin, Ncond should not be defined.\n");
        return(-1);
      }
      else{
        if(X->iFlgSzConserved==TRUE){
          if(X->iCalcModel==SpinlessFermion){
            fprintf(stdoutMPI, "  Warning: For Spinless fermion, 2Sz should not be defined.\n");
            X->Ne=X->NCond;  
            X->Nup=X->NCond;
            X->Ndown=0;
            break;
          }
          X->Nup=X->NLocSpn+X->NCond+X->Total2Sz;
          X->Ndown=X->NLocSpn+X->NCond-X->Total2Sz;
          X->Nup/=2;
          X->Ndown/=2;
        }else{
          if (X->iFlgSymmetryBasis == TRUE &&
              (X->iCalcModel == Hubbard || X->iCalcModel == tJ)) {
            if (normalize_symmetry_fixed_n(X, iReadNup && iReadNdown) != 0)
              return -1;
          }else if(X->iCalcModel == Hubbard ){
            X->Ne=X->NCond;
            if(X->Ne <1){
              fprintf(stdoutMPI, "Ncond is incorrect.\n");
              return(-1);
            }
            X->iCalcModel=HubbardNConserved;
          }else if(X->iCalcModel == tJ ){
            X->Ne=X->NCond;
            if(X->Ne <1){
              fprintf(stdoutMPI, "Ncond is incorrect.\n");
              return(-1);
            }
            X->iCalcModel=tJNConserved;
          }else if(X->iCalcModel == Kondo){
            X->Ne=X->NCond + X->NLocSpn;
            if(X->Ne <1){
              fprintf(stdoutMPI, "Ncond is incorrect.\n");
              return(-1);
            }
            X->iCalcModel=KondoNConserved;
          }else if(X->iCalcModel ==SpinlessFermion){
            X->Ne=X->NCond;  
            X->Nup=X->NCond;
            X->Ndown=0;
          }
          else{
            fprintf(stdoutMPI, " 2Sz is not defined.\n");
            return(-1);
          }
        }
      }
    }
    else if(iReadNCond == FALSE && X->iFlgSzConserved==TRUE){
      if(X->iCalcModel != Spin){
        fprintf(stdoutMPI, " NCond is not defined.\n");
        return(-1);
      }
      X->Nup=X->NLocSpn+X->Total2Sz;
      X->Ndown=X->NLocSpn-X->Total2Sz;
      X->Nup /= 2;
      X->Ndown /= 2;
    }
    else{
      if(X->Nup==0 && X->Ndown==0){
        if(X->iCalcModel == Spin){
          fprintf(stdoutMPI, " 2Sz is not defined.\n");
          return(-1);
        }
        else{
          fprintf(stdoutMPI, " NCond is not defined.\n");
          return(-1);
        }
      }
    }
    
    if(X->iCalcModel == Spin){
      X->Ne=X->Nup;
    }
    else{
      if(X->Ne==0) {
        X->Ne = X->Nup + X->Ndown;
      }
      if(X->NLocSpn>X->Ne){
        fprintf(stdoutMPI, "%s", cErrNLoc);
        fprintf(stdoutMPI, "NLocalSpin=%d, Ne=%d\n", X->NLocSpn, X->Ne);
        return(-1);
      }
    }
    break;
  case KondoGC:
    if (X->iFlgSymmetryBasis == TRUE) {
      if (NormalizeSymmetryKondoQuantumNumbers(
              X, iReadNCond, X->iFlgSzConserved, iReadNup, iReadNdown) != 0)
        return -1;
      break;
    }
    /* Preserve the raw GC warning below. */
    /* fall through */
  case SpinGC:
  case HubbardGC:
  case SpinlessFermionGC:
    if (X->iFlgSymmetryBasis &&
        (iReadNup || iReadNdown || iReadNCond || X->iFlgSzConserved)) {
      fprintf(stdoutMPI, "Error: %s TransSym does not accept explicit 2Sz/Nup/Ndown/Ncond.\n",
              X->iCalcModel == SpinGC ? "SpinGC" :
              X->iCalcModel == HubbardGC ? "HubbardGC" : "SpinlessFermionGC");
      return -1;
    }
    /* Preserve the raw GC warning below. */
    /* fall through */
  case tJGC:
    if(iReadNCond == TRUE || X->iFlgSzConserved ==TRUE){
      fprintf(stdoutMPI, "\n  Warning: For GC, both Ncond and 2Sz should not be defined.\n");
      //return(-1);
    }
    break;
  default:
    break;
  }

  /* Raw and other models keep their Hilbert space; 0 is the full GC space. */
  if (X->iParticleParity != 0 &&
      (X->iFlgSymmetryBasis != TRUE ||
       (X->iCalcModel != HubbardGC && X->iCalcModel != SpinlessFermionGC))) {
    fprintf(stdoutMPI, "Error: ParticleParity requires TransSym with HubbardGC or SpinlessFermionGC.\n");
    return -1;
  }
  /* Px = prod_i sigma^x_i maps Sz to -Sz, so a fixed-Sz Spin sector is
   * invariant only at Sz=0. Pass an identity TransSym for Px alone. */
  if (X->iSpinFlipParity != 0) {
    if (X->iFlgSymmetryBasis != TRUE ||
        (X->iCalcModel != Spin && X->iCalcModel != SpinGC)) {
      fprintf(stdoutMPI, "Error: SpinFlipParity requires TransSym with Spin or SpinGC.\n");
      return -1;
    }
    if (X->iCalcModel == Spin && X->Nup != X->Ndown) {
      fprintf(stdoutMPI, "Error: SpinFlipParity with Spin requires 2Sz=0.\n");
      return -1;
    }
    if (X->NSymTrans > UINT_MAX / 2U) {
      fprintf(stdoutMPI, "Error: TransSym NQPTrans is too large for SpinFlipParity.\n");
      return -1;
    }
  }

    /* Check values (Positive)*/
    if(X->Nsite<=0) {// Nsite must be positve
      fprintf(stdoutMPI, cErrNsite, defname);
      return (-1);
    }
    if(X->Lanczos_max<=0) {// Lanczos_max must be positive
      fprintf(stdoutMPI, cErrLanczos_max, defname);
      return (-1);
    }
    if(X->LanczosEps<=0) {// Lanczos_eps must be positive
      fprintf(stdoutMPI, cErrLanczos_eps, defname);
      return (-1);
    }
    if(NumAve<=0) { // Average number must be positive
      fprintf(stdoutMPI, cErrNumAve, defname);
      return (-1);
    }
    if(X->Param.ExpecInterval<=0){// Interval to calculate expected values must be positive
      fprintf(stdoutMPI, cErrExpecInterval, defname);
      return (-1);
    }
    if(X->nvec==0){
      X->nvec=X->Lanczos_max;
    }

    if(X->nvec < X->k_exct){
        X->nvec=X->k_exct;
    }
    if (X->LanczosTarget < 0) {
      fprintf(stdoutMPI, "Error in %s\n LanczosTarget=%d must be non-negative.\n",
              defname, X->LanczosTarget);
      return (-1);
    }
    if (X->LanczosTarget < X->k_exct) X->LanczosTarget = X->k_exct;

    if(ValidateValue(X->k_exct, 1, X->nvec)) {
      fprintf(stdoutMPI, cErrLanczosExct, defname, X->nvec);
      return (-1);
    }

    if( X->k_exct>X->LanczosTarget ){
      fprintf(stdoutMPI, cErrLanczosTarget, defname, X->LanczosTarget, X->k_exct);
      return (-1);
    }
    

  X->fidx = 0;
  X->NeMPI=X->Ne;
  X->NupMPI=X->Nup;
  X->NdownMPI=X->Ndown;
  X->NupOrg=X->Nup;
  X->NdownOrg=X->Ndown;
  SetRestartIdentity(X);
  if (ValidateRestartKeys(X) != 0) return -1;
  if (ValidateTEKrylovKeys(X) != 0) return -1;
  return 0;
}

static int ValidPairIndex(const struct DefineList *X, int site, int spin)
{
  if (site < 0 || (unsigned int)site >= X->Nsite || spin < 0) return FALSE;
  /* StdFace also emits spin labels 0 and 1 in the default spinless
     pair file. The spinless kernel uses only the two site indices. */
  if (X->iFlgGeneralSpin && X->LocSpn[site] != ITINERANT)
    return spin <= X->LocSpn[site];
  return spin <= 1;
}

/** 
 * @brief function of reading def files to get keyword index
 * 
 * @param X define list to get and put informations for calcuation
 * @param xBoost list to get and put informations for Boost (CMA) calcuation
 *
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int ReadDefFileIdxPara(
                       struct DefineList *X,
                       struct BoostList *xBoost
                       )
{
  FILE *fp;
  char defname[D_FileNameMaxReadDef];
  char ctmp[D_CharTmpReadDef], ctmp2[256];

  unsigned int i, idx, itype;
  int xitmp[8];
  int iKWidx=0;
  int iboolLoc=0;
  int isite1, isite2, isite3, isite4;
  int isigma1, isigma2, isigma3, isigma4;
  double dvalue_re, dvalue_im;
  double dArrayValue_re[3]; 
  int icnt_diagonal=0;
  int ieps_CheckImag0=-12;
  eps_CheckImag0=pow(10.0, ieps_CheckImag0);
  unsigned int iline=0;
  int ilineIn=0;
  int ilineIn2=0;
  int itmp=0;
  unsigned int icnt_trans=0;
  int icnt_interall=0;
  char *nbody_line=NULL;
  int *nbody_factors=NULL;
  unsigned int nbody_N=0;
  unsigned int nbody_count=0;
  unsigned int nbody_offset=0;
  double nbody_re=0.0, nbody_im=0.0;
  int anomalous_pair[5];

  /* The model has already been normalized for Ncond and Nup/Ndown.
   * TransSym checks conservation on the combined Hamiltonian. */
  const int raw_fixed_sz = !X->iFlgSymmetryBasis &&
      (X->iCalcModel == Spin || X->iCalcModel == Hubbard ||
       X->iCalcModel == Kondo || X->iCalcModel == tJ);
  unsigned int iloop=0;

  for(iKWidx=KWLocSpin; iKWidx< D_iKWNumDef; iKWidx++){
    strcpy(defname, cFileNameListFile[iKWidx]);
    if(strcmp(defname,"")==0 || iKWidx==KWSpectrumVec) continue;
    fprintf(stdoutMPI, cReadFileNamelist, defname);
    fp = fopenMPI(defname, "r");
    if(fp==NULL) return ReadDefFileError(defname);
    if(iKWidx != KWBoost){
      for(i=0;i<IgnoreLinesInDef;i++) fgetsMPI(ctmp, sizeof(ctmp)/sizeof(char), fp);
    }
    
    idx=0;    
    /*=======================================================================*/
    switch(iKWidx){
    case KWLocSpin:
      /* Read locspn.def----------------------------------------*/
      while( fgetsMPI(ctmp2, 256, fp) != NULL){
        if(idx==X->Nsite){
          fclose(fp);
          return ReadDefFileError(defname);
        }

        sscanf(ctmp2, "%d %d\n", &(xitmp[0]), &(xitmp[1]) );
        X->LocSpn[xitmp[0]] = xitmp[1];
        X->SiteToBit[xitmp[0]]=(X->LocSpn[xitmp[0]]+1);//2S+1
        if(CheckSite(xitmp[0], X->Nsite) !=0){
          fclose(fp);
          return ReadDefFileError(defname);
        }       
        idx++;
      }
      if(CheckLocSpin(X)==FALSE){
        fclose(fp);
        return ReadDefFileError(defname);
      }

      break;
      
    case KWTrans:
      /* transfer.def--------------------------------------*/
      if(X->NTransfer>0){
        icnt_trans=0;
        while( fgetsMPI(ctmp2, 256, fp) != NULL )
          {
            if(idx==X->NTransfer){
              fclose(fp);
              return ReadDefFileError(defname);
            }

            sscanf(ctmp2, "%d %d %d %d %lf %lf\n",
                   &isite1,
                   &isigma1,
                   &isite2,
                   &isigma2,
                   &dvalue_re,
                   &dvalue_im
                   );

            if(CheckPairSite(isite1, isite2,X->Nsite) !=0){
              fclose(fp);
              return ReadDefFileError(defname);
            }
            
            if(isite1==isite2 && isigma1==isigma2){
              if(fabs(dvalue_im)> eps_CheckImag0){
                //NonHermite
                fprintf(stdoutMPI, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, dvalue_re, dvalue_im);
                fclose(fp);
                return ReadDefFileError(defname);
              }
            }

            if(X->iCalcModel==Spin){
              if(isite1 != isite2){
                iboolLoc=1;
                fprintf(stdoutMPI, cWarningIncorrectFormatForSpin2, isite1, isite2);
              }
            }
            else if(X->iCalcModel==Kondo){
              if(X->LocSpn[isite1]!=ITINERANT || X->LocSpn[isite2] !=ITINERANT){
                if(isite1 != isite2){
                  iboolLoc=1;
                  fprintf(stdoutMPI, cErrIncorrectFormatForKondoTrans, isite1, isite2);
                }
              }
            }
            else if(X->iCalcModel==SpinlessFermion || X->iCalcModel==SpinlessFermionGC){
              if(isigma1 != 0 || isigma2 !=0){
                //Not allowed
                fprintf(stderr, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, dvalue_re, dvalue_im);
                fclose(fp);
                return ReadDefFileError(defname);
              }
            }
            
            if (AppendTransfer(&icnt_trans, X->NTransferCapacity,
                               X->GeneralTransfer, X->ParaGeneralTransfer,
                               isite1, isigma1, isite2, isigma2,
                               dvalue_re + dvalue_im*I) != 0) {
              fclose(fp);
              return -1;
            }
            idx++;
          }

        if(iboolLoc ==1){
          fclose(fp);
          return(-1);
        }
      }
      
      X->NTransfer = icnt_trans;
      
      /* Finalize after InterAll has contributed its one-body contractions. */
      break;
      
    case KWCoulombIntra:
      /*coulombintra.def----------------------------------*/
      if(X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC){
        fprintf(stdoutMPI, "CoulombIntra is not active in SpinlessFermion/SpinlessFermionGC.\n");
        fclose(fp);
        return(-1);
      }
      if(X->NCoulombIntra>0){
        while(fgetsMPI(ctmp2, 256, fp) != NULL){
          if(idx==X->NCoulombIntra){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          sscanf(ctmp2, "%d %lf\n",
                 &(X->CoulombIntra[idx][0]),
                 &(X->ParaCoulombIntra[idx])
                 );

          if(CheckSite(X->CoulombIntra[idx][0], X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          idx++;
        }
      }
      break;

    case KWCoulombInter:
      /*coulombinter.def----------------------------------*/
      if(X->NCoulombInter>0){
        while(fgetsMPI(ctmp2, 256, fp) != NULL){
          if(idx==X->NCoulombInter){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          sscanf(ctmp2, "%d %d %lf\n",
                 &(X->CoulombInter[idx][0]),
                 &(X->CoulombInter[idx][1]),
                 &(X->ParaCoulombInter[idx])
                 );

          if(CheckPairSite(X->CoulombInter[idx][0], X->CoulombInter[idx][1],X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          idx++;
        }
      }
      break;

    case KWHund:
      /*hund.def------------------------------------------*/
      if(X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC){
        fprintf(stdoutMPI, "Hund is not active in SpinlessFermion/SpinlessFermionGC.\n");
        fclose(fp);
        return(-1);
      }
      if(X->NHundCoupling>0){
        while(fgetsMPI(ctmp2,256,fp) != NULL)
          {
            if(idx==X->NHundCoupling){
              fclose(fp);
              return ReadDefFileError(defname);
            }

            sscanf(ctmp2, "%d %d %lf\n",
                   &(X->HundCoupling[idx][0]),
                   &(X->HundCoupling[idx][1]),
                   &(X->ParaHundCoupling[idx])
                   );

            if(CheckPairSite(X->HundCoupling[idx][0], X->HundCoupling[idx][1],X->Nsite) !=0){
              fclose(fp);
              return ReadDefFileError(defname);
            }

            idx++;
          }
      }
      break;
    case KWPairHop:
      /*pairhop.def---------------------------------------*/
      if(X->iCalcModel == Spin || X->iCalcModel == SpinGC){
        fprintf(stdoutMPI, "PairHop is not active in Spin and SpinGC.\n");
        fclose(fp);
        return(-1);
      }
      if(X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC){
        fprintf(stdoutMPI, "PairHop is not active in SpinlessFermion/SpinlessFermionGC.\n");
        fclose(fp);
        return(-1);
      }
      
      if(X->NPairHopping>0){
        while(fgetsMPI(ctmp2, 256, fp) != NULL){
          if(idx==X->NPairHopping/2){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          sscanf(ctmp2, "%d %d %lf\n",
                 &(X->PairHopping[2*idx][0]),
                 &(X->PairHopping[2*idx][1]),
                 &(X->ParaPairHopping[2*idx])
                 );

          if(CheckPairSite(X->PairHopping[2*idx][0], X->PairHopping[2*idx][1],X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->PairHopping[2*idx+1][0]=X->PairHopping[2*idx][1];
          X->PairHopping[2*idx+1][1]=X->PairHopping[2*idx][0];
          X->ParaPairHopping[2*idx+1]=X->ParaPairHopping[2*idx];
          idx++;
        }
      }
      break;

    case KWExchange:
      /*exchange.def--------------------------------------*/
      if(X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC){
        fprintf(stdoutMPI, "Exchange is not active in SpinlessFermion/SpinlessFermionGC.\n");
        fclose(fp);
        return(-1);
      }
      if(X->NExchangeCoupling>0){
        while(fgetsMPI(ctmp2,256,fp) != NULL){
          if(idx==X->NExchangeCoupling){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          sscanf(ctmp2, "%d %d %lf\n",
                 &(X->ExchangeCoupling[idx][0]),
                 &(X->ExchangeCoupling[idx][1]),
                 &(X->ParaExchangeCoupling[idx])
                 );

          if(CheckPairSite(X->ExchangeCoupling[idx][0], X->ExchangeCoupling[idx][1],X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          idx++;
        }
      }
      break;

    case KWIsing:
      /*ising.def--------------------------------------*/
      if (X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC) {
        fprintf(stdoutMPI, "Ising is not active in SpinlessFermion/SpinlessFermionGC.\n");
        fclose(fp);
        return -1;
      }
      if(X->NIsingCoupling>0){
        while(fgetsMPI(ctmp2,256,fp) != NULL){
          if(idx==X->NIsingCoupling){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          sscanf(ctmp2, "%d %d %lf\n",
                 &isite1,
                 &isite2,
                 &dvalue_re
                 );

          if(CheckPairSite(isite1,isite2,X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          //input into exchange couplings
          X->HundCoupling[X->NHundCoupling+idx][0]=isite1;
          X->HundCoupling[X->NHundCoupling+idx][1]=isite2;
          X->ParaHundCoupling[X->NHundCoupling+idx]= -dvalue_re/2.0;
          //input into inter Coulomb
          X->CoulombInter[X->NCoulombInter+idx][0]=isite1;
          X->CoulombInter[X->NCoulombInter+idx][1]=isite2;
          X->ParaCoulombInter[X->NCoulombInter+idx]=-dvalue_re/4.0;
          idx++;
        }
      }
      break;
      
    case KWPairLift:
      /*pairlift.def--------------------------------------*/
      if(X->NPairLiftCoupling>0){
        if(X->iCalcModel != SpinGC){
          fprintf(stdoutMPI, "PairLift is active only in SpinGC.\n");
          return(-1);
        }
        while(fgetsMPI(ctmp2,256,fp) != NULL)
          {
            if(idx==X->NPairLiftCoupling){
              fclose(fp);
              return ReadDefFileError(defname);
            }

            sscanf(ctmp2, "%d %d %lf\n",
                   &(X->PairLiftCoupling[idx][0]),
                   &(X->PairLiftCoupling[idx][1]),
                   &(X->ParaPairLiftCoupling[idx])
                   );

            if(CheckPairSite(X->PairLiftCoupling[idx][0], X->PairLiftCoupling[idx][1],X->Nsite) !=0){
              fclose(fp);
              return ReadDefFileError(defname);
            }

            idx++;
          }
      }
      break;
      
    case KWInterAll:
      /*interall.def---------------------------------------*/
      X->NInterAll_Diagonal=0;
      X->NInterAll_OffDiagonal=0;
      if(X->NInterAll>0) {
        struct InterAllRowIndex interall_index;
        icnt_interall =0;
        icnt_diagonal=0;
        if (InterAllRowIndexInit(&interall_index, X->NInterAll) != 0) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
        while (fgetsMPI(ctmp2, 256, fp) != NULL) {
          if (idx == X->NInterAll) {
            InterAllRowIndexFree(&interall_index);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          sscanf(ctmp2, "%d %d %d %d %d %d %d %d %lf %lf\n",
                 &isite1,
                 &isigma1,
                 &isite2,
                 &isigma2,
                 &isite3,
                 &isigma3,
                 &isite4,
                 &isigma4,
                 &dvalue_re,
                 &dvalue_im
          );

          if (CheckInterAllCondition(X->iCalcModel, X->Nsite, X->iFlgGeneralSpin,
                                     X->iFlgSymmetryBasis, X->LocSpn,
                                     isite1, isigma1, isite2, isigma2,
                                     isite3, isigma3, isite4, isigma4) != 0) {
            InterAllRowIndexFree(&interall_index);
            fclose(fp);
            return ReadDefFileError(defname);
          }

          if (InputInterAllInfo(&icnt_interall,
                                X->InterAll,
                                X->ParaInterAll,
                                isite1, isigma1,
                                isite2, isigma2,
                                isite3, isigma3,
                                isite4, isigma4,
                                dvalue_re, dvalue_im,
                                &interall_index
          ) != 0) {
            icnt_diagonal += 1;
          }
          if (icnt_interall > icnt_diagonal && !X->iFlgSymmetryBasis &&
              (X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC)) {
            fprintf(stdoutMPI,
                    "Error: %s, InterAll data row %u: off-diagonal InterAll is unsupported "
                    "for %s without TransSym.\n"
                    "  Use NBodyInterAll with N=2 for this term (except in TimeEvolution).\n"
                    "  Input: %s",
                    defname, idx + 1,
                    X->iCalcModel == SpinlessFermion ? "SpinlessFermion" : "SpinlessFermionGC",
                    ctmp2);
            InterAllRowIndexFree(&interall_index);
            fclose(fp);
            return -1;
          }
          idx++;
        }
        InterAllRowIndexFree(&interall_index);
      }

      X->NInterAll = icnt_interall;
      if (raw_fixed_sz && X->iCalcModel == Spin &&
          FilterFixedSzTerms("InterAll", 2, &X->NInterAll, X->InterAll, X->ParaInterAll) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      X->NInterAll_Diagonal=icnt_diagonal;
      X->NInterAll_OffDiagonal = X->NInterAll-X->NInterAll_Diagonal;

/*
        setmem_IntAll_Diagonal(
                  X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
                  X->InterAll_Diagonal, X->ParaInterAll_Diagonal, NInterAllSet);
*/

//        if(GetDiagonalInterAll(
//                X->InterAll, X->ParaInterAll, X->NInterAll,
//                X->InterAll_Diagonal, X->ParaInterAll_Diagonal,
//                X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
//                X->EDChemi, X->EDSpinChemi, X->EDParaChemi, &X->EDNChemi,
//                X->iCalcModel
//        )!=0){
//          fclose(fp);
//          return(-1);
//        }
//
//        if(CheckInterAllHermite(
//                X->InterAll, X->ParaInterAll,
//                X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
//                X->NInterAll_OffDiagonal, X->iCalcModel
//        )!=0) {
//          fprintf(stdoutMPI, "%s", cErrNonHermiteInterAllForAll);
//          fclose(fp);
//          return (-1);
//        }

            if(GetDiagonalInterAll_simple(
                    X->InterAll, X->ParaInterAll, X->NInterAll,
                    X->InterAll_Diagonal, X->ParaInterAll_Diagonal,
                    X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
                    X->EDChemi, X->EDSpinChemi, X->EDParaChemi, &X->EDNChemi,
                    X->iCalcModel
            )!=0){
                fclose(fp);
                return(-1);
            }

            if(CheckInterAllHermite_simple(
                    X->InterAll, X->ParaInterAll,
                    X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
                    X->NInterAll_OffDiagonal, X->iCalcModel
            )!=0) {
                fprintf(stdoutMPI, "%s", cErrNonHermiteInterAllForAll);
                fclose(fp);
                return (-1);
            }

            /* The symmetry term iterator applies spinless products directly.
             * The legacy raw spinless matvec has no InterAll off-diagonal
             * path, so retain its existing rejection outside TransSym. */
            if (!((X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC) &&
                  X->iFlgSymmetryBasis) &&
                ArrangeInterAllOffDiagonal(
                    X->NInterAll_OffDiagonal,
                    X->InterAll_OffDiagonal, X->ParaInterAll_OffDiagonal,
                    X->iCalcModel, &X->NTransfer, X->NTransferCapacity,
                    X->GeneralTransfer, X->ParaGeneralTransfer
            )!=0){
                fclose(fp);
                return(-1);
            }



      break;

    case KWNBodyInterAll:
      /*nbodyinterall.def---------------------------------------*/
      if (X->NNBodyInterAll > 0) {
        nbody_count = 0;
        nbody_offset = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          unsigned int k;
          if (nbody_count == X->NNBodyInterAll) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseNBodyInterAllLine(nbody_line, &nbody_N, &nbody_factors, &nbody_re, &nbody_im) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (nbody_offset + nbody_N > X->NBodyInterAll_TotalFactors) {
            fprintf(stdoutMPI, "Error: NBodyInterAll factor count mismatch.\n");
            free(nbody_factors);
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->NBodyInterAll_N[nbody_count] = nbody_N;
          X->NBodyInterAll_Offset[nbody_count] = nbody_offset;
          X->ParaNBodyInterAll[nbody_count] = nbody_re + I * nbody_im;
          for (k = 0; k < nbody_N; k++) {
            X->NBodyInterAll_Factors[nbody_offset + k][0] = nbody_factors[4 * k + 0];
            X->NBodyInterAll_Factors[nbody_offset + k][1] = nbody_factors[4 * k + 1];
            X->NBodyInterAll_Factors[nbody_offset + k][2] = nbody_factors[4 * k + 2];
            X->NBodyInterAll_Factors[nbody_offset + k][3] = nbody_factors[4 * k + 3];
          }
          nbody_offset += nbody_N;
          nbody_count++;
          free(nbody_factors);
          free(nbody_line);
        }
        if (nbody_count != X->NNBodyInterAll || nbody_offset != X->NBodyInterAll_TotalFactors) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }

      if (ValidateNBodyInterAllScope(X) != 0 ||
          NormalizeNBodyInterAllTerms(X) != 0 ||
          CheckNBodyInterAllSpinConservation(X) != 0 ||
          CheckNBodyInterAllHubbardConservation(X) != 0 ||
          ClassifyNBodyInterAllTerms(X) != 0 ||
          CheckNBodyInterAllHermitePairs(X) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;
      
    case KWNBodyG:
      /*nbodyg.def---------------------------------------*/
      if (X->NNBodyG > 0) {
        nbody_count = 0;
        nbody_offset = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          unsigned int k;
          if (nbody_count == X->NNBodyG) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseNBodyGLine(nbody_line, &nbody_N, &nbody_factors) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (nbody_offset + nbody_N > X->NBodyG_TotalFactors) {
            fprintf(stdoutMPI, "Error: NBodyG factor count mismatch.\n");
            free(nbody_factors);
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->NBodyG_N[nbody_count] = nbody_N;
          X->NBodyG_Offset[nbody_count] = nbody_offset;
          for (k = 0; k < nbody_N; k++) {
            X->NBodyG_Factors[nbody_offset + k][0] = nbody_factors[4 * k + 0];
            X->NBodyG_Factors[nbody_offset + k][1] = nbody_factors[4 * k + 1];
            X->NBodyG_Factors[nbody_offset + k][2] = nbody_factors[4 * k + 2];
            X->NBodyG_Factors[nbody_offset + k][3] = nbody_factors[4 * k + 3];
          }
          nbody_offset += nbody_N;
          nbody_count++;
          free(nbody_factors);
          free(nbody_line);
        }
        if (nbody_count != X->NNBodyG || nbody_offset != X->NBodyG_TotalFactors) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }

      if (ValidateNBodyGScope(X) != 0 ||
          NormalizeNBodyGTerms(X) != 0 ||
          CheckNBodyGSpinConservation(X) != 0 ||
          CheckNBodyGHubbardConservation(X) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;

    case KWAnomalousTerm:
      /*anomalousterm.def---------------------------------------*/
      if (X->NAnomalousTerm > 0) {
        nbody_count = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          if (nbody_count == X->NAnomalousTerm) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseAnomalousTermLine(nbody_line, anomalous_pair, &nbody_re, &nbody_im) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->AnomalousTerm[nbody_count][0] = anomalous_pair[0];
          X->AnomalousTerm[nbody_count][1] = anomalous_pair[1];
          X->AnomalousTerm[nbody_count][2] = anomalous_pair[2];
          X->AnomalousTerm[nbody_count][3] = anomalous_pair[3];
          X->AnomalousTerm[nbody_count][4] = anomalous_pair[4];
          X->ParaAnomalousTerm[nbody_count] = nbody_re + I * nbody_im;
          nbody_count++;
          free(nbody_line);
        }
        if (nbody_count != X->NAnomalousTerm) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }

      if (ValidateAnomalousTermScope(X) != 0 ||
          CheckAnomalousTermHermitePairs(X) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;

    case KWAnomalousG:
      /*anomalousg.def---------------------------------------*/
      if (X->NAnomalousG > 0) {
        nbody_count = 0;
        while ((nbody_line = ReadNBodyLineMPI(fp, NULL)) != NULL) {
          if (nbody_count == X->NAnomalousG) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          if (ParseAnomalousGLine(nbody_line, anomalous_pair) != 0) {
            free(nbody_line);
            fclose(fp);
            return ReadDefFileError(defname);
          }
          X->AnomalousG[nbody_count][0] = anomalous_pair[0];
          X->AnomalousG[nbody_count][1] = anomalous_pair[1];
          X->AnomalousG[nbody_count][2] = anomalous_pair[2];
          X->AnomalousG[nbody_count][3] = anomalous_pair[3];
          X->AnomalousG[nbody_count][4] = anomalous_pair[4];
          nbody_count++;
          free(nbody_line);
        }
        if (nbody_count != X->NAnomalousG) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }

      if (ValidateAnomalousGScope(X) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;

    case KWTransSym:
      if (ReadTransSymFile(defname, X) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;

    case KWOneBodyG:
      /*cisajs.def----------------------------------------*/
      if(X->NCisAjt>0){
        while(fgetsMPI(ctmp2, 256, fp) != NULL){
          if(idx==X->NCisAjt){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          sscanf(ctmp2, "%d %d %d %d\n",
                 &isite1,
                 &isigma1,
                 &isite2,
                 &isigma2);

          if(X->iCalcModel == Spin){
            if(isite1 != isite2){
              fprintf(stdoutMPI, cWarningIncorrectFormatForSpin2, isite1, isite2);
              X->NCisAjt--;
              continue;
            }
          } else if (X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC) {
            if (isigma1 != 0 || isigma2 != 0) {
              fprintf(stdoutMPI, "Error: OneBodyG spin index must be 0 for SpinlessFermion/SpinlessFermionGC.\n");
              fclose(fp);
              return ReadDefFileError(defname);
            }
          }

          X->CisAjt[ idx ][0] = isite1;
          X->CisAjt[ idx ][1] = isigma1;
          X->CisAjt[ idx ][2] = isite2;
          X->CisAjt[ idx ][3] = isigma2;

          if(CheckPairSite(isite1, isite2,X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          idx++;
        }
      }
      break;
      
    case KWTwoBodyG:
      /*cisajscktaltdc.def--------------------------------*/
      if(X->NCisAjtCkuAlvDC>0){
        while(fgetsMPI(ctmp2, 256, fp) != NULL){
          if(idx==X->NCisAjtCkuAlvDC){
            fclose(fp);
            return ReadDefFileError(defname);
          }

          sscanf(ctmp2, "%d %d %d %d %d %d %d %d\n",
                 &isite1,
                 &isigma1,
                 &isite2,
                 &isigma2,
                 &isite3,
                 &isigma3,
                 &isite4,
                 &isigma4
                 );

          if(X->iCalcModel == Spin || X->iCalcModel == SpinGC){
            if(CheckFormatForSpinInt(isite1, isite2, isite3, isite4)!=0){
                exitMPI(-1);
              //X->NCisAjtCkuAlvDC--;
              //continue;
            }
          }


          X->CisAjtCkuAlvDC[idx][0] = isite1;
          X->CisAjtCkuAlvDC[idx][1] = isigma1;
          X->CisAjtCkuAlvDC[idx][2] = isite2;
          X->CisAjtCkuAlvDC[idx][3] = isigma2;
          X->CisAjtCkuAlvDC[idx][4] = isite3;
          X->CisAjtCkuAlvDC[idx][5] = isigma3;
          X->CisAjtCkuAlvDC[idx][6] = isite4;
          X->CisAjtCkuAlvDC[idx][7] = isigma4;

          if(CheckQuadSite(isite1, isite2, isite3, isite4,X->Nsite) !=0){
            fclose(fp);
            return ReadDefFileError(defname);
          }
          idx++;
        }
      }
      break;

    case KWThreeBodyG:
      if (ReadFixedBodyG(fp, X, "ThreeBodyG", 3, X->NTBody, X->TBody) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;
    case KWFourBodyG:
      if (ReadFixedBodyG(fp, X, "FourBodyG", 4, X->NFBody, X->FBody) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;
    case KWSixBodyG:
      if (ReadFixedBodyG(fp, X, "SixBodyG", 6, X->NSBody, X->SBody) != 0) {
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;

      case KWLaser:
        //printf("KWLaser\n");
        /*laser.def----------------------------------*/
        if(X->NLaser>0){
          //printf("Read Start\n");
          while(fgetsMPI(ctmp2, 256, fp) != NULL){
            sscanf(ctmp2, "%s %lf\n", &(ctmp[0]), &(X->ParaLaser[idx]));
            //printf("[%d]:%f\n",idx,X->ParaLaser[idx]);
            idx++;
          }
          if(idx!=X->NLaser){
            fclose(fp);
            return ReadDefFileError(defname);
          }
        }
        break;

      case KWTEOneBody:
        if(X->NTETimeSteps>0){
          idx=0;
          while(fgetsMPI(ctmp2, 256, fp) != NULL){
            sscanf(ctmp2, "%lf %d\n", &(X->TETime[idx]), &(X->NTETransfer[idx]));
            icnt_trans = 0;
            for(i=0; i<X->NTETransfer[idx]; ++i ){
              fgetsMPI(ctmp2, 256, fp);
              sscanf(ctmp2, "%d %d %d %d %lf %lf\n",
                     &isite1,
                     &isigma1,
                     &isite2,
                     &isigma2,
                     &dvalue_re,
                     &dvalue_im
                    );
              if (AppendTransfer(&icnt_trans, X->NTETransferCapacity,
                                 X->TETransfer[idx], X->ParaTETransfer[idx],
                                 isite1, isigma1, isite2, isigma2,
                                 dvalue_re + dvalue_im*I) != 0) {
                fclose(fp);
                return -1;
              }
            }
            X->NTETransfer[idx] = icnt_trans;
            idx++;
          }
          if(idx!=X->NTETimeSteps){
            fclose(fp);
            return ReadDefFileError(defname);
          }
        }
        break;

      case KWTETwoBody:
        if(X->NTETimeSteps>0){
          idx=0;
          while(fgetsMPI(ctmp2, 256, fp) != NULL) {
            sscanf(ctmp2, "%lf %d\n", &(X->TETime[idx]), &(X->NTEInterAll[idx]));
            struct InterAllRowIndex te_interall_index;
            icnt_interall =0;
            icnt_diagonal=0;
            if (InterAllRowIndexInit(&te_interall_index, X->NTEInterAll[idx]) != 0) {
              fclose(fp);
              return ReadDefFileError(defname);
            }
            for (i = 0; i < X->NTEInterAll[idx]; ++i) {
              fgetsMPI(ctmp2, 256, fp);
              sscanf(ctmp2, "%d %d %d %d %d %d %d %d %lf %lf\n",
                     &isite1,
                     &isigma1,
                     &isite2,
                     &isigma2,
                     &isite3,
                     &isigma3,
                     &isite4,
                     &isigma4,
                     &dvalue_re,
                     &dvalue_im
              );
              if (CheckInterAllCondition(X->iCalcModel, X->Nsite, X->iFlgGeneralSpin,
                                     X->iFlgSymmetryBasis, X->LocSpn,
                                         isite1, isigma1, isite2, isigma2,
                                         isite3, isigma3, isite4, isigma4) != 0) {
                InterAllRowIndexFree(&te_interall_index);
                fclose(fp);
                return ReadDefFileError(defname);
              }
              if (InputInterAllInfo(&icnt_interall,
                                    X->TEInterAll[idx],
                                    X->ParaTEInterAll[idx],
                                    isite1, isigma1,
                                    isite2, isigma2,
                                    isite3, isigma3,
                                    isite4, isigma4,
                                    dvalue_re, dvalue_im,
                                    &te_interall_index
              ) != 0) {
                icnt_diagonal += 1;
              }
            }
            InterAllRowIndexFree(&te_interall_index);

            X->NTEInterAll[idx] = icnt_interall;
            X->NTEInterAllDiagonal[idx] = icnt_diagonal;
            X->NTEInterAllOffDiagonal[idx] = icnt_interall - icnt_diagonal;

            //Diagonal -> OffDiagonal -> search pair -> hermite
//            if (GetDiagonalInterAll(X->TEInterAll[idx], X->ParaTEInterAll[idx], X->NTEInterAll[idx], X->TEInterAllDiagonal[idx], X->ParaTEInterAllDiagonal[idx],
//                    X->TEInterAllOffDiagonal[idx], X->ParaTEInterAllOffDiagonal[idx], X->TEChemi[idx], X->SpinTEChemi[idx], X->ParaTEChemi[idx], &X->NTEChemi[idx], X->iCalcModel) != 0)
//            {
//              fclose(fp);
//              return (-1);
//            }
//
//            if(CheckInterAllHermite(
//                    X->TEInterAll[idx], X->ParaTEInterAll[idx],
//                    X->TEInterAllOffDiagonal[idx], X->ParaTEInterAllOffDiagonal[idx],
//                    X->NTEInterAllOffDiagonal[idx], X->iCalcModel
//            )!=0) {
//              fprintf(stdoutMPI, "%s", cErrNonHermiteInterAllForAll);
//              fclose(fp);
//              return (-1);
//            }
//            idx++;
//          }

              if (GetDiagonalInterAll_simple(X->TEInterAll[idx], X->ParaTEInterAll[idx], X->NTEInterAll[idx], X->TEInterAllDiagonal[idx], X->ParaTEInterAllDiagonal[idx],
                                      X->TEInterAllOffDiagonal[idx], X->ParaTEInterAllOffDiagonal[idx], X->TEChemi[idx], X->SpinTEChemi[idx], X->ParaTEChemi[idx], &X->NTEChemi[idx], X->iCalcModel) != 0)
              {
                  fclose(fp);
                  return (-1);
              }

              if(CheckInterAllHermite_simple(
                      X->TEInterAll[idx], X->ParaTEInterAll[idx],
                      X->TEInterAllOffDiagonal[idx], X->ParaTEInterAllOffDiagonal[idx],
                      X->NTEInterAllOffDiagonal[idx], X->iCalcModel
              )!=0) {
                  fprintf(stdoutMPI, "%s", cErrNonHermiteInterAllForAll);
                  fclose(fp);
                  return (-1);
              }

                if (!(X->iFlgSymmetryBasis &&
                      (X->iCalcModel == SpinlessFermion || X->iCalcModel == SpinlessFermionGC)) &&
                   ArrangeInterAllOffDiagonal(
                        X->NTEInterAllOffDiagonal[idx],
                        X->TEInterAllOffDiagonal[idx], X->ParaTEInterAllOffDiagonal[idx],
                        X->iCalcModel, &X->NTETransfer[idx], X->NTETransferCapacity,
                        X->TETransfer[idx], X->ParaTETransfer[idx]
                )!=0){
                    fclose(fp);
                    return(-1);
                }
              idx++;
          }

          if(idx!=X->NTETimeSteps){
            fclose(fp);
            return ReadDefFileError(defname);
          }
        }
        break;

      case KWBoost:
      /* boost.def--------------------------------*/
      //input magnetic field
      fgetsMPI(ctmp2, 256, fp);
      sscanf(ctmp2, "%lf %lf %lf\n",
             &dArrayValue_re[0],
             &dArrayValue_re[1],
             &dArrayValue_re[2]);
      for(iline=0; iline<3; iline++){
        xBoost->vecB[iline]= dArrayValue_re[iline];
      }
      
      //this line is skipped;
      fgetsMPI(ctmp2, 256, fp);

      //input arrayJ
      if(xBoost->NumarrayJ>0){
        for(iline=0; iline<xBoost->NumarrayJ; iline++){
          for(ilineIn=0; ilineIn<3; ilineIn++){
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%lf %lf %lf\n",
                   &dArrayValue_re[0],
                   &dArrayValue_re[1],
                   &dArrayValue_re[2]);
            for(ilineIn2=0; ilineIn2<3; ilineIn2++){
              xBoost->arrayJ[iline][ilineIn][ilineIn2]= dArrayValue_re[ilineIn2];
            }
          }
        }
      }

      //this line is skipped;
      fgetsMPI(ctmp2, 256, fp);

      //read list_6spin_star
      if(xBoost->num_pivot>0){
        for(iline=0; iline<xBoost->num_pivot; iline++){
          //input
          fgetsMPI(ctmp2, 256, fp);
          sscanf(ctmp2, "%d %d %d %d %d %d %d\n",
                 &xBoost->list_6spin_star[iline][0],
                 &xBoost->list_6spin_star[iline][1],
                 &xBoost->list_6spin_star[iline][2],
                 &xBoost->list_6spin_star[iline][3],
                 &xBoost->list_6spin_star[iline][4],
                 &xBoost->list_6spin_star[iline][5],
                 &xBoost->list_6spin_star[iline][6]
                 ); 
          //copy
          for(iloop=0; iloop<xBoost->R0; iloop++){
            for(itmp=0; itmp<7; itmp++){
              xBoost->list_6spin_star[iloop*xBoost->num_pivot+iline][itmp]=xBoost->list_6spin_star[iline][itmp];
            }
          }   
        }
      }

      //read list_6spin_pair
      if(xBoost->num_pivot>0){
        for(iline=0; iline<xBoost->num_pivot; iline++){
          //input
          for(ilineIn2=0; ilineIn2<xBoost->list_6spin_star[iline][0]; ilineIn2++){
            fgetsMPI(ctmp2, 256, fp);
            sscanf(ctmp2, "%d %d %d %d %d %d %d\n",
                   &xBoost->list_6spin_pair[iline][0][ilineIn2],
                   &xBoost->list_6spin_pair[iline][1][ilineIn2],
                   &xBoost->list_6spin_pair[iline][2][ilineIn2],
                   &xBoost->list_6spin_pair[iline][3][ilineIn2],
                   &xBoost->list_6spin_pair[iline][4][ilineIn2],
                   &xBoost->list_6spin_pair[iline][5][ilineIn2],
                   &xBoost->list_6spin_pair[iline][6][ilineIn2]
                   ); 

            //copy
            for(iloop=0; iloop<xBoost->R0; iloop++){
              for(itmp=0; itmp<7; itmp++){
                xBoost->list_6spin_pair[iloop*xBoost->num_pivot+iline][itmp][ilineIn2]=xBoost->list_6spin_pair[iline][itmp][ilineIn2];
              }
            }
          }
        }

      }

      break;

    case KWSingleExcitation:
      /*singleexcitation.def----------------------------------------*/
      if(X->NSingleExcitationOperator>0) {
        if(X->iCalcModel == Spin || X->iCalcModel == SpinGC) {
          fprintf(stderr, "SingleExcitation is not allowed for spin system.\n");
          fclose(fp);
          return ReadDefFileError(defname);
        }
        while (fgetsMPI(ctmp2, 256, fp) != NULL) {
          sscanf(ctmp2, "%d %d %d %lf %lf\n",
                 &isite1,
                 &isigma1,
                 &itype,
                 &dvalue_re,
                 &dvalue_im
                 );

          if (CheckSite(isite1, X->Nsite) != 0) {
            fclose(fp);
            return ReadDefFileError(defname);
          }

          X->SingleExcitationOperator[idx][0] = isite1;
          X->SingleExcitationOperator[idx][1] = isigma1;
          X->SingleExcitationOperator[idx][2] = itype;
          X->ParaSingleExcitationOperator[idx] = dvalue_re + I * dvalue_im;
          idx++;
        }
        if (idx != X->NSingleExcitationOperator) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }
      break;

    case KWPairExcitation:
    case KWPairExcitationBra: {
      const int bra = iKWidx == KWPairExcitationBra;
      const unsigned int count = bra ? X->NPairExcitationOperatorBra : X->NPairExcitationOperator;
      int **ops = bra ? X->PairExcitationOperatorBra : X->PairExcitationOperator;
      double complex *para = bra ? X->ParaPairExcitationOperatorBra : X->ParaPairExcitationOperator;
      while (fgetsMPI(ctmp2, sizeof(ctmp2), fp) != NULL) {
        int type;
        if (idx >= count ||
            sscanf(ctmp2, "%d %d %d %d %d %lf %lf", &isite1, &isigma1, &isite2, &isigma2,
                   &type, &dvalue_re, &dvalue_im) != 7 ||
            !ValidPairIndex(X, isite1, isigma1) || !ValidPairIndex(X, isite2, isigma2) ||
            (type != 0 && type != 1) || !isfinite(dvalue_re) || !isfinite(dvalue_im)) {
          fprintf(stdoutMPI, "Error: invalid pair operator %u in %s (declared %u).\n",
                  idx + 1, defname, count);
          fclose(fp);
          return ReadDefFileError(defname);
        }
        /* For c_i c_j^dagger keep the original reversed order and minus sign. */
        ops[idx][0] = type ? isite1 : isite2;
        ops[idx][1] = type ? isigma1 : isigma2;
        ops[idx][2] = type ? isite2 : isite1;
        ops[idx][3] = type ? isigma2 : isigma1;
        ops[idx][4] = type;
        para[idx] = (type ? 1.0 : -1.0) * (dvalue_re + I * dvalue_im);
        idx++;
      }
      if (idx != count) {
        fprintf(stdoutMPI, "Error: missing pair operator %u in %s (declared %u).\n",
                idx + 1, defname, count);
        fclose(fp);
        return ReadDefFileError(defname);
      }
      break;
    }

    case KWSingleExcitationBra:
      /*singleexcitationbra.def-------------------------------------*/
      if(X->NSingleExcitationOperatorBra>0) {
        if(X->iCalcModel == Spin || X->iCalcModel == SpinGC) {
          fprintf(stderr, "SingleExcitationBra is not allowed for spin system.\n");
          fclose(fp);
          return ReadDefFileError(defname);
        }
        while (fgetsMPI(ctmp2, 256, fp) != NULL) {
          sscanf(ctmp2, "%d %d %d %lf %lf\n",
                 &isite1,
                 &isigma1,
                 &itype,
                 &dvalue_re,
                 &dvalue_im
                 );

          if (CheckSite(isite1, X->Nsite) != 0) {
            fclose(fp);
            return ReadDefFileError(defname);
          }

          X->SingleExcitationOperatorBra[idx][0] = isite1;
          X->SingleExcitationOperatorBra[idx][1] = isigma1;
          X->SingleExcitationOperatorBra[idx][2] = itype;
          X->ParaSingleExcitationOperatorBra[idx] = dvalue_re + I * dvalue_im;
          idx++;
        }
        if (idx != X->NSingleExcitationOperatorBra) {
          fclose(fp);
          return ReadDefFileError(defname);
        }
      }
      break;

    default:
      break;
    }
    fclose(fp);

    switch(iKWidx){
    case KWCoulombIntra:
    case KWCoulombInter:
    case KWHund:
    case KWPairHop:
    case KWExchange:
    case KWIsing:
    case KWPairLift:
      if(X->iFlgGeneralSpin==TRUE){
        fprintf(stdoutMPI, "%s", cErrIncorrectFormatInter);
        return(-1);
      }
      break;
    default:
      break;
    }
  }

  if (CheckSpinIndexForTrans(X) == FALSE) return -1;
  if (raw_fixed_sz && FilterFixedSzTerms("Trans", 1, &X->NTransfer,
                                         X->GeneralTransfer, X->ParaGeneralTransfer) != 0) {
    return ReadDefFileError(cFileNameListFile[KWTrans]);
  }
  if (CheckTransferHermite(X) != 0) {
    fprintf(stdoutMPI, "%s", cErrNonHermiteTransForAll);
    return -1;
  }
  if (X->iCalcType == TimeEvolution) {
    for (i = 0; i < X->NTETimeSteps; ++i) {
      if (CheckTETransferHermite(X, X->NTETransfer[i], i) != 0) return -1;
    }
  }
  ResetInteractionNum(X);
  /*=======================================================================*/
  return 0;
}

/**
 * @brief Check Site Number.
 * @param[in] iSite a site number.
 * @param[in] iMaxNum Max site number.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckSite(
              const int iSite,
              const int iMaxNum
              )
{
  if(iSite>=iMaxNum) return(-1);
  return 0;
}

/**
 * @brief Check Site Number for a pair -> (siteA, siteB).
 * @param[in] iSite1 a site number on a site A.
 * @param[in] iSite2 a site number on a site B.
 * @param[in] iMaxNum Max site number.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckPairSite(
                  const int iSite1,
                  const int iSite2,
                  const int iMaxNum
                  )
{
  if(CheckSite(iSite1, iMaxNum)!=0){
    return(-1);
  }
  if(CheckSite(iSite2, iMaxNum)!=0){
    return(-1);
  }
  return 0;
}

/**
 * @brief Check Site Number for a quad -> (siteA, siteB, siteC, siteD).
 * @param[in] iSite1 a site number on site A.
 * @param[in] iSite2 a site number on site B.
 * @param[in] iSite3 a site number on site C.
 * @param[in] iSite4 a site number on site D.
 * @param[in] iMaxNum Max site number.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckQuadSite(
                  const int iSite1,
                  const int iSite2,
                  const int iSite3,
                  const int iSite4,
                  const int iMaxNum
                  )
{
  if(CheckPairSite(iSite1, iSite2, iMaxNum)!=0){
    return(-1);
  }
  if(CheckPairSite(iSite3, iSite4, iMaxNum)!=0){
    return(-1);
  }
  return 0;
}

/**
 * @brief Check Hermite for Transfer integrals.
 * @param[in] X Define List for getting transfer integrals.
 * @retval 0 Hermite.
 * @retval -1 NonHermite.
 * @version 0.2
 * @details rearray a GeneralTransfer array to satisfy a condition of hermite conjugation between 2*i and 2*i+1 components.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckTransferHermite
(
 struct DefineList *X
 )
{
  unsigned int i,j;
  int isite1, isite2;
  int isigma1, isigma2;
  int itmpsite1, itmpsite2;
  int itmpsigma1, itmpsigma2;
  int itmperrsite1, itmperrsite2;
  int itmperrsigma1, itmperrsigma2;
  double complex dcerrTrans;
  int icheckHermiteCount=FALSE;
  int iCount=0;

  double  complex ddiff_trans;
  unsigned int itmpIdx, icntHermite, icntchemi;
  icntHermite=0;
  icntchemi=0;
  /* Keep the historical order: explicit transfer diagonals, then InterAll
   * contractions. The latter were extracted before this final check, so park
   * them beyond the transfer entries while building the diagonal prefix.
   * Each InterAll row supplies either a diagonal or an off-site contraction;
   * NTransfer + interall_chemi therefore fits the reserved input bound. */
  unsigned int interall_chemi = X->EDNChemi;
  if (interall_chemi) {
    memmove(X->EDChemi + X->NTransfer, X->EDChemi, interall_chemi * sizeof(*X->EDChemi));
    memmove(X->EDSpinChemi + X->NTransfer, X->EDSpinChemi, interall_chemi * sizeof(*X->EDSpinChemi));
    memmove(X->EDParaChemi + X->NTransfer, X->EDParaChemi, interall_chemi * sizeof(*X->EDParaChemi));
  }
  
  for(i=0; i<X->NTransfer; i++){
    isite1=X->GeneralTransfer[i][0];
    isigma1=X->GeneralTransfer[i][1];
    isite2=X->GeneralTransfer[i][2];
    isigma2=X->GeneralTransfer[i][3];
    icheckHermiteCount=FALSE;
    for(j=0; j<X->NTransfer; j++){
      itmpsite1=X->GeneralTransfer[j][0];
      itmpsigma1=X->GeneralTransfer[j][1];
      itmpsite2=X->GeneralTransfer[j][2];
      itmpsigma2=X->GeneralTransfer[j][3];
      if(isite1 == itmpsite2 && isite2 == itmpsite1){
        if(isigma1 == itmpsigma2 && isigma2 == itmpsigma1){

          ddiff_trans = X->ParaGeneralTransfer[i]-conj(X->ParaGeneralTransfer[j]);
          if(cabs(ddiff_trans) > eps_CheckImag0 ){
            itmperrsite1=itmpsite1;
            itmperrsigma1=itmpsigma1;
            itmperrsite2=itmpsite2;
            itmperrsigma2=itmpsigma2;
            dcerrTrans=X->ParaGeneralTransfer[j];
            fprintf(stdoutMPI, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, creal(X->ParaGeneralTransfer[i]), cimag(X->ParaGeneralTransfer[i]));
            fprintf(stdoutMPI, cErrNonHermiteTrans, itmperrsite1, itmperrsigma1, itmperrsite2, itmperrsigma2, creal(dcerrTrans), cimag(dcerrTrans));
            iCount++;
          }
          else{
            if (icheckHermiteCount == FALSE) {
              if(i<=j){
                if(2*icntHermite >= X->NTransfer){
                  fprintf(stderr, "Elements of Transfers are incorrect.\n");
                  return(-1);
                }
                if(isite1 !=isite2 || isigma1 !=isigma2){
                  for(itmpIdx=0; itmpIdx<4; itmpIdx++){
                    X->EDGeneralTransfer[2*icntHermite][itmpIdx]=X->GeneralTransfer[i][itmpIdx];
                    X->EDGeneralTransfer[2*icntHermite+1][itmpIdx]=X->GeneralTransfer[j][itmpIdx];
                  }
                  X->EDParaGeneralTransfer[2*icntHermite]=X->ParaGeneralTransfer[i];
                  X->EDParaGeneralTransfer[2*icntHermite+1]=X->ParaGeneralTransfer[j];
                  icntHermite++;
                }
                else{
                  X->EDChemi[icntchemi]     = X->GeneralTransfer[i][0];      
                  X->EDSpinChemi[icntchemi] = X->GeneralTransfer[i][1];      
                  X->EDParaChemi[icntchemi] = creal(X->ParaGeneralTransfer[i]);
                  icntchemi+=1;
                }
              }
              icheckHermiteCount = TRUE;
            }
          }
        }  
      
      }
    }

    //if counterpart for satisfying hermite conjugate does not exist.
    if(icheckHermiteCount == FALSE){
      fprintf(stdoutMPI, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, creal(X->ParaGeneralTransfer[i]), cimag(X->ParaGeneralTransfer[i]));
      iCount++;
    }
  }

  if(iCount !=0){
    return -1;
  }
  X->EDNTransfer=2*icntHermite;
  if (interall_chemi) {
    memmove(X->EDChemi + icntchemi, X->EDChemi + X->NTransfer, interall_chemi * sizeof(*X->EDChemi));
    memmove(X->EDSpinChemi + icntchemi, X->EDSpinChemi + X->NTransfer, interall_chemi * sizeof(*X->EDSpinChemi));
    memmove(X->EDParaChemi + icntchemi, X->EDParaChemi + X->NTransfer, interall_chemi * sizeof(*X->EDParaChemi));
  }
  X->EDNChemi=icntchemi + interall_chemi;

  //To realize ido-san's result
    for(i=0; i<X->EDNTransfer; i++){
    for(itmpIdx=0; itmpIdx<4; itmpIdx++){
    X->GeneralTransfer[i][itmpIdx]=X->EDGeneralTransfer[i][itmpIdx];
    }
    X->ParaGeneralTransfer[i]=X->EDParaGeneralTransfer[i];
    } 


  return 0;
}


///
/// \brief function of checking hermite conditions about interall interactions
/// \param InterAll arrays of information of interall interactions
/// \param ParaInterAll arrays of values of interall interactions
/// \param InterAllOffDiagonal arrays of information of off-diagonal part of interall interactions
/// \param ParaInterAllOffDiagonal arrays of values of off-diagonal part of interall interactions
/// \param NInterAllOffDiagonal total number of off-diagonal part of interall interactions
/// \param iCalcModel Target Model defined in CalcMod file (ex. Spin, SpinGC etc.)
/// \retval 0 Hermite condition is satisfied
/// \retval -1 Hermite condition is not satisfied
/// @version 0.2
/// @details rearray a InterAll_OffDiagonal array to satisfy a condition of hermite conjugation between 2*i and 2*i+1 components.
///
/// @version 0.1
/// @author Takahiro Misawa (The University of Tokyo)
/// @author Kazuyoshi Yoshimi (The University of Tokyo)
int CheckInterAllHermite
        (
                int **InterAll,
                double complex* ParaInterAll,
                int **InterAllOffDiagonal,
                double complex*ParaInterAllOffDiagonal,
                const int NInterAllOffDiagonal,
                const int iCalcModel
        ) {
  unsigned int i, j, icntincorrect, itmpret;
  int isite1, isite2, isite3, isite4;
  int isigma1, isigma2, isigma3, isigma4;
  int itmpsite1, itmpsite2, itmpsite3, itmpsite4;
  int itmpsigma1, itmpsigma2, itmpsigma3, itmpsigma4;
  unsigned int itmpIdx, icntHermite;
  int icheckHermiteCount = FALSE;
  double complex ddiff_intall;
  icntincorrect = 0;
  icntHermite = 0;


  for (i = 0; i < NInterAllOffDiagonal; i++) {
      itmpret = 0;
      isite1 = InterAllOffDiagonal[i][0];
      isigma1 = InterAllOffDiagonal[i][1];
      isite2 = InterAllOffDiagonal[i][2];
      isigma2 = InterAllOffDiagonal[i][3];
      isite3 = InterAllOffDiagonal[i][4];
      isigma3 = InterAllOffDiagonal[i][5];
      isite4 = InterAllOffDiagonal[i][6];
      isigma4 = InterAllOffDiagonal[i][7];
      icheckHermiteCount = FALSE;
      for (j = 0; j < NInterAllOffDiagonal; j++) {
          itmpsite1 = InterAllOffDiagonal[j][0];
          itmpsigma1 = InterAllOffDiagonal[j][1];
          itmpsite2 = InterAllOffDiagonal[j][2];
          itmpsigma2 = InterAllOffDiagonal[j][3];
          itmpsite3 = InterAllOffDiagonal[j][4];
          itmpsigma3 = InterAllOffDiagonal[j][5];
          itmpsite4 = InterAllOffDiagonal[j][6];
          itmpsigma4 = InterAllOffDiagonal[j][7];
          if (isite1 == itmpsite4 && isite2 == itmpsite3 && isite3 == itmpsite2 && isite4 == itmpsite1) {
              if (isigma1 == itmpsigma4 && isigma2 == itmpsigma3 && isigma3 == itmpsigma2 && isigma4 == itmpsigma1) {
                  ddiff_intall = cabs(ParaInterAllOffDiagonal[i] - conj(ParaInterAllOffDiagonal[j]));
                  if (cabs(ddiff_intall) < eps_CheckImag0) {
                      itmpret = 1;
                      if (icheckHermiteCount == FALSE) {
                          if (i <= j) {
                              icheckHermiteCount = TRUE; //for not double counting
                              if (2 * icntHermite >= NInterAllOffDiagonal) {
                                  fprintf(stdoutMPI, "Elements of InterAll are incorrect.\n");
                                  return (-1);
                              }
                              for (itmpIdx = 0; itmpIdx < 8; itmpIdx++) {
                                  InterAll[2 * icntHermite][itmpIdx] = InterAllOffDiagonal[i][itmpIdx];
                                  InterAll[2 * icntHermite + 1][itmpIdx] = InterAllOffDiagonal[j][itmpIdx];
                              }
                              ParaInterAll[2 * icntHermite] = ParaInterAllOffDiagonal[i];
                              ParaInterAll[2 * icntHermite + 1] = ParaInterAllOffDiagonal[j];
                              icntHermite++;
                              break;
                          }
                      }
                  }
              }
          }
      }

      if (itmpret != 1) {
          if (iCalcModel == Kondo || iCalcModel == KondoGC || iCalcModel == Spin || iCalcModel == SpinGC) {
              if (isite1 != isite3 && isigma1 != isigma3 && isite2 != isite4 && isigma2 != isigma4) {
                  for (j = 0; j < NInterAllOffDiagonal; j++) {
                      itmpsite1 = InterAllOffDiagonal[j][0];
                      itmpsigma1 = InterAllOffDiagonal[j][1];
                      itmpsite2 = InterAllOffDiagonal[j][2];
                      itmpsigma2 = InterAllOffDiagonal[j][3];
                      itmpsite3 = InterAllOffDiagonal[j][4];
                      itmpsigma3 = InterAllOffDiagonal[j][5];
                      itmpsite4 = InterAllOffDiagonal[j][6];
                      itmpsigma4 = InterAllOffDiagonal[j][7];
                      if (isite1 == itmpsite2 && isite2 == itmpsite1 && isite3 == itmpsite4 &&
                          isite4 == itmpsite3) {      //for spin and Kondo
                          if (isigma1 == itmpsigma2 && isigma2 == itmpsigma1 && isigma3 == itmpsigma4 &&
                              isigma4 == itmpsigma3) {
                              ddiff_intall = ParaInterAllOffDiagonal[i] - conj(ParaInterAllOffDiagonal[j]);
                              if (cabs(ddiff_intall) < eps_CheckImag0) {
                                  itmpret = 1;
                                  if (i <= j) {
                                      if (icheckHermiteCount == FALSE) {
                                          icheckHermiteCount = TRUE; // for not double-counting
                                          if (2 * icntHermite >= NInterAllOffDiagonal) {
                                              fprintf(stdoutMPI, "Elements of InterAll are incorrect.\n");
                                              return (-1);
                                          }
                                          for (itmpIdx = 0; itmpIdx < 8; itmpIdx++) {
                                              InterAll[2 * icntHermite][itmpIdx] = InterAllOffDiagonal[i][itmpIdx];
                                          }
                                          for (itmpIdx = 0; itmpIdx < 4; itmpIdx++) {
                                              InterAll[2 * icntHermite + 1][2 * itmpIdx] = InterAllOffDiagonal[i][6 -
                                                                                                                  2 *
                                                                                                                  itmpIdx];
                                              InterAll[2 * icntHermite + 1][2 * itmpIdx + 1] = InterAllOffDiagonal[i][
                                                      7 -
                                                      2 *
                                                      itmpIdx];
                                          }
                                          ParaInterAll[2 * icntHermite] = ParaInterAllOffDiagonal[i];
                                          ParaInterAll[2 * icntHermite + 1] = ParaInterAllOffDiagonal[j];
                                          icntHermite++;
                                          break;
                                      }
                                  }
                              }
                          }
                      }
                  }
              }
          }
      }
      //if counterpart for satisfying hermite conjugate does not exist.
      if (itmpret != 1) {
          fprintf(stdoutMPI, cErrNonHermiteInterAll, isite1, isigma1, isite2, isigma2, isite3, isigma3, isite4, isigma4,
                  creal(ParaInterAllOffDiagonal[i]), cimag(ParaInterAllOffDiagonal[i]));
          icntincorrect++;
      }
  }

  //if (icntincorrect != 0) {
  if (icntincorrect != 0 || NInterAllOffDiagonal != 2*icntHermite) {
    return (-1);
  }

  for (i = 0; i < NInterAllOffDiagonal; i++) {
    for (itmpIdx = 0; itmpIdx < 8; itmpIdx++) {
      InterAllOffDiagonal[i][itmpIdx] = InterAll[i][itmpIdx];
    }
    ParaInterAllOffDiagonal[i] = ParaInterAll[i];
  }

  return 0;
}

/* Rows of InterAllOffDiagonal, ordered by CompareInterAllRowOrder for the
 * Hermitian-partner lookup in CheckInterAllHermite_simple (qsort has no
 * context argument). */
static int **sInterAllRowsForSort = NULL;

/* Lexicographic order of the eight indices of a row; ties by row number, so
 * rows with equal indices stay in input order. */
static int CompareInterAllRowOrder(const void *pa, const void *pb) {
    unsigned int a = *(const unsigned int *) pa;
    unsigned int b = *(const unsigned int *) pb;
    int k;
    for (k = 0; k < 8; k++) {
        if (sInterAllRowsForSort[a][k] != sInterAllRowsForSort[b][k]) {
            return sInterAllRowsForSort[a][k] < sInterAllRowsForSort[b][k] ? -1 : 1;
        }
    }
    return (a > b) - (a < b);
}

static int CompareInterAllKey(const int *key, const int *row) {
    int k;
    for (k = 0; k < 8; k++) {
        if (key[k] != row[k]) return key[k] < row[k] ? -1 : 1;
    }
    return 0;
}

int CheckInterAllHermite_simple
        (
                int **InterAll,
                double complex* ParaInterAll,
                int **InterAllOffDiagonal,
                double complex*ParaInterAllOffDiagonal,
                const int NInterAllOffDiagonal,
                const int iCalcModel
        ) {
    unsigned int i, j, icntincorrect, itmpret;
    int isite1, isite2, isite3, isite4;
    int isigma1, isigma2, isigma3, isigma4;
    int partner[8];
    unsigned int itmpIdx, icntHermite;
    unsigned int ipos, ilo, ihi, imid;
    unsigned int *order;
    int icheckHermiteCount = FALSE;
    double complex ddiff_intall;
    icntincorrect = 0;
    icntHermite = 0;

    /* The partner of row i is looked up in the rows sorted by their indices,
     * instead of by scanning every row: O(N log N) instead of O(N^2).
     * Candidates with the partner's indices are visited in increasing row
     * number, as in a plain scan, so the pairs and their order are unchanged:
     * row i is paired with the first matching row j >= i. */
    order = (unsigned int *) calloc(NInterAllOffDiagonal > 0 ? NInterAllOffDiagonal : 1,
                                    sizeof(unsigned int));
    if (order == NULL) {
        fprintf(stdoutMPI, "Elements of InterAll are incorrect.\n");
        return (-1);
    }
    for (i = 0; i < NInterAllOffDiagonal; i++) order[i] = i;
    sInterAllRowsForSort = InterAllOffDiagonal;
    qsort(order, NInterAllOffDiagonal, sizeof(unsigned int), CompareInterAllRowOrder);
    sInterAllRowsForSort = NULL;

    for (i = 0; i < NInterAllOffDiagonal; i++) {
        itmpret = 0;
        isite1 = InterAllOffDiagonal[i][0];
        isigma1 = InterAllOffDiagonal[i][1];
        isite2 = InterAllOffDiagonal[i][2];
        isigma2 = InterAllOffDiagonal[i][3];
        isite3 = InterAllOffDiagonal[i][4];
        isigma3 = InterAllOffDiagonal[i][5];
        isite4 = InterAllOffDiagonal[i][6];
        isigma4 = InterAllOffDiagonal[i][7];
        icheckHermiteCount = FALSE;
        /* Hermitian partner of (i1 s1 i2 s2 i3 s3 i4 s4) is (i4 s4 i3 s3 i2 s2 i1 s1). */
        partner[0] = isite4; partner[1] = isigma4;
        partner[2] = isite3; partner[3] = isigma3;
        partner[4] = isite2; partner[5] = isigma2;
        partner[6] = isite1; partner[7] = isigma1;
        ilo = 0;
        ihi = NInterAllOffDiagonal;
        while (ilo < ihi) {
            imid = ilo + (ihi - ilo) / 2;
            if (CompareInterAllKey(partner, InterAllOffDiagonal[order[imid]]) > 0) {
                ilo = imid + 1;
            } else {
                ihi = imid;
            }
        }
        for (ipos = ilo; ipos < NInterAllOffDiagonal &&
                         CompareInterAllKey(partner, InterAllOffDiagonal[order[ipos]]) == 0; ipos++) {
            j = order[ipos];
            ddiff_intall = cabs(ParaInterAllOffDiagonal[i] - conj(ParaInterAllOffDiagonal[j]));
            if (cabs(ddiff_intall) < eps_CheckImag0) {
                itmpret = 1;
                if (icheckHermiteCount == FALSE) {
                    if (i <= j) {
                        icheckHermiteCount = TRUE; //for not double counting
                        if (2 * icntHermite >= NInterAllOffDiagonal) {
                            fprintf(stdoutMPI, "Elements of InterAll are incorrect.\n");
                            free(order);
                            return (-1);
                        }
                        for (itmpIdx = 0; itmpIdx < 8; itmpIdx++) {
                            InterAll[2 * icntHermite][itmpIdx] = InterAllOffDiagonal[i][itmpIdx];
                            InterAll[2 * icntHermite + 1][itmpIdx] = InterAllOffDiagonal[j][itmpIdx];
                        }
                        ParaInterAll[2 * icntHermite] = ParaInterAllOffDiagonal[i];
                        ParaInterAll[2 * icntHermite + 1] = ParaInterAllOffDiagonal[j];
                        icntHermite++;
                        break;
                    }
                }
            }
        }
        //if counterpart for satisfying hermite conjugate does not exist.
        if (itmpret != 1) {
            fprintf(stdoutMPI, cErrNonHermiteInterAll, isite1, isigma1, isite2, isigma2, isite3, isigma3, isite4, isigma4,
                    creal(ParaInterAllOffDiagonal[i]), cimag(ParaInterAllOffDiagonal[i]));
            icntincorrect++;
        }
    }
    free(order);

    //if (icntincorrect != 0) {
    if (icntincorrect != 0 || NInterAllOffDiagonal != 2*icntHermite) {
        fprintf(stdoutMPI,"DEBUG: icntincorrect=%d, NInterAllOffDiagonal=%d, icntHermite=%d\n",icntincorrect,NInterAllOffDiagonal,icntHermite);
        return (-1);
    }

    for (i = 0; i < NInterAllOffDiagonal; i++) {
        for (itmpIdx = 0; itmpIdx < 8; itmpIdx++) {
            InterAllOffDiagonal[i][itmpIdx] = InterAll[i][itmpIdx];
        }
        ParaInterAllOffDiagonal[i] = ParaInterAll[i];
    }

    return 0;
}

/// \brief function of getting diagonal components
/// \param InterAll  arrays of information of interall interactions
/// \param ParaInterAll arrays of values of interall interactions
/// \param NInterAll total number of interall interactions
/// \param InterAllDiagonal arrays of information of diagonal part of interall interactions
/// \param ParaInterAllDiagonal arrays of values of diagonal part of interall interactions
/// \param InterAllOffDiagonal arrays of information of off-diagonal part of interall interactions
/// \param ParaInterAllOffDiagonal arrays of values of off-diagonal part of interall interactions
/// \param Chemi arrays of the site of chemical potential
/// \param SpinChemi arrays of the spin of chemical potential
/// \param ParaChemi arrays of the value of chemical potential
/// \param NChemi total number of chemical potential
/// \param iCalcModel Target Model defined in CalcMod file (ex. Spin, SpinGC etc.)
/// \retval 0 succeed to get diagonal interactions.
/// \retval -1 format of interall interactions is incorrect.
/// \version 2.1
/// \author Kazuyoshi Yoshimi (The University of Tokyo)
int GetDiagonalInterAll
        (
                int **InterAll,
                complex double *ParaInterAll,
                const int NInterAll,
                int **InterAllDiagonal,
                double *ParaInterAllDiagonal,
                int **InterAllOffDiagonal,
                complex double *ParaInterAllOffDiagonal,
                int *Chemi,
                int *SpinChemi,
                double *ParaChemi,
                unsigned int *NChemi,
                const int iCalcModel
        )
{
  unsigned int i,icnt_diagonal, icnt_offdiagonal, tmp_i;
  int isite1, isite2, isite3, isite4;
  int isigma1, isigma2, isigma3, isigma4;
  int iret=0;
  icnt_diagonal=0;
  icnt_offdiagonal=0;

  for(i=0; i<NInterAll; i++){
    isite1=InterAll[i][0];
    isigma1=InterAll[i][1];
    isite2=InterAll[i][2];
    isigma2=InterAll[i][3];
    isite3=InterAll[i][4];
    isigma3=InterAll[i][5];
    isite4=InterAll[i][6];
    isigma4=InterAll[i][7];

    //Get Diagonal term
    if(isite1 == isite2 && isite3 == isite4 &&
       isigma1 == isigma2  && isigma3 == isigma4)
    {
      InterAllDiagonal[icnt_diagonal][0]=isite1;
      InterAllDiagonal[icnt_diagonal][1]=isigma1;
      InterAllDiagonal[icnt_diagonal][2]=isite3;
      InterAllDiagonal[icnt_diagonal][3]=isigma3;
      ParaInterAllDiagonal[icnt_diagonal] = creal(ParaInterAll[i]);
      icnt_diagonal++;
      continue;
    }
    else if(isite1 == isite4 && isite2 ==isite3 &&
            isigma1 == isigma4 && isigma2 ==isigma3)
    {
      InterAllDiagonal[icnt_diagonal][0]=isite1;
      InterAllDiagonal[icnt_diagonal][1]=isigma1;
      InterAllDiagonal[icnt_diagonal][2]=isite2;
      InterAllDiagonal[icnt_diagonal][3]=isigma2;
      ParaInterAllDiagonal[icnt_diagonal] = -creal(ParaInterAll[i]);
      Chemi[*NChemi]     = isite1;
      SpinChemi[*NChemi] = isigma1;
      //transfer integral has minus sign for default setting
      ParaChemi[*NChemi] = -creal(ParaInterAll[i]);
      icnt_diagonal++;
      *NChemi +=1;
      continue;
    }
    else{
      //Get Off-Diagonal term
      switch(iCalcModel){
        case Hubbard:
        case HubbardNConserved:
        case HubbardGC:
        case Kondo:
        case KondoNConserved:
        case KondoGC:
        case tJ:
        case tJNConserved:
        case tJGC:
          if(isigma1 == isigma2 && isigma3 == isigma4){
            for(tmp_i=0; tmp_i<8; tmp_i++){
              InterAllOffDiagonal[icnt_offdiagonal][tmp_i]=InterAll[i][tmp_i];
            }
            ParaInterAllOffDiagonal[icnt_offdiagonal] = ParaInterAll[i];
          }
          else if(isigma1==isigma4 && isigma2 == isigma3){
            InterAllOffDiagonal[icnt_offdiagonal][0]=isite1;
            InterAllOffDiagonal[icnt_offdiagonal][1]=isigma1;
            InterAllOffDiagonal[icnt_offdiagonal][2]=isite4;
            InterAllOffDiagonal[icnt_offdiagonal][3]=isigma1;
            InterAllOffDiagonal[icnt_offdiagonal][4]=isite3;
            InterAllOffDiagonal[icnt_offdiagonal][5]=isigma2;
            InterAllOffDiagonal[icnt_offdiagonal][6]=isite2;
            InterAllOffDiagonal[icnt_offdiagonal][7]=isigma2;
            ParaInterAllOffDiagonal[icnt_offdiagonal] = -ParaInterAll[i];
          }
          else{
            // Sz symmetry is assumed
            if(iCalcModel==Hubbard || iCalcModel==Kondo || iCalcModel==tJ){
              fprintf(stdoutMPI, cErrNonConservedInterAll,
                      isite1,
                      isigma1,
                      isite2,
                      isigma2,
                      isite3,
                      isigma3,
                      isite4,
                      isigma4,
                      creal(ParaInterAll[i]),
                      cimag(ParaInterAll[i])
              );
              iret=-1;
            }
            else{
              for(tmp_i=0; tmp_i<8; tmp_i++){
                InterAllOffDiagonal[icnt_offdiagonal][tmp_i]=InterAll[i][tmp_i];
              }
              ParaInterAllOffDiagonal[icnt_offdiagonal] = ParaInterAll[i];
            }
          }
          break;
        case Spin:
        case SpinGC:
          if(isite1 == isite2 && isite3 == isite4){
            for(tmp_i=0; tmp_i<8; tmp_i++){
              InterAllOffDiagonal[icnt_offdiagonal][tmp_i]=InterAll[i][tmp_i];
            }
              ParaInterAllOffDiagonal[icnt_offdiagonal] =ParaInterAll[i];
          }
          break;
        default:
          return(-1);
      }
      if(iret != -1){
        icnt_offdiagonal++;
      }
    }

    if(iret !=0){
      return(-1);
    }
  }

  return 0;
}

/* A diagonal operator n(i1 s1) n(i2 s2), with (i1 s1) <= (i2 s2); n(a) n(a)
 * stands for n(a). im is the imaginary part of one contribution to its
 * coefficient. */
struct InterAllDiagonalImag {
    int idx[4];
    double im;
};

static int CompareInterAllDiagonalImag(const void *pa, const void *pb) {
    const int *a = ((const struct InterAllDiagonalImag *) pa)->idx;
    const int *b = ((const struct InterAllDiagonalImag *) pb)->idx;
    int k;
    for (k = 0; k < 4; k++) {
        if (a[k] != b[k]) return a[k] < b[k] ? -1 : 1;
    }
    return 0;
}

static void SetInterAllDiagonalImag(struct InterAllDiagonalImag *e,
                                    int isite1, int isigma1, int isite2, int isigma2, double im) {
    if (isite1 > isite2 || (isite1 == isite2 && isigma1 > isigma2)) {
        int itmp = isite1; isite1 = isite2; isite2 = itmp;
        itmp = isigma1; isigma1 = isigma2; isigma2 = itmp;
    }
    e->idx[0] = isite1; e->idx[1] = isigma1;
    e->idx[2] = isite2; e->idx[3] = isigma2;
    e->im = im;
}

/* The diagonal rows keep only their real parts, so the imaginary parts must
 * cancel for each operator: c+_a c_a c+_b c_b gives n(a) n(b), and
 * c+_a c_b c+_b c_a gives n(a) - n(a) n(b). Rows whose imaginary parts cancel,
 * such as (a a b b) and (b b a a) with conjugate values, are Hermitian. */
static int CheckInterAllDiagonalReal(int **InterAll, complex double *ParaInterAll, const int NInterAll) {
    struct InterAllDiagonalImag *terms;
    int i, k, n = 0, icntincorrect = 0;
    double im;

    terms = (struct InterAllDiagonalImag *) calloc(NInterAll > 0 ? 2 * (size_t) NInterAll : 1,
                                                  sizeof(*terms));
    if (terms == NULL) {
        fprintf(stdoutMPI, "Error: memory allocation failed while checking InterAll.\n");
        return (-1);
    }
    for (i = 0; i < NInterAll; i++) {
        const int *r = InterAll[i];
        im = cimag(ParaInterAll[i]);
        if (r[0] == r[2] && r[4] == r[6] && r[1] == r[3] && r[5] == r[7]) {
            SetInterAllDiagonalImag(&terms[n++], r[0], r[1], r[4], r[5], im);
        } else if (r[0] == r[6] && r[2] == r[4] && r[1] == r[7] && r[3] == r[5]) {
            SetInterAllDiagonalImag(&terms[n++], r[0], r[1], r[0], r[1], im);
            SetInterAllDiagonalImag(&terms[n++], r[0], r[1], r[2], r[3], -im);
        }
    }
    qsort(terms, n, sizeof(*terms), CompareInterAllDiagonalImag);
    for (i = 0; i < n; i = k) {
        im = 0.0;
        for (k = i; k < n && CompareInterAllDiagonalImag(&terms[i], &terms[k]) == 0; k++) {
            im += terms[k].im;
        }
        if (fabs(im) >= eps_CheckImag0) {
            fprintf(stdoutMPI, cErrNonHermiteInterAllDiagonal, terms[i].idx[0], terms[i].idx[1],
                    terms[i].idx[2], terms[i].idx[3], im);
            icntincorrect++;
        }
    }
    free(terms);
    return icntincorrect == 0 ? 0 : -1;
}

int GetDiagonalInterAll_simple
        (
                int **InterAll,
                complex double *ParaInterAll,
                const int NInterAll,
                int **InterAllDiagonal,
                double *ParaInterAllDiagonal,
                int **InterAllOffDiagonal,
                complex double *ParaInterAllOffDiagonal,
                int *Chemi,
                int *SpinChemi,
                double *ParaChemi,
                unsigned int *NChemi,
                const int iCalcModel
        )
{
    unsigned int i,icnt_diagonal, icnt_offdiagonal, tmp_i;
    int isite1, isite2, isite3, isite4;
    int isigma1, isigma2, isigma3, isigma4;
    icnt_diagonal=0;
    icnt_offdiagonal=0;

    if (CheckInterAllDiagonalReal(InterAll, ParaInterAll, NInterAll) != 0) {
        return (-1);
    }

    for(i=0; i<NInterAll; i++){
        isite1=InterAll[i][0];
        isigma1=InterAll[i][1];
        isite2=InterAll[i][2];
        isigma2=InterAll[i][3];
        isite3=InterAll[i][4];
        isigma3=InterAll[i][5];
        isite4=InterAll[i][6];
        isigma4=InterAll[i][7];

        //Get Diagonal term
        if(isite1 == isite2 && isite3 == isite4 &&
           isigma1 == isigma2  && isigma3 == isigma4)
        {
            InterAllDiagonal[icnt_diagonal][0]=isite1;
            InterAllDiagonal[icnt_diagonal][1]=isigma1;
            InterAllDiagonal[icnt_diagonal][2]=isite3;
            InterAllDiagonal[icnt_diagonal][3]=isigma3;
            ParaInterAllDiagonal[icnt_diagonal] = creal(ParaInterAll[i]);
            icnt_diagonal++;
            continue;
        }
        else if(isite1 == isite4 && isite2 ==isite3 &&
                isigma1 == isigma4 && isigma2 ==isigma3)
        {
            InterAllDiagonal[icnt_diagonal][0]=isite1;
            InterAllDiagonal[icnt_diagonal][1]=isigma1;
            InterAllDiagonal[icnt_diagonal][2]=isite2;
            InterAllDiagonal[icnt_diagonal][3]=isigma2;
            ParaInterAllDiagonal[icnt_diagonal] = -creal(ParaInterAll[i]);
            Chemi[*NChemi]     = isite1;
            SpinChemi[*NChemi] = isigma1;
            //transfer integral has minus sign for default setting
            ParaChemi[*NChemi] = -creal(ParaInterAll[i]);
            icnt_diagonal++;
            *NChemi +=1;
            continue;
        }
        else{
            //Get Off-Diagonal term
            for(tmp_i=0; tmp_i<8; tmp_i++){
                InterAllOffDiagonal[icnt_offdiagonal][tmp_i]=InterAll[i][tmp_i];
            }
            ParaInterAllOffDiagonal[icnt_offdiagonal] = ParaInterAll[i];
            icnt_offdiagonal++;
        }
    }
    return 0;
}

int ArrangeInterAllOffDiagonal
        (
                const int NInterAllOffDiagonal,
                int **InterAllOffDiagonal,
                complex double *ParaInterAllOffDiagonal,
                const int iCalcModel,
                unsigned int *NTransfer,
                const unsigned int transfer_capacity,
                int **Transfer,
                double complex *ParaTransfer
        ) {
    unsigned int i, tmp_i;
    int isite1, isite2, isite3, isite4;
    int isigma1, isigma2, isigma3, isigma4;

    for (i = 0; i < NInterAllOffDiagonal / 2; i++) {
        isite1 = InterAllOffDiagonal[2 * i][0];
        isigma1 = InterAllOffDiagonal[2 * i][1];
        isite2 = InterAllOffDiagonal[2 * i][2];
        isigma2 = InterAllOffDiagonal[2 * i][3];
        isite3 = InterAllOffDiagonal[2 * i][4];
        isigma3 = InterAllOffDiagonal[2 * i][5];
        isite4 = InterAllOffDiagonal[2 * i][6];
        isigma4 = InterAllOffDiagonal[2 * i][7];

        switch (iCalcModel) {
            case Hubbard:
            case HubbardNConserved:
            case Kondo:
            case KondoNConserved:
            case KondoGC:
            case HubbardGC:
            case tJ:
            case tJNConserved:
            case tJGC:
                if (isigma1 == isigma2 && isigma3 == isigma4) {
                    continue;
                } else if (isigma1 == isigma4 && isigma2 == isigma3) {
                    /* c_i^dag c_j c_k^dag c_l =
                     * delta(j,k) c_i^dag c_l - c_i^dag c_l c_k^dag c_j.
                     * Fully diagonal contractions were handled earlier.
                     * These rows are Hermitian pairs; emit both transfers
                     * before replacing the original quartet and its partner. */
                    if (isite2 == isite3 && isite1 != isite4) {
                        double complex value = -ParaInterAllOffDiagonal[2 * i];
                        if (AppendTransfer(NTransfer, transfer_capacity, Transfer, ParaTransfer,
                                           isite1, isigma1, isite4, isigma1, value) != 0 ||
                            AppendTransfer(NTransfer, transfer_capacity, Transfer, ParaTransfer,
                                           isite4, isigma1, isite1, isigma1, conj(value)) != 0)
                            return -1;
                    }
                    InterAllOffDiagonal[2 * i][0] = isite1;
                    InterAllOffDiagonal[2 * i][1] = isigma1;
                    InterAllOffDiagonal[2 * i][2] = isite4;
                    InterAllOffDiagonal[2 * i][3] = isigma1;
                    InterAllOffDiagonal[2 * i][4] = isite3;
                    InterAllOffDiagonal[2 * i][5] = isigma2;
                    InterAllOffDiagonal[2 * i][6] = isite2;
                    InterAllOffDiagonal[2 * i][7] = isigma2;
                    ParaInterAllOffDiagonal[2 * i] = -ParaInterAllOffDiagonal[2 * i];
                } else {
                    // Sz symmetry is assumed
                    if (iCalcModel == Hubbard || iCalcModel == Kondo) {
                        fprintf(stdoutMPI, cErrNonConservedInterAll,
                                isite1,
                                isigma1,
                                isite2,
                                isigma2,
                                isite3,
                                isigma3,
                                isite4,
                                isigma4,
                                creal(ParaInterAllOffDiagonal[2 * i]),
                                cimag(ParaInterAllOffDiagonal[2 * i])
                        );
                        return (-1);
                    }
                }

                for (tmp_i = 0; tmp_i < 4; tmp_i++) {
                    InterAllOffDiagonal[2 * i + 1][2 * tmp_i] = InterAllOffDiagonal[2 * i][6 - 2 * tmp_i];
                    InterAllOffDiagonal[2 * i + 1][2 * tmp_i + 1] = InterAllOffDiagonal[2 * i][7 - 2 * tmp_i];
                }
                ParaInterAllOffDiagonal[2 * i + 1] = conj(ParaInterAllOffDiagonal[2 * i]);
                break;
            case Spin:
            case SpinGC:
                break;
            default:
                return (-1);
        }
    }
    return 0;
}

/** 
 * @brief function of judging a type of define files.
 * 
 * @param[in] argc argument count
 * @param[in] argv argument vector 
 * @param[out] mode a number to show a type of a define file
 * 
 * @retval 0 format is correct
 * @retval -1 format is incorrect
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int JudgeDefType
(
 const int argc,
 char *argv[],
 int *mode
 )
{
  if(argc == 3 && 
     (CheckWords(argv[1], "-e") == 0 ||
      CheckWords(argv[1], "--Expert") == 0)){
    *mode=EXPERT_MODE;
  }
  else if (argc == 3 && 
           (CheckWords(argv[1], "-s") ==0 ||
            CheckWords(argv[1], "--Standard") == 0 )){
    *mode=STANDARD_MODE;
  }
  else if (argc == 3 && 
           (CheckWords(argv[1], "-sdry") == 0 ||
            CheckWords(argv[1], "-s-dry") == 0)
           ){
    *mode = STANDARD_DRY_MODE;
  }
  else if (argc >= 2 &&
           (CheckWords(argv[1], "-v") == 0
            || CheckWords(argv[1], "--version") == 0)
           ) {
    fprintf(stdoutMPI, "\nHPhi version %d.%d.%d",
            HPHI_VERSION_MAJOR, HPHI_VERSION_MINOR, HPHI_VERSION_PATCH);
    if(strlen(GetGitHash()) > 0){
      fprintf(stdoutMPI, " (%s)", GetGitHash());
    }
    fprintf(stdoutMPI, "\n\n");
    exit(0);
  }
  else{
    /*fprintf(stdoutMPI, cErrArgv, argv[1]);*/
    fprintf(stdoutMPI, "\n[Usage] \n");
    fprintf(stdoutMPI, "* Expert mode \n");
    fprintf(stdoutMPI, "   $ HPhi -e {namelist_file} \n");
    fprintf(stdoutMPI, "* Standard mode \n");
    fprintf(stdoutMPI, "   $ HPhi -s {input_file} \n");
    fprintf(stdoutMPI, "* Standard DRY mode \n");
    fprintf(stdoutMPI, "   $ HPhi -sdry {input_file} \n");
    fprintf(stdoutMPI, "   In this mode, Hphi stops after it generats expert input files. \n");
    fprintf(stdoutMPI, "* Print the version \n");
    fprintf(stdoutMPI, "   $ HPhi -v \n\n");
    exit(-1);
  }

  return 0;
}

/** 
 * @brief function of checking format of spin interactions
 * 
 * @param[in] site1 a site number on site1.
 * @param[in] site2 a site number on site2.
 * @param[in] site3 a site number on site3.
 * @param[in] site4 a site number on site4.
 * 
 * @retval 0 format is correct
 * @retval -1 format is incorrect
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int CheckFormatForSpinInt
(
 const int site1,
 const int site2,
 const int site3,
 const int site4
 ){
  if(site1==site2 && site3==site4){
    return 0;
  }

  fprintf(stdoutMPI, cWarningIncorrectFormatForSpin, site1, site2, site3, site4);
  return(-1);

}


/// \brief function of checking format of Kondo interactions
/// \param isite1 a site number on site1
/// \param isite2 a site number on site2
/// \param isite3 a site number on site3
/// \param isite4 a site number on site4
/// \param iLocInfo An array with the value of S at each site.
/// \retval  0 format is correct
/// \retval  -1 format is incorrect
/// \version 0.1
/// \author Takahiro Misawa (The University of Tokyo)
/// \author Kazuyoshi Yoshimi (The University of Tokyo)
int CheckFormatForKondoInt
        (
                const int isite1, const int isite2,
                const int isite3, const int isite4,
                int* iLocInfo
        )
{
  if (iLocInfo[isite1] != ITINERANT || iLocInfo[isite2] != ITINERANT) {
    if (isite1 != isite2) {
      fprintf(stdoutMPI, cErrIncorrectFormatForKondoInt, isite1, isite2, isite3, isite4);
      return -1;
    }
  }
  if (iLocInfo[isite3] != ITINERANT || iLocInfo[isite4] != ITINERANT) {
    if (isite3 != isite4) {
      fprintf(stdoutMPI, cErrIncorrectFormatForKondoInt, isite1, isite2, isite3, isite4);
      return -1;
    }
  }
  return 0;
}

/** 
 * @brief function to set convergence factors
 * 
 * @param[in] X Define list to get Lanczos eps.
 * @version 0.1
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
void SetConvergenceFactor
(
 struct DefineList *X
 )
{
  //In future, convergence facator can be set by a def file.
  int neps = -8;
  int nepsCG =-8;
  int nEnergy = -12;
  eps=pow(10.0, neps);
  eps_CG=pow(10.0, nepsCG);
  eps_Lanczos     = pow(10,-X->LanczosEps);
  eps_Energy = pow(10.0, nEnergy);
}

/** 
 * @brief function of checking indexies of localized spin
 * 
 * @param [inout] X Define list to get and put information of localized spin
 * 
 * @return TURE Indecies of localizes spin is correct
 * @return FALSE Indecies of localizes spin is incorrect
 * @version 0.2
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 * @author Takahiro Misawa (The University of Tokyo)
 */
int CheckLocSpin
(
 struct DefineList *X
 )
{

  unsigned int i=0;
  switch(X->iCalcModel){
  case Hubbard:
  case HubbardNConserved:
  case HubbardGC:
  case tJ:
  case tJNConserved:
  case tJGC:
  case SpinlessFermion:
  case SpinlessFermionGC:
    for(i=0; i<X->Nsite; i++){
      if(X->LocSpn[i]!=ITINERANT){
        return FALSE;
      }
    }
    break;

  case Kondo:
  case KondoNConserved:
  case KondoGC:
    for(i=0; i<X->Nsite; i++){
      if(X->LocSpn[i]>LOCSPIN){
        X->iFlgGeneralSpin=TRUE;
      }
      else if(X->LocSpn[i]<ITINERANT){
        return FALSE;
      }
    }
    break;

  case Spin:
  case SpinGC:
    for(i=0; i<X->Nsite; i++){
      if(X->LocSpn[i]>LOCSPIN){
        X->iFlgGeneralSpin=TRUE;
      }
      else if(X->LocSpn[i]<LOCSPIN){
        return FALSE;
      }
    }
    break;
  
  default:
    return FALSE;
    //break;
  }

  if(CheckTotal2Sz(X) != TRUE){
    return FALSE;
  }
  return TRUE;
}  

/** 
 * 
 * @brief function of resetting number of interactions
 * 
 * @param[out] X Define list to add number of ising coulomnb interactions
 * @version 0.2
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 * @author Takahiro Misawa (The University of Tokyo)
 */
void ResetInteractionNum
(
 struct DefineList *X
 )
{
  X->NHundCoupling += X->NIsingCoupling;
  X->NCoulombInter += X->NIsingCoupling;
}

/** 
 * @brief function of initializing interactions
 * 
 * @param[out] X Define list to initialize number of interactions
 * @version 0.1
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 * @author Takahiro Misawa (The University of Tokyo)
 */
void InitializeInteractionNum
(
 struct DefineList *X
 )
{
  X->NTransfer=0;
  X->NTransferCapacity=0;
  X->NCoulombIntra=0;
  X->NCoulombInter=0;
  X->NIsingCoupling=0;
  X->NPairLiftCoupling=0;
  X->NInterAll=0;
  X->NNBodyInterAll=0;
  X->NNBodyInterAll_Diagonal=0;
  X->NNBodyInterAll_OffDiagonal=0;
  X->NBodyInterAll_TotalFactors=0;
  X->NBodyInterAll_TotalCanonicalFactors=0;
  X->NBodyInterAll_MaxN=0;
  X->NNBodyG=0;
  X->NBodyG_TotalFactors=0;
  X->NBodyG_TotalCanonicalFactors=0;
  X->NBodyG_MaxN=0;
  X->NAnomalousTerm=0;
  X->NAnomalousG=0;
  X->NCisAjt=0;
  X->NCisAjtCkuAlvDC=0;
  X->NTBody=0;
  X->NFBody=0;
  X->NSBody=0;
  X->flag_read_invtemp=0;
  X->NSingleExcitationOperator=0;
  X->NPairExcitationOperator=0;
  X->NSingleExcitationOperatorBra=0;
  X->NPairExcitationOperatorBra=0;
  //[s] Time Evolution
  X->NTETimeSteps=0;
  X->NTETransferCapacity=0;
  X->NLaser=0;
  X->NTEInterAll=0;
  X->NTETransfer=0;
  //[e] Time Evolution

}


///
/// \brief function of checking spin index for all interactions
/// \param isite1 a site number on site1
/// \param isigma1 a spin index on site1
/// \param isite2 a site number on site2
/// \param isigma2 a spin index on site2
/// \param isite3 a site number on site3
/// \param isigma3 a spin index on site3
/// \param isite4 a site number on site4
/// \param isigma4 a spin index on site4
/// \param iLocInfo An array with the value of S at each site.
/// \retval  TRUE spin index is correct
/// \retval  FALSE spin index is incorrect
/// \version 0.2
/// \author Kazuyoshi Yoshimi (The University of Tokyo)
/// \author Takahiro Misawa (The University of Tokyo)
int CheckGeneralSpinIndexForInterAll
(
        const int isite1, const int isigma1,
        const int isite2, const int isigma2,
        const int isite3, const int isigma3,
        const int isite4, const int isigma4,
        int* iLocInfo
 )
{
   if( isigma1 > iLocInfo[isite1] || isigma2 >iLocInfo[isite2]
         ||isigma3 > iLocInfo[isite3] || isigma4 >iLocInfo[isite4]){
        fprintf(stdoutMPI, "%s", cErrIncorrectSpinIndexForInter);
        return FALSE;
    }
  return TRUE;
}

/** 
 * @brief function of checking spin index for transfers
 * 
 * @param[in] X Define list to get informations of transfers
 * @retval TRUE spin index is correct
 * @retval FALSE spin index is incorrect
 * @version 0.2
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 * @author Takahiro Misawa (The University of Tokyo)
 */
int CheckSpinIndexForTrans
(
 struct DefineList *X
 )
{
  unsigned int i=0;
  int isite1, isite2;
  int isigma1, isigma2;
  if(X->iFlgGeneralSpin==TRUE){
    for(i=0; i<X->NTransfer; i++){
      isite1 =X->GeneralTransfer[i][0];
      isigma1=X->GeneralTransfer[i][1];
      isite2 =X->GeneralTransfer[i][2];
      isigma2=X->GeneralTransfer[i][3];
      if(isigma1 > X->LocSpn[isite1] || isigma2 >X->LocSpn[isite2]){
        fprintf(stdoutMPI, "%s", cErrIncorrectSpinIndexForTrans);
        return FALSE;
      }
    }
  }
  return TRUE;
}

/** 
 * @brief function of checking an input data of total2Sz
 * 
 * @param[in] X Define list to get informations of transfers
 * @retval TRUE spin index is correct
 * @retval FALSE spin index is incorrect
 * @version 0.2
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 * @author Takahiro Misawa (The University of Tokyo)
 */
int CheckTotal2Sz
(
 struct DefineList *X
 )
{
  if(X->iFlgSzConserved==TRUE && X->iFlgGeneralSpin==FALSE){
    int tmp_Nup=X->NLocSpn+X->NCond+X->Total2Sz;
    int tmp_Ndown=X->NLocSpn+X->NCond-X->Total2Sz;
    if(tmp_Nup%2 != 0 && tmp_Ndown%2 !=0){
      printf("Nup=%d, Ndown=%d\n",X->Nup,X->Ndown);
      fprintf(stdoutMPI, "2Sz is incorrect.\n");
      return FALSE;
    }
  }
  return TRUE;
}

/**
 *
 * @brief function of checking whether ctmp is same as cKeyWord or not
 *
 * @param[in] ctmp A word to be checked whether it matches the registerd keyword or not.
 * @param[in] cKeyWord Registered keyword name
 * @return 0 ctmp is same as cKeyWord
 *
 * @version 1.1.0
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int CheckWords(
               const char* ctmp,
               const char* cKeyWord
               )
{
  unsigned int i=0;

  char ctmp_small[256]={0};
  char cKW_small[256]={0};
  unsigned int n;
  n=strlen(cKeyWord);
  strncpy(cKW_small, cKeyWord, n);

  for(i=0; i<n; i++){
    cKW_small[i]=tolower(cKW_small[i]);
  }
  n=strlen(ctmp);
  strncpy(ctmp_small, ctmp, n);
  for(i=0; i<n; i++){
    ctmp_small[i]=tolower(ctmp_small[i]);
  }
  if(n<strlen(cKW_small)) n=strlen(cKW_small);
  return(strncmp(ctmp_small, cKW_small, n));
}

///
/// \brief function of getting file name labeled by the keyword
/// \param iKWidx index of keyword
/// \param FileName filename
/// \retval 0 normally finished getting file name.
/// \retval -1 unnormally finished getting file name.
int GetFileNameByKW(
        int iKWidx,
        char **FileName
){
  if(cFileNameListFile == NULL){
    return -1;
  }
  *FileName=cFileNameListFile[iKWidx];
  return 0;
}


/**
 * @brief Check InterAll condition.
 * @param[in] iCalcModel Target Model defined in CalcMod file (ex. Spin, SpinGC etc.).
 * @param[in] Nsite  A total number of site.
 * @param[in] iFlgGeneralSpin  Flag for general spin (TRUE: General Spin, FALSE: Spin-1/2).
 * @param[in] iFlgSymmetryBasis Whether original rows target a TransSym sector.
 * @param[in] iLocInfo An array with the value of S at each site
 * @param[in] isite1 a site number on the site A.
 * @param[in] isigma1 a spin index on the site A.
 * @param[in] isite2 a site number on the site B.
 * @param[in] isigma2 a spin index on the site B.
 * @param[in] isite3 a site number on the site C.
 * @param[in] isigma3 a spin index on the site C.
 * @param[in] isite4 a site number on the site D.
 * @param[in] isigma4 a spin index on the site D.
 * @retval 0 normally finished reading file.
 * @retval -1 unnormally finished reading file.
 * @version 2.2
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 **/
int CheckInterAllCondition(
        int iCalcModel,
        int Nsite,
        int iFlgGeneralSpin,
        int iFlgSymmetryBasis,
        int *iLocInfo,
        int isite1, int isigma1,
        int isite2, int isigma2,
        int isite3, int isigma3,
        int isite4, int isigma4
){
  if(CheckQuadSite(isite1, isite2, isite3, isite4, Nsite) !=0){
    fprintf(stderr, "%s", "Error: Site index of InterAll is incorrect.\n");
    return(-1);
  }

  if(iCalcModel == Spin || iCalcModel ==SpinGC){
    if(CheckFormatForSpinInt(isite1, isite2, isite3, isite4)!=0){
      fprintf(stderr, "%s", "Error: Spin index of InterAll is incorrect.\n");
      return(-1);
    }
  }
  else if(iCalcModel == SpinlessFermion || iCalcModel==SpinlessFermionGC){
    if(isigma1 !=0 || isigma2 != 0 || isigma3 != 0 || isigma4 !=0){
      fprintf(stderr, "%s", "Error: Spin index of InterAll is incorrect.\n");
      return -1;
    }
  }
  /* Check original GC sector rows before diagonal extraction and Hermitian
   * pairing reuse InterAll as scratch storage. Raw GC keeps its old scope. */
  else if(iCalcModel == Kondo || iCalcModel == KondoNConserved ||
          (iCalcModel == KondoGC && iFlgSymmetryBasis == TRUE)){
    if(CheckFormatForKondoInt(isite1, isite2, isite3, isite4, iLocInfo)!=0){
      return -1;
    }
  }

  if(iFlgGeneralSpin ==TRUE) {
    if(CheckGeneralSpinIndexForInterAll(isite1, isigma1, isite2, isigma2, isite3, isigma3, isite4, isigma4, iLocInfo)!=TRUE){
      return -1;
    }
  }
  return 0;
}

static unsigned long InterAllRowHash(const int *key) {
  unsigned long long h = 1469598103934665603ULL; /* FNV-1a */
  int k;
  for (k = 0; k < 8; k++) {
    h ^= (unsigned int) key[k];
    h *= 1099511628211ULL;
  }
  return (unsigned long) (h ^ (h >> 32));
}

/// \brief Allocate an empty row index for up to \p capacity InterAll rows.
/// The table has at least twice as many slots as rows, so probing stays short.
static int InterAllRowIndexInit(struct InterAllRowIndex *index, int capacity) {
  unsigned long size = 16;
  index->slot = NULL;
  /* 2 * capacity must fit, and so must the next power of two above it. */
  if (capacity > 0 && (unsigned long) capacity > (ULONG_MAX >> 2)) return -1;
  while (size < 2UL * (unsigned long) (capacity > 0 ? capacity : 1)) size <<= 1;
  index->slot = (unsigned int *) calloc(size, sizeof(unsigned int));
  index->mask = size - 1;
  return index->slot == NULL ? -1 : 0;
}

static void InterAllRowIndexFree(struct InterAllRowIndex *index) {
  free(index->slot);
  index->slot = NULL;
}

///
/// \brief Input InterAll Interactions (Operators of the same kinds are grouped together).
/// \param icnt_interall total number of interall interactions
/// \param iInterAllInfo arrays of information of interall interactions
/// \param cInterAllValue arrays of values of interall interactions
/// \param[in] isite1 a site number on the site 1.
/// \param[in] isigma1 a spin index on the site 1.
/// \param[in] isite2 a site number on the site 2.
/// \param[in] isigma2 a spin index on the site 2.
/// \param[in] isite3 a site number on the site 3.
/// \param[in] isigma3 a spin index on the site 3.
/// \param[in] isite4 a site number on the site 4.
/// \param[in] isigma4 a spin index on the site 4.
/// \param dvalue_re
/// \param dvalue_im
/// \param index hash table of the rows read so far (see InterAllRowIndexInit);
///   NULL falls back to scanning every row.
/// \return 0 Interaction is off-diagonal
/// \return 1 Interaction is diagonal
int InputInterAllInfo(
        int *icnt_interall,
        int **iInterAllInfo,
        double complex *cInterAllValue,
        int isite1, int isigma1,
        int isite2, int isigma2,
        int isite3, int isigma3,
        int isite4, int isigma4,
        double dvalue_re, double dvalue_im,
        struct InterAllRowIndex *index
) {
  int i = 0;
  int iflg_interall = 0;
  int key[8];
  unsigned long pos = 0;
  key[0] = isite1; key[1] = isigma1; key[2] = isite2; key[3] = isigma2;
  key[4] = isite3; key[5] = isigma3; key[6] = isite4; key[7] = isigma4;
  //Collect and sum same components of InterAll interactions
  if (index != NULL) {
    pos = InterAllRowHash(key) & index->mask;
    while (index->slot[pos] != 0) {
      i = (int) index->slot[pos] - 1;
      if (memcmp(iInterAllInfo[i], key, sizeof(key)) == 0) {
        cInterAllValue[i] += dvalue_re + dvalue_im * I;
        return 0;
      }
      pos = (pos + 1) & index->mask;
    }
  } else {
    for (i = 0; i < *icnt_interall; i++) {
      if (isite1 == iInterAllInfo[i][0] && isite2 == iInterAllInfo[i][2] &&
          isite3 == iInterAllInfo[i][4] && isite4 == iInterAllInfo[i][6] &&
          isigma1 == iInterAllInfo[i][1] && isigma2 == iInterAllInfo[i][3] &&
          isigma3 == iInterAllInfo[i][5] && isigma4 == iInterAllInfo[i][7]) {
        cInterAllValue[i] += dvalue_re + dvalue_im * I;
        iflg_interall = 1;
        return 0;
      }
    }
  }

  //Input all InterAll interactions
  if (iflg_interall == 0) {
    iInterAllInfo[*icnt_interall][0] = isite1;
    iInterAllInfo[*icnt_interall][1] = isigma1;
    iInterAllInfo[*icnt_interall][2] = isite2;
    iInterAllInfo[*icnt_interall][3] = isigma2;
    iInterAllInfo[*icnt_interall][4] = isite3;
    iInterAllInfo[*icnt_interall][5] = isigma3;
    iInterAllInfo[*icnt_interall][6] = isite4;
    iInterAllInfo[*icnt_interall][7] = isigma4;
    cInterAllValue[*icnt_interall] = dvalue_re + I * dvalue_im;
    if (index != NULL) index->slot[pos] = (unsigned int) (*icnt_interall + 1);
    *icnt_interall+=1;
    //Check Diagonal part or not
    if (isite1 == isite2 && isite3 == isite4 &&
        isigma1 == isigma2 && isigma3 == isigma4) { //normal diagonal part
      return 1;
    } else if (isite1 == isite4 && isite2 == isite3 &&
               isigma1 == isigma4 && isigma2 == isigma3) { //hund term
      return 1;
    }
  }
  return 0;
}



/**
 * @brief Check Hermite for TETransfer integrals.
 * @param[in] X Define List for getting transfer integrals.
 * @param[in] NTETransfer total number of transfer integrals
 * @param[in] idx index for time step.
 * @retval 0 Hermite.
 * @retval -1 NonHermite.
 **/
int CheckTETransferHermite
        (
                struct DefineList *X,
                const int NTETransfer,
                const int idx
        )
{
  unsigned int i,j;
  int isite1, isite2;
  int isigma1, isigma2;
  int itmpsite1, itmpsite2;
  int itmpsigma1, itmpsigma2;
  int itmperrsite1, itmperrsite2;
  int itmperrsigma1, itmperrsigma2;
  double complex dcerrTrans;
  int icheckHermiteCount;
  int iCount=0;

  double  complex ddiff_trans;
  unsigned int itmpIdx, icntHermite, icntchemi;
  icntHermite=0;
  icntchemi=0;

  int** tmp_TETransfer = i_2d_allocate(NTETransfer, 4);
  double complex*tmp_paraTETransfer = (double complex*)malloc((NTETransfer)*sizeof(double complex));

  //copy
  for(i=0; i<NTETransfer; i++){
    for(j=0; j<4; j++){
      tmp_TETransfer[i][j]=X->TETransfer[idx][i][j];
      X->TETransfer[idx][i][j]=0;
    }
    tmp_paraTETransfer[i] = X->ParaTETransfer[idx][i];
    X->ParaTETransfer[idx][i]=0.0;
  }

  for(i=0; i<NTETransfer; i++){
    isite1=tmp_TETransfer[i][0];
    isigma1=tmp_TETransfer[i][1];
    isite2=tmp_TETransfer[i][2];
    isigma2=tmp_TETransfer[i][3];
    icheckHermiteCount=FALSE;
    for(j=0; j<NTETransfer; j++){
      itmpsite1=tmp_TETransfer[j][0];
      itmpsigma1=tmp_TETransfer[j][1];
      itmpsite2=tmp_TETransfer[j][2];
      itmpsigma2=tmp_TETransfer[j][3];
      if(isite1 == itmpsite2 && isite2 == itmpsite1){
        if(isigma1 == itmpsigma2 && isigma2 == itmpsigma1){

          ddiff_trans = tmp_paraTETransfer[i]-conj(tmp_paraTETransfer[j]);
          if(cabs(ddiff_trans) > eps_CheckImag0 ){
            itmperrsite1=itmpsite1;
            itmperrsigma1=itmpsigma1;
            itmperrsite2=itmpsite2;
            itmperrsigma2=itmpsigma2;
            dcerrTrans=tmp_paraTETransfer[j];
            fprintf(stdoutMPI, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, creal(tmp_paraTETransfer[i]), cimag(tmp_paraTETransfer[i]));
            fprintf(stdoutMPI, cErrNonHermiteTrans, itmperrsite1, itmperrsigma1, itmperrsite2, itmperrsigma2, creal(dcerrTrans), cimag(dcerrTrans));
            iCount++;
          }
          else{
            if (icheckHermiteCount == FALSE) {
              if(i<=j){
                if(2*icntHermite >= NTETransfer){
                  fprintf(stderr, "Elements of Transfers are incorrect.\n");
                  return(-1);
                }
                if(isite1 !=isite2 || isigma1 !=isigma2){
                  for(itmpIdx=0; itmpIdx<4; itmpIdx++){
                    X->TETransfer[idx][2*icntHermite][itmpIdx]=tmp_TETransfer[i][itmpIdx];
                    X->TETransfer[idx][2*icntHermite+1][itmpIdx]=tmp_TETransfer[j][itmpIdx];
                  }
                  X->ParaTETransfer[idx][2*icntHermite]=tmp_paraTETransfer[i];
                  X->ParaTETransfer[idx][2*icntHermite+1]=tmp_paraTETransfer[j];
                  icntHermite++;
                }
                else{
                  X->TETransferDiagonal[idx][icntchemi][0] = tmp_TETransfer[i][0];
                  X->TETransferDiagonal[idx][icntchemi][1] = tmp_TETransfer[i][1];
                  X->ParaTETransferDiagonal[idx][icntchemi] = creal(tmp_paraTETransfer[i]);
                  icntchemi+=1;
                }
              }
              icheckHermiteCount = TRUE;
            }
          }
        }
      }
    }

    //if counterpart for satisfying hermite conjugate does not exist.
    if(icheckHermiteCount == FALSE){
      fprintf(stdoutMPI, cErrNonHermiteTrans, isite1, isigma1, isite2, isigma2, creal(tmp_paraTETransfer[i]), cimag(tmp_paraTETransfer[i]));
      iCount++;
      //fprintf(stdoutMPI, cErrNonHermiteTrans, itmperrsite1, itmperrsigma1, itmperrsite2, itmperrsigma2, creal(dcerrTrans), cimag(dcerrTrans));
      //return(-1);
    }
  }

  if(iCount !=0){
    return -1;
  }

  X->NTETransfer[idx]=2*icntHermite;
  X->NTETransferDiagonal[idx]=icntchemi;


  free_i_2d_allocate(tmp_TETransfer);
  free(tmp_paraTETransfer);
  return 0;
}
/**
@page page_addexpert Add new input-file for Expert mode
When you add a new input file to _namelist file_,
the following procedures must be needed.
In the following, we add the keyword "Test" as an example.

1. Add a new keyword to the end of @c cKWListOfFileNameList in @c readdef.c.
```
static char cKWListOfFileNameList[][D_CharTmpReadDef]
={
  "CalcMod",
  "ModPara",
  "LocSpin",
  "Trans",
  "CoulombIntra",
  "CoulombInter",
  "Hund",
  "PairHop",
  "Exchange",
  "InterAll",
  "OneBodyG",
  "TwoBodyG",
  "PairLift",
  "Ising",
  "Boost",
  "SingleExcitation",
  "PairExcitation",
  "SpectrumVec",
  "Laser",
  "TEOneBody",
  "TETwoBody"
  "Test"
}
```
Here, `` D_CharTmpReadDef `` is set as `` 200 `` in readdef.h.
If the the character number of added keyword exceeds `` 200 ``, please change the value.

2. Define the index of keyword (such as KWCalcMod, KWModPara...) in @c readdef.h.
```
#define KWCalcMod 0
#define KWModPara 1
#define KWLocSpin 2
#define KWTrans 3
#define KWCoulombIntra 4
#define KWCoulombInter 5
#define KWHund 6
#define KWPairHop 7
#define KWExchange 8
#define KWInterAll 9
#define KWOneBodyG 10
#define KWTwoBodyG 11
#define KWPairLift 12
#define KWIsing 13
#define KWBoost 14
#define KWSingleExcitation 15
#define KWPairExcitation 16
#define KWSpectrumVec 17
#define KWLaser 18
#define KWTEOneBody 19
#define KWTETwoBody 20
#define KWTest 21
```
The defined value must be same as the index of cKWListOfFileNameList
to get the name of keyword, i.e. cKWListOfFileNameList[KWTest] = "Test".

3. Add procedure of reading the file in @c ReadDefFileNInt function in @c readdef.c.
 ```
 for(iKWidx=0; iKWidx< D_iKWNumDef; iKWidx++) {
    strcpy(defname, cFileNameListFile[iKWidx]);

    if (strcmp(defname, "") == 0) continue;
    if(iKWidx==KWSpectrumVec){
      continue;
    }
    fprintf(stdoutMPI, cReadFile, defname, cKWListOfFileNameList[iKWidx]);
    fp = fopenMPI(defname, "r");
    if (fp == NULL) return ReadDefFileError(defname);
    switch (iKWidx) {
    case KWTest:
        fgetsMPI(...); //Add the procedure to read-line here.
    }
 ```
@sa ReadDefFileNInt

4. Use @c InitializeInteractionNum function to initialize variables.
 ```
 void InitializeInteractionNum
(
 struct DefineList *X
 )
{
  X->NTransfer=0;
  X->NCoulombIntra=0;
  X->NCoulombInter=0;
  X->NIsingCoupling=0;
  X->NPairLiftCoupling=0;
  X->NInterAll=0;
  X->NCisAjt=0;
  X->NCisAjtCkuAlvDC=0;
  X->NSingleExcitationOperator=0;
  X->NPairExcitationOperator=0;
  //[s] Time Evolution
  X->NTETimeSteps=0;
  X->NLaser=0;
  X->NTEInterAll=0;
  X->NTETransfer=0;
  //[e] Time Evolution
  X->NTest = 0;
}
 ```
    @sa  InitializeInteractionNum
5. The memories of arrays are stored by setmem_def function in @c xsetmem.c.
   @sa  setmem_def
 **/

/**
@page page_addmodpara Add new parameter into modpara

You can set a value of parameters with a new keyword in ``modpara`` file by following way.

- Define a new variable corresponding to the above parameter in @c struct.h file.

- The value with the keyword are read by `` ReadDefFileNInt `` function in @c readdef.c.

  In the following, we describe the detail of the flow of reading the parameter.

  To read the parameter, the switch statement where ``iKWidx`` matches ``KWModPara`` is used.
  The detail of the reading flow in this function are described as follows.

1. The first eight lines are header (not touch!).
  ```
        //! Read Header (5 lines).
       fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //1
       fgetsMPI(ctmp2, 256, fp);
       sscanf(ctmp2, "%s %d\n", ctmp, &itmp); //2
       fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //3
       fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //4
       fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp); //5
       //! Read header name for files about data
       fgetsMPI(ctmp2, 256, fp);
       sscanf(ctmp2, "%s %s\n", ctmp, X->CDataFileHead); //6
        //! Read header name for files about parameters
       fgetsMPI(ctmp2, 256, fp);
       sscanf(ctmp2, "%s %s\n", ctmp, X->CParaFileHead); //7
       //! Read header (1 line).
       fgetsMPI(ctmp, sizeof(ctmp) / sizeof(char), fp);   //8
  ```

2. Each line is read by ``` fgetsMPI(ctmp2, 256, fp) ``` function.

3. The line is divided into keyword and number by using ``CheckWords`` function.

   For example, when you add new key word "NTest", you can get the value as follows:
   ```
        if (CheckWords(ctmp, "NTest") == 0) {
                X->NTest = (int) dtmp;
              }
   ```

@sa ReadDefFileNInt, CheckWords
*/

/**
@page page_addcalcmod Add new calculation mode into calcmod

You can set a new calculation mode with a new keyword in ``calcmod`` file by following way.

- Define a new variable corresponding to the new calculation mode in @c struct.h file.

- The value with the keyword are read by `` ReadcalcmodFile `` function in @c readdef.c.

In the following, we describe the detail of the flow of setting the calculation mode.

1. Set initial value at the beginning of ReadcalcmodFile function.
  ```
  X->iCalcType=0;
  X->iFlgFiniteTemperature=0;
  X->iCalcModel=0;
  X->iOutputMode=0;
  X->iCalcEigenVec=0;
  X->iInitialVecType=0;
  X->iOutputEigenVec=0;
  X->iInputEigenVec=0;
  X->iOutputHam=0;
  X->iInputHam=0;
  X->iFlgCalcSpec=0;
  X->iReStart=0;
  X->iFlgMPI=0;
  ```

2. Each line is read by ``` fgetsMPI ``` function. 
   ``GetKWWithIdx`` function reads ctmp = keyword, itmp=index.
  ```
   while( fgetsMPI(ctmpLine, D_CharTmpReadDef+D_CharKWDMAX, fp)!=NULL ){
    if( (iret=GetKWWithIdx(ctmpLine, ctmp, &itmp)) !=0){
      if(iret==1) continue;
      return(-1);
    }   
    if(CheckWords(ctmp, "CalcType")==0){
      X->iCalcType=itmp;
    }
   ...
   }
  ```


3. The line is divided into keyword and number by using ``CheckWords`` function.

   For example, when you add new key word "NTest", you can get the value as follows:
   ```
        if (CheckWords(ctmp, "NTest") == 0) {
                X->NTest = (int) dtmp;
              }
   ```

@sa ReadcalcmodFile, CheckWords
*/
