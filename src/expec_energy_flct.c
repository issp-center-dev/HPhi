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
 * @file expec_energy_flct.c
 *
 * @brief Compute energy expectation value and energy fluctuation (variance)
 *
 * Calculates:
 * - Energy: E = <psi|H|psi>
 * - Energy squared: E2 = <psi|H^2|psi>
 * - Variance: Var(E) = E2 - E^2 (measures eigenstate quality)
 *
 * A small variance indicates the state is close to an eigenstate.
 * For exact eigenstates, Var(E) = 0.
 *
 * Mode:
 * - Sets X->Large.mode = M_ENERGY
 * - Full H|psi> computation followed by inner product
 *
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
#include "bitcalc.h"
#include "mltplyCommon.h"
#include "mltply.h"
#include "expec_energy_flct.h"
#include "wrapperMPI.h"
#include "CalcTime.h"
#include "symmetry_basis.h"
#include "symmetry_observables.h"

/**
 * @brief Calculate energy expectation value and variance
 *
 * Computes E = <psi|H|psi> and E2 = <psi|H^2|psi> to obtain energy and
 * its fluctuation. The variance Var(E) = E2 - E^2 serves as an accuracy
 * measure: smaller variance means better approximation to eigenstate.
 *
 * Calculation method:
 * 1. Compute v0 = H*v1 using mltply()
 * 2. E = <v1|v0> = <psi|H|psi>
 * 3. E2 = <v0|v0> = <H*psi|H*psi> = <psi|H^2|psi>
 * 4. Var = E2 - E^2
 *
 * Results stored in:
 * - X->Phys.energy: Energy expectation value
 * - X->Phys.var: Energy variance
 *
 * @param X Struct containing physical quantities [in,out]
 *
 * @return 0 on success, -1 on error
 *
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int expec_energy_flct(struct BindStruct *X){

  long unsigned int i,j;
  long unsigned int irght,ilft,ihfbit;
  double complex dam_pr,dam_pr1;
  long unsigned int i_max;

  switch(X->Def.iCalcType){
  case Lanczos:
    fprintf(stdoutMPI, "%s", cLogExpecEnergyStart);
    TimeKeeper(X, cFileNameTimeKeep, cExpecStart, "a");
    break;
  case TPQCalc:
  case cTPQ:
  case TimeEvolution:
#ifdef _DEBUG
    fprintf(stdoutMPI, "%s", cLogExpecEnergyStart);
    TimeKeeperWithStep(X, cFileNameTimeKeep, cTPQExpecStart, "a", step_i);
#endif
    break;
  case FullDiag:
  case CG:
    break;
  default:
    return -1;
  }

  i_max=X->Check.idim_max;      
  if(GetSplitBitByModel(X->Def.Nsite, X->Def.iCalcModel, &irght, &ilft, &ihfbit)!=0){
    return -1;
  }

  X->Large.i_max    = i_max;
  X->Large.irght    = irght;
  X->Large.ilft     = ilft;
  X->Large.ihfbit   = ihfbit;
  X->Large.mode     = M_ENERGY;
  X->Phys.energy=0.0;

  int nCalcFlct;
  if(X->Def.iCalcType == Lanczos){
    nCalcFlct=4301;
  }
  else if (X->Def.iCalcType == TPQCalc){
    nCalcFlct=3201;
  }
  else{//For FullDiag
    nCalcFlct=5301;
  }
  StartTimer(nCalcFlct);
  
  switch(X->Def.iCalcModel){
  case HubbardGC:
      /* A sector stores representatives, not the raw GC list. */
      if (X->Def.iFlgSymmetryBasis == TRUE) {
          if (expec_energy_flct_Hubbard(X) != 0) return -1;
      } else {
          expec_energy_flct_HubbardGC(X);
      }
  break;
  case Hubbard:
  case HubbardNConserved:
  case tJ:
  case tJNConserved:
  case tJGC:
  case Kondo:
  case KondoNConserved:
  case KondoGC:
      if (expec_energy_flct_Hubbard(X) != 0) return -1;
  break;
  
  case SpinGC:
  if(X->Def.iFlgGeneralSpin == FALSE) {
      if (expec_energy_flct_HalfSpinGC(X) != 0) return -1;
  }
  else{//for generalspin
      expec_energy_flct_GeneralSpinGC(X);
  }
  break;/*case SpinGC*/
  /* SpinGCBoost */
  case Spin:
    /*
    if(X->Def.iFlgGeneralSpin == FALSE){
      expec_energy_flct_HalfSpin(X);
    }
    else{
      expec_energy_flct_GeneralSpin(X);
    }
     */
      X->Phys.doublon   = 0.0;
      X->Phys.doublon2  = 0.0;
      X->Phys.num       = X->Def.NsiteMPI;
      X->Phys.num2      = X->Def.NsiteMPI*X->Def.NsiteMPI;
      X->Phys.Sz        = 0.5 * (double)X->Def.Total2SzMPI;
      X->Phys.Sz2       = X->Phys.Sz * X->Phys.Sz;
    break;

  case SpinlessFermion:
      // Canonical ensemble: particle number is fixed (use total across MPI)
      X->Phys.doublon   = 0.0;
      X->Phys.doublon2  = 0.0;
      X->Phys.num       = X->Def.NeMPI;
      X->Phys.num2      = X->Def.NeMPI * X->Def.NeMPI;
      X->Phys.Sz        = 0.0;
      X->Phys.Sz2       = 0.0;
      /* The FullDiag phys output reports N as num_up + num_down; spinless
         particles are counted as up (Nup = Ncond, Ndown = 0 in readdef.c). */
      X->Phys.num_up    = X->Def.NeMPI;
      X->Phys.num_down  = 0.0;
    break;

  case SpinlessFermionGC:
      // Grand canonical: calculate particle number from wavefunction
      if (X->Def.iFlgSymmetryBasis == TRUE) {
          if (EvaluateSymmetrySpinlessGCMoments(X, v0) != 0) return -1;
      } else {
          expec_energy_flct_SpinlessFermionGC(X);
      }
    break;

  default:
    return -1;
  }

  StopTimer(nCalcFlct);       

#pragma omp parallel for default(none) private(i) shared(v1,v0) firstprivate(i_max)
  for(i = 1; i <= i_max; i++){
    v1[i]=v0[i];
    v0[i]=0.0;
  }

  int nCalcExpec;
  if(X->Def.iCalcType == Lanczos){
    nCalcExpec=4302;
  }
  else if (X->Def.iCalcType == TPQCalc){
    nCalcExpec=3202;
  }
  else{//For FullDiag
    nCalcExpec=5302;
  }
  StartTimer(nCalcExpec);
  int matvec_status = 0;
  if (X->Def.iCalcType == FullDiag && X->Def.iInputHam) {
    /* Raw FullDiag keeps the imported dense matrix on each rank.
       lapack_diag packs it at index 0; the observable vectors start at 1. */
#pragma omp parallel for default(none) shared(Ham, v0, v1) firstprivate(i_max)
    for (unsigned long row = 0; row < i_max; ++row) {
      double complex value = 0.0;
      for (unsigned long col = 0; col < i_max; ++col)
        value += Ham[row][col] * v1[col + 1];
      v0[row + 1] = value;
    }
  } else {
    matvec_status = mltply(X, v0, v1);
  }
  StopTimer(nCalcExpec);
  if (matvec_status != 0) return -1;
/* switch -> SpinGCBoost */

  dam_pr=0.0;
  dam_pr1=0.0;
  #pragma omp parallel for default(none) reduction(+:dam_pr, dam_pr1) private(j) shared(v0, v1)firstprivate(i_max) 
  for(j=1;j<=i_max;j++){
    dam_pr   += conj(v1[j])*v0[j]; // E   = <v1|H|v1>=<v1|v0>
    dam_pr1  += conj(v0[j])*v0[j]; // E^2 = <v1|H*H|v1>=<v0|v0>
    //v0[j]=v1[j]; v1-> orginal v0=H*v1
  }  
  dam_pr = SumMPI_dc(dam_pr);
  dam_pr1 = SumMPI_dc(dam_pr1);
  //fprintf(stdoutMPI, "Debug: ene=%lf, var=%lf\n", creal(dam_pr), creal(dam_pr1));
  
  X->Phys.energy = dam_pr;
  X->Phys.var    = dam_pr1;

  switch(X->Def.iCalcType) {
    case Lanczos:
      fprintf(stdoutMPI, "%s", cLogExpecEnergyEnd);
      TimeKeeper(X, cFileNameTimeKeep, cExpecEnd, "a");
      break;
    case TPQCalc:
    case TimeEvolution:
#ifdef _DEBUG
      fprintf(stdoutMPI, "%s", cLogExpecEnergyEnd);
      TimeKeeperWithStep(X, cFileNameTimeKeep, cTPQExpecEnd, "a", step_i);
#endif
      break;
    default:
      break;
  }

  return 0;
}

///
/// \brief Calculate expected values of energies and physical quantities for Hubbard GC model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int expec_energy_flct_HubbardGC(struct BindStruct *X) {
    long unsigned int j;
    double D, N, S;
    double tmp_D, tmp_D2;
    double tmp_N, tmp_N2;
    double tmp_Sz, tmp_Sz2;
    double tmp_v02;
    long unsigned int i_max;
    i_max=X->Check.idim_max;

    tmp_D        = 0.0;
    tmp_D2       = 0.0;
    tmp_N        = 0.0;
    tmp_N2       = 0.0;
    tmp_Sz       = 0.0;
    tmp_Sz2      = 0.0;

#pragma omp parallel for reduction(+:tmp_D,tmp_D2,tmp_N,tmp_N2,tmp_Sz,tmp_Sz2) default(none) shared(v0) \
  firstprivate(i_max, X) private(j, tmp_v02,D,N,S)
    for (j = 1; j <= i_max; j++) {
        tmp_v02 = conj(v0[j]) * v0[j];
        EnergyFlctCoeff_HubbardGC(X, (long int)j, &D, &N, &S);

        tmp_D += tmp_v02 * D;
        tmp_D2 += tmp_v02 * D * D;
        tmp_N += tmp_v02 * N;
        tmp_N2 += tmp_v02 * N * N;
        tmp_Sz += tmp_v02 * S;
        tmp_Sz2 += tmp_v02 * S * S;
    }
    tmp_D        = SumMPI_d(tmp_D);
    tmp_D2       = SumMPI_d(tmp_D2);
    tmp_N        = SumMPI_d(tmp_N);
    tmp_N2       = SumMPI_d(tmp_N2);
    tmp_Sz       = SumMPI_d(tmp_Sz);
    tmp_Sz2      = SumMPI_d(tmp_Sz2);

    X->Phys.doublon   = tmp_D;
    X->Phys.doublon2  = tmp_D2;
    X->Phys.num       = tmp_N;
    X->Phys.num2      = tmp_N2;
    X->Phys.Sz        = tmp_Sz*0.5;
    X->Phys.Sz2       = tmp_Sz2*0.25;
    X->Phys.num_up    = 0.5*(tmp_N+tmp_Sz);
    X->Phys.num_down  = 0.5*(tmp_N-tmp_Sz);

    return 0;
}

///
/// \brief Calculate expected values of energies and physical quantities for Hubbard model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int EvaluateHubbardMoments(struct BindStruct *X, const double complex *vec){
    long unsigned int j;
    double D,N,S;
    double tmp_D,tmp_D2;
    double tmp_N,tmp_N2;
    double tmp_Sz, tmp_Sz2;
    double tmp_v02;
    long unsigned int i_max;
    int use_symmetry_basis;
    int coefficient_error = 0;
    if (SumMPI_i(X == NULL || vec == NULL) != 0) return -1;
    i_max=X->Check.idim_max;

    use_symmetry_basis = X->Def.iFlgSymmetryBasis == TRUE;
    if (SumMPI_i(use_symmetry_basis == TRUE &&
        SymmetryBasisOwnedStorageReady(X->Sym, i_max) != TRUE) != 0) {
        return -1;
    }

    tmp_D        = 0.0;
    tmp_D2       = 0.0;
    tmp_N        = 0.0;
    tmp_N2       = 0.0;
    tmp_Sz       = 0.0;
    tmp_Sz2      = 0.0;

#pragma omp parallel for reduction(+:tmp_D,tmp_D2,tmp_N,tmp_N2,tmp_Sz,tmp_Sz2) reduction(|:coefficient_error) default(none) shared(vec) \
  firstprivate(i_max, X) \
  private(j, tmp_v02,D,N,S)
    for(j = 1; j <= i_max; j++) {
        if (!isfinite(creal(vec[j])) || !isfinite(cimag(vec[j]))) {
            coefficient_error = 1;
            continue;
        }
        tmp_v02 = creal(conj(vec[j]) * vec[j]);
        if (EnergyFlctCoeff_Hubbard(X, (long int)j, &D, &N, &S) != 0) {
            coefficient_error = 1;
            continue;
        }

        tmp_D += tmp_v02 * D;
        tmp_D2 += tmp_v02 * D * D;
        tmp_N += tmp_v02 * N;
        tmp_N2 += tmp_v02 * N * N;
        tmp_Sz += tmp_v02 * S;
        tmp_Sz2 += tmp_v02 * S * S;
        if (!isfinite(tmp_D) || !isfinite(tmp_D2) ||
            !isfinite(tmp_N) || !isfinite(tmp_N2) ||
            !isfinite(tmp_Sz) || !isfinite(tmp_Sz2)) coefficient_error = 1;
    }


    if (SumMPI_i(coefficient_error) != 0) return -1;
    tmp_D        = SumMPI_d(tmp_D);
    tmp_D2       = SumMPI_d(tmp_D2);
    tmp_N        = SumMPI_d(tmp_N);
    tmp_N2       = SumMPI_d(tmp_N2);
    tmp_Sz       = SumMPI_d(tmp_Sz);
    tmp_Sz2      = SumMPI_d(tmp_Sz2);

    coefficient_error = !isfinite(tmp_D) || !isfinite(tmp_D2) ||
                        !isfinite(tmp_N) || !isfinite(tmp_N2) ||
                        !isfinite(tmp_Sz) || !isfinite(tmp_Sz2);
    if (SumMPI_i(coefficient_error) != 0) return -1;

    X->Phys.doublon   = tmp_D;
    X->Phys.doublon2  = tmp_D2;
    X->Phys.num       = tmp_N;
    X->Phys.num2      = tmp_N2;
    X->Phys.Sz        = tmp_Sz*0.5;
    X->Phys.Sz2       = tmp_Sz2*0.25;
    X->Phys.num_up    = 0.5*(tmp_N+tmp_Sz);
    X->Phys.num_down  = 0.5*(tmp_N-tmp_Sz);
    return 0;
}

int expec_energy_flct_Hubbard(struct BindStruct *X){
    return EvaluateHubbardMoments(X, v0);
}

///
/// \brief Calculate expected values of energies and physical quantities for Half-SpinGC model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int expec_energy_flct_HalfSpinGC(struct BindStruct *X){
    long unsigned int j;
    double S,tmp_Sz, tmp_Sz2;
    double tmp_v02;
    long unsigned int i_max;
    i_max=X->Check.idim_max;

    if (X->Def.iFlgSymmetryBasis == TRUE)
        return EvaluateSymmetrySpinGCMoments(X, v0);

    // tentative doublon
    tmp_Sz       = 0.0;
    tmp_Sz2      = 0.0;

#pragma omp parallel for reduction(+:tmp_Sz,tmp_Sz2)default(none) shared(v0)   \
  firstprivate(i_max,X) private(j,S,tmp_v02)
    for(j = 1; j <= i_max; j++){
        tmp_v02  = conj(v0[j])*v0[j];
        EnergyFlctCoeff_HalfSpinGC(X, (long int)j, &S);

        tmp_Sz   += S*tmp_v02;
        tmp_Sz2  += S*S*tmp_v02;
    }
    tmp_Sz       = SumMPI_d(tmp_Sz);
    tmp_Sz2      = SumMPI_d(tmp_Sz2);

    X->Phys.doublon   = 0.0;
    X->Phys.doublon2  = 0.0;
    X->Phys.num       = X->Def.NsiteMPI;
    X->Phys.num2      = X->Def.NsiteMPI*X->Def.NsiteMPI;
    X->Phys.Sz        = tmp_Sz*0.5;
    X->Phys.Sz2       = tmp_Sz2*0.25;
    X->Phys.num_up    = 0.5*(X->Def.NsiteMPI+tmp_Sz);
    X->Phys.num_down  = 0.5*(X->Def.NsiteMPI-tmp_Sz);

    return 0;
}

///
/// \brief Calculate expected values of energies and physical quantities for General-SpinGC model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int expec_energy_flct_GeneralSpinGC(struct BindStruct *X){
    long unsigned int j;
    double S,tmp_Sz, tmp_Sz2;
    double tmp_v02;
    long unsigned int i_max;
    i_max=X->Check.idim_max;

    // tentative doublon
    tmp_Sz       = 0.0;
    tmp_Sz2      = 0.0;

    for(j = 1; j <= i_max; j++){
        tmp_v02  = conj(v0[j])*v0[j];
        EnergyFlctCoeff_GeneralSpinGC(X, (long int)j, &S);

        tmp_Sz   += S*tmp_v02;
        tmp_Sz2  += S*S*tmp_v02;
    }

    tmp_Sz       = SumMPI_d(tmp_Sz);
    tmp_Sz2      = SumMPI_d(tmp_Sz2);

    X->Phys.doublon   = 0.0;
    X->Phys.doublon2  = 0.0;
    X->Phys.num       = X->Def.NsiteMPI;
    X->Phys.num2      = X->Def.NsiteMPI*X->Def.NsiteMPI;
    X->Phys.Sz        = tmp_Sz*0.5;
    X->Phys.Sz2       = tmp_Sz2*0.25;
    X->Phys.num_up    = 0.5*(X->Def.NsiteMPI+tmp_Sz);
    X->Phys.num_down  = 0.5*(X->Def.NsiteMPI-tmp_Sz);

    return 0;
}

///
/// \brief Calculate expected values of energies and physical quantities for Half-Spin model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int expec_energy_flct_HalfSpin(struct BindStruct *X){
  long unsigned int j;
  long unsigned int isite1;
  long unsigned int is1_up_a,is1_up_b;

  long unsigned int ibit1;
  double Sz,tmp_Sz, tmp_Sz2;
  double tmp_v02;
  long unsigned int i_max, tmp_list_1;
  unsigned int l_ibit1,u_ibit1,i_32;
  i_max=X->Check.idim_max;

  i_32 = 0xFFFFFFFF; //2^32 - 1

  // tentative doublon
  tmp_Sz       = 0.0;
  tmp_Sz2      = 0.0;

//[s] for bit count
  is1_up_a = 0;
  is1_up_b = 0;
  for(isite1=1;isite1<=X->Def.NsiteMPI;isite1++){
    if(isite1 > X->Def.Nsite){
      is1_up_a += X->Def.Tpow[isite1 - 1];
    }else{
      is1_up_b += X->Def.Tpow[isite1 - 1];
    }
  }
//[e]
#pragma omp parallel for reduction(+:tmp_Sz,tmp_Sz2)default(none) shared(v0, list_1)   \
  firstprivate(i_max,X,myrank,i_32,is1_up_a,is1_up_b) private(j,Sz,ibit1,isite1,tmp_v02,u_ibit1,l_ibit1, tmp_list_1)
  for(j = 1; j <= i_max; j++){
    tmp_v02  = conj(v0[j])*v0[j];
    Sz       = 0.0;
    tmp_list_1 = list_1[j];

// isite1 > X->Def.Nsite
    ibit1   = (unsigned long int) myrank & is1_up_a;
    u_ibit1 = ibit1 >> 32;
    l_ibit1 = ibit1 & i_32;
    Sz      += pop(u_ibit1);
    Sz      += pop(l_ibit1);
// isite1 <= X->Def.Nsite
    ibit1   = (unsigned long int) tmp_list_1 &is1_up_b;
    u_ibit1 = ibit1 >> 32;
    l_ibit1 = ibit1 & i_32;
    Sz     += pop(u_ibit1);
    Sz     += pop(l_ibit1);
    Sz      = 2*Sz-X->Def.NsiteMPI;

    tmp_Sz   += Sz*tmp_v02;
    tmp_Sz2  += Sz*Sz*tmp_v02;
  }
  tmp_Sz       = SumMPI_d(tmp_Sz);
  tmp_Sz2      = SumMPI_d(tmp_Sz2);

  X->Phys.doublon   = 0.0;
  X->Phys.doublon2  = 0.0;
  X->Phys.num       = X->Def.NsiteMPI;
  X->Phys.num2      = X->Def.NsiteMPI*X->Def.NsiteMPI;
  X->Phys.Sz        = tmp_Sz*0.5;
  X->Phys.Sz2       = tmp_Sz2*0.25;
  X->Phys.num_up    = 0.5*(X->Def.NsiteMPI+tmp_Sz);
  X->Phys.num_down  = 0.5*(X->Def.NsiteMPI-tmp_Sz);

  return 0;
}

///
/// \brief Calculate expected values of energies and physical quantities for General-Spin model
/// \param X [in, out] X Struct to get information about file header names, dimension of hirbert space, calc type and output physical quantities.
/// \retval 0 normally finished.
/// \retval -1 abnormally finished.
int expec_energy_flct_GeneralSpin(struct BindStruct *X){
  long unsigned int j;
  long unsigned int isite1;

  double Sz,tmp_Sz, tmp_Sz2;
  double tmp_v02;
  long unsigned int i_max, tmp_list1;
  i_max=X->Check.idim_max;

  // tentative doublon
  tmp_Sz       = 0.0;
  tmp_Sz2      = 0.0;

#pragma omp parallel for reduction(+:tmp_Sz,tmp_Sz2)default(none) shared(v0, list_1)   \
  firstprivate(i_max,X,myrank) private(j,Sz,isite1,tmp_v02, tmp_list1)
  for(j = 1; j <= i_max; j++){
    tmp_v02  = conj(v0[j])*v0[j];
    Sz       = 0.0;
    tmp_list1 = list_1[j];
    for(isite1=1;isite1<=X->Def.NsiteMPI;isite1++){
      //prefactor 0.5 is added later.
      if(isite1 > X->Def.Nsite){
        Sz += GetLocal2Sz(isite1, myrank, X->Def.SiteToBit, X->Def.Tpow);
      }else{
        Sz += GetLocal2Sz(isite1, tmp_list1, X->Def.SiteToBit, X->Def.Tpow);
      }
    }
    tmp_Sz   += Sz*tmp_v02;
    tmp_Sz2  += Sz*Sz*tmp_v02;
  }

  tmp_Sz       = SumMPI_d(tmp_Sz);
  tmp_Sz2      = SumMPI_d(tmp_Sz2);

  X->Phys.doublon   = 0.0;
  X->Phys.doublon2  = 0.0;
  X->Phys.num       = X->Def.NsiteMPI;
  X->Phys.num2      = X->Def.NsiteMPI*X->Def.NsiteMPI;
  X->Phys.Sz        = tmp_Sz*0.5;
  X->Phys.Sz2       = tmp_Sz2*0.25;
  X->Phys.num_up    = 0.5*(X->Def.NsiteMPI+tmp_Sz);
  X->Phys.num_down  = 0.5*(X->Def.NsiteMPI-tmp_Sz);

  return 0;
}

///
/// \brief Calculate expected values of particle number for SpinlessFermionGC model
/// \param X [in, out] Struct to get information and output physical quantities.
/// \retval 0 normally finished.
int expec_energy_flct_SpinlessFermionGC(struct BindStruct *X) {
    long unsigned int j;
    long unsigned int isite1;
    long unsigned int is_a, is_b;
    int bit_n;
    long unsigned int ibit_n;
    double N, tmp_N, tmp_N2;
    double tmp_v02;
    long unsigned int i_max;
    unsigned int l_ibit1, u_ibit1, i_32;

    i_max = X->Check.idim_max;
    i_32 = 0xFFFFFFFF; //2^32 - 1

    tmp_N  = 0.0;
    tmp_N2 = 0.0;

    // Separate sites into inter-process (a) and intra-process (b)
    is_a = 0;
    is_b = 0;
    for (isite1 = 1; isite1 <= X->Def.NsiteMPI; isite1++) {
        if (isite1 > X->Def.Nsite) {
            is_a += X->Def.Tpow[isite1 - 1];  // Inter-process sites
        } else {
            is_b += X->Def.Tpow[isite1 - 1];  // Intra-process sites
        }
    }

#pragma omp parallel for reduction(+:tmp_N,tmp_N2) default(none) shared(v0) \
  firstprivate(i_max, X, myrank, is_a, is_b, i_32) \
  private(j, tmp_v02, N, bit_n, u_ibit1, l_ibit1, ibit_n)
    for (j = 1; j <= i_max; j++) {
        tmp_v02 = conj(v0[j]) * v0[j];
        bit_n = 0;

        // Count occupied inter-process sites (from myrank)
        ibit_n = (unsigned long int) myrank & is_a;
        u_ibit1 = ibit_n >> 32;
        l_ibit1 = ibit_n & i_32;
        bit_n += pop(u_ibit1);
        bit_n += pop(l_ibit1);

        // Count occupied intra-process sites (from j-1)
        ibit_n = (unsigned long int) (j - 1) & is_b;
        u_ibit1 = ibit_n >> 32;
        l_ibit1 = ibit_n & i_32;
        bit_n += pop(u_ibit1);
        bit_n += pop(l_ibit1);

        N = bit_n;
        tmp_N += tmp_v02 * N;
        tmp_N2 += tmp_v02 * N * N;
    }

    tmp_N  = SumMPI_d(tmp_N);
    tmp_N2 = SumMPI_d(tmp_N2);

    X->Phys.doublon  = 0.0;  // No double occupancy for spinless
    X->Phys.doublon2 = 0.0;
    X->Phys.num      = tmp_N;
    X->Phys.num2     = tmp_N2;
    X->Phys.Sz       = 0.0;  // No spin for spinless
    X->Phys.Sz2      = 0.0;
    X->Phys.num_up   = tmp_N;  // counted as up, as in the canonical case
    X->Phys.num_down = 0.0;

    return 0;
}

/* ================================================================= *
 *  Per-basis-state ("per-k") fluctuation coefficient helpers.
 *
 *  Each helper is the verbatim per-k body of the corresponding evaluator
 *  loop above, returning the RAW quantity that loop computed (D/N/S). The
 *  evaluator's accumulation and scaling lines are unchanged. The CSR trace
 *  collector calls the SAME helpers, so no algebra is duplicated.
 *
 *  k is the 1-based basis index (== the evaluator's loop counter j, and ==
 *  CSR row index + 1). The masks that the evaluators hoisted out of the loop
 *  are recomputed here per call so each helper is self-contained (the frozen
 *  signature carries only X and k); the numerical result is bit-identical.
 * ================================================================= */

int EnergyFlctCoeff_Hubbard(struct BindStruct *X, long int k,
                             double *D, double *N, double *S) {
    long unsigned int isite1;
    long unsigned int is1_up_a, is1_up_b, is1_down_a, is1_down_b;
    int bit_up, bit_down, bit_D;
    long unsigned int ibit_up, ibit_down, ibit_D, tmp_list_1;
    unsigned int l_ibit1, u_ibit1, i_32;
    int use_symmetry_basis;
    if (X == NULL || D == NULL || N == NULL || S == NULL ||
        k <= 0 || (unsigned long)k > X->Check.idim_max || X->Def.Tpow == NULL)
        return -1;
    use_symmetry_basis = X->Def.iFlgSymmetryBasis == TRUE;

    i_32 = (unsigned int)(pow(2,32)-1);

    is1_up_a = 0; is1_up_b = 0; is1_down_a = 0; is1_down_b = 0;
    for(isite1=1;isite1<=X->Def.NsiteMPI;isite1++){
        if(isite1 > X->Def.Nsite){
            is1_up_a   += X->Def.Tpow[2*isite1 - 2];
            is1_down_a += X->Def.Tpow[2*isite1 - 1];
        }else{
            is1_up_b   += X->Def.Tpow[2*isite1 - 2];
            is1_down_b += X->Def.Tpow[2*isite1 - 1];
        }
    }

    bit_up = 0;
    bit_down = 0;
    bit_D = 0;
    if (use_symmetry_basis == TRUE) {
        const struct SymmetryBasisVector *entry =
            SymmetryBasisLocalEntry(X->Sym, (unsigned long int)k);
        if (entry == NULL) return -1;
        tmp_list_1 = entry->rep_state;
    } else {
        if (list_1 == NULL) return -1;
        tmp_list_1 = list_1[k];
    }
// isite1 > X->Def.Nsite
    ibit_up = (unsigned long int) myrank & is1_up_a;
    u_ibit1 = ibit_up >> 32;
    l_ibit1 = ibit_up & i_32;
    bit_up += pop(u_ibit1);
    bit_up += pop(l_ibit1);

    ibit_down = (unsigned long int) myrank & is1_down_a;
    u_ibit1 = ibit_down >> 32;
    l_ibit1 = ibit_down & i_32;
    bit_down += pop(u_ibit1);
    bit_down += pop(l_ibit1);

    ibit_D = (ibit_up) & (ibit_down >> 1);
    u_ibit1 = ibit_D >> 32;
    l_ibit1 = ibit_D & i_32;
    bit_D += pop(u_ibit1);
    bit_D += pop(l_ibit1);

// isite1 <= X->Def.Nsite
    ibit_up = (unsigned long int) tmp_list_1 & is1_up_b;
    u_ibit1 = ibit_up >> 32;
    l_ibit1 = ibit_up & i_32;
    bit_up += pop(u_ibit1);
    bit_up += pop(l_ibit1);

    ibit_down = (unsigned long int) tmp_list_1 & is1_down_b;
    u_ibit1 = ibit_down >> 32;
    l_ibit1 = ibit_down & i_32;
    bit_down += pop(u_ibit1);
    bit_down += pop(l_ibit1);

    ibit_D = (ibit_up) & (ibit_down >> 1);
    u_ibit1 = ibit_D >> 32;
    l_ibit1 = ibit_D & i_32;
    bit_D += pop(u_ibit1);
    bit_D += pop(l_ibit1);

    *D = bit_D;
    *N = bit_up + bit_down;
    *S = bit_up - bit_down;
    return 0;
}

void EnergyFlctCoeff_HubbardGC(struct BindStruct *X, long int k,
                               double *D, double *N, double *S) {
    long unsigned int isite1;
    long unsigned int is1_up_a, is1_up_b, is1_down_a, is1_down_b;
    int bit_up, bit_down, bit_D;
    long unsigned int ibit_up, ibit_down, ibit_D;
    unsigned int l_ibit1, u_ibit1, i_32;

    i_32 = 0xFFFFFFFF; //2^32 - 1

    is1_up_a = 0; is1_up_b = 0; is1_down_a = 0; is1_down_b = 0;
    for (isite1 = 1; isite1 <= X->Def.NsiteMPI; isite1++) {
        if (isite1 > X->Def.Nsite) {
            is1_up_a += X->Def.Tpow[2 * isite1 - 2];
            is1_down_a += X->Def.Tpow[2 * isite1 - 1];
        } else {
            is1_up_b += X->Def.Tpow[2 * isite1 - 2];
            is1_down_b += X->Def.Tpow[2 * isite1 - 1];
        }
    }

    bit_up = 0;
    bit_down = 0;
    bit_D = 0;
// isite1 > X->Def.Nsite
    ibit_up = (unsigned long int) myrank & is1_up_a;
    u_ibit1 = ibit_up >> 32;
    l_ibit1 = ibit_up & i_32;
    bit_up += pop(u_ibit1);
    bit_up += pop(l_ibit1);

    ibit_down = (unsigned long int) myrank & is1_down_a;
    u_ibit1 = ibit_down >> 32;
    l_ibit1 = ibit_down & i_32;
    bit_down += pop(u_ibit1);
    bit_down += pop(l_ibit1);

    ibit_D = (ibit_up) & (ibit_down >> 1);
    u_ibit1 = ibit_D >> 32;
    l_ibit1 = ibit_D & i_32;
    bit_D += pop(u_ibit1);
    bit_D += pop(l_ibit1);

// isite1 <= X->Def.Nsite
    ibit_up = (unsigned long int) (k - 1) & is1_up_b;
    u_ibit1 = ibit_up >> 32;
    l_ibit1 = ibit_up & i_32;
    bit_up += pop(u_ibit1);
    bit_up += pop(l_ibit1);

    ibit_down = (unsigned long int) (k - 1) & is1_down_b;
    u_ibit1 = ibit_down >> 32;
    l_ibit1 = ibit_down & i_32;
    bit_down += pop(u_ibit1);
    bit_down += pop(l_ibit1);

    ibit_D = (ibit_up) & (ibit_down >> 1);
    u_ibit1 = ibit_D >> 32;
    l_ibit1 = ibit_D & i_32;
    bit_D += pop(u_ibit1);
    bit_D += pop(l_ibit1);

    *D = bit_D;
    *N = bit_up + bit_down;
    *S = bit_up - bit_down;
}

void EnergyFlctCoeff_HalfSpinGC(struct BindStruct *X, long int k, double *S) {
    long unsigned int isite1;
    long unsigned int is1_up_a, is1_up_b;
    long unsigned int ibit1;
    double Sz;
    unsigned int l_ibit1, u_ibit1, i_32;

    i_32 = 0xFFFFFFFF; //2^32 - 1

    is1_up_a = 0;
    is1_up_b = 0;
    for(isite1=1;isite1<=X->Def.NsiteMPI;isite1++){
        if(isite1 > X->Def.Nsite){
            is1_up_a += X->Def.Tpow[isite1 - 1];
        }else{
            is1_up_b += X->Def.Tpow[isite1 - 1];
        }
    }

    Sz       = 0.0;
// isite1 > X->Def.Nsite
    ibit1   = (unsigned long int) myrank & is1_up_a;
    u_ibit1 = ibit1 >> 32;
    l_ibit1 = ibit1 & i_32;
    Sz      += pop(u_ibit1);
    Sz      += pop(l_ibit1);
// isite1 <= X->Def.Nsite
    ibit1   = (unsigned long int) (k-1)&is1_up_b;
    u_ibit1 = ibit1 >> 32;
    l_ibit1 = ibit1 & i_32;
    Sz     += pop(u_ibit1);
    Sz     += pop(l_ibit1);
    Sz      = 2*Sz-X->Def.NsiteMPI;

    *S = Sz;
}

void EnergyFlctCoeff_GeneralSpinGC(struct BindStruct *X, long int k, double *S) {
    long unsigned int isite1;
    double Sz;

    Sz       = 0.0;
    for(isite1=1;isite1<=X->Def.NsiteMPI;isite1++){
        //prefactor 0.5 is added later.
        if(isite1 > X->Def.Nsite){
            Sz += GetLocal2Sz(isite1, myrank, X->Def.SiteToBit, X->Def.Tpow);
        }else{
            Sz += GetLocal2Sz(isite1, k-1, X->Def.SiteToBit, X->Def.Tpow);
        }
    }

    *S = Sz;
}
