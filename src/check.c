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

#include "bitcalc.h"
#include "sz.h"
#include "FileIO.h"
#include "common/setmemory.h"
#include "check.h"
#include "wrapperMPI.h"
#include "CheckMPI.h"
#include "symmetry_state_enumerator.h"

/**
 * @file   check.c
 *
 * @brief  Calculate Hilbert space dimension for each model
 *
 * Determines the size of the restricted Hilbert space based on:
 * - Model type (Hubbard, Spin, SpinlessFermion, Kondo, etc.)
 * - Ensemble (canonical vs grand canonical)
 * - Quantum number constraints (total Sz, particle number)
 *
 * Hilbert space dimensions:
 * - HubbardGC: 4^Nsite (all possible occupations)
 * - Hubbard: C(Nsite,Nup) * C(Nsite,Ndown) (fixed particle numbers)
 * - SpinGC: 2^Nsite (all spin configurations)
 * - Spin: C(Nsite, Nsite/2+Sz) (fixed total Sz)
 * - SpinlessFermionGC: 2^Nsite
 * - SpinlessFermion: C(Nsite, Ne)
 *
 * @version 0.1, 0.2
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */


/**
@brief Memory of the shifted block BiCG method (SpectrumBlock = 1) in GB, in addition to the
vectors of the one-by-one solve; 0 without the keyword.

With M operator sets, N_bra bra sets (0 without bras), N_l = N_bra with bras and M otherwise,
N_out = max(N_bra, 1) and N_z frequencies:
- 7 M + N_bra vectors of the Hilbert space: the kets, the four blocks of the iteration, the two
  blocks kept by the library, and the bras;
- N_z (3 M^2 + 2 N_l M + N_out M) complex numbers which do not depend on the dimension: in the
  library ulu, ulu_new and gmat (M, M, N_z) and dmat (N_l, M, N_z), in HPhi the projected
  solutions x (N_l, M, N_z) and the spectra of all the operator sets (N_out, M, N_z);
- 2 M N_z integers (the pivots upiv and upiv_new of the library).
All the numbers are counted as double (no integer product which could overflow).
*/
static double SpectrumBlockMemory(const struct BindStruct *X)
{
  double m, nbra, nl, nout, nz, bytes;
  if (X->Def.iSpectrumBlock != 1) return 0.0;
  m = (double)X->Def.iSpectrumNumOp;
  nbra = (X->Def.iSpectrumNumBra > 1) ? (double)X->Def.iSpectrumNumBra : 0.0;
  nl = (nbra > 0.0) ? nbra : m;
  nout = (nbra > 0.0) ? nbra : 1.0;
  nz = (double)X->Def.iNOmega;
  bytes = (7.0 * m + nbra) * (double)X->Check.idim_max * 16.0
        + nz * (3.0 * m * m + 2.0 * nl * m + nout * m) * 16.0
        + 2.0 * m * nz * (double)sizeof(int);
  return bytes / pow(10, 9);
}/*static double SpectrumBlockMemory*/

/**
 * @brief Calculate Hilbert space dimension and validate MPI decomposition
 *
 * This function:
 * 1. Calls CheckMPI() to determine site distribution across MPI ranks
 * 2. Computes total Hilbert space dimension (idim_max) using combinatorics
 * 3. Validates that dimension fits within available memory
 * 4. Sets X->Check.idim_max for later use
 *
 * MPI decomposition (via CheckMPI):
 * - Nsite: Number of local sites (determines local Hilbert space)
 * - NsiteMPI: Total sites including inter-process sites
 * - Sites with index > Nsite require MPI communication
 *
 * Combinatorial calculation:
 * Uses Pascal's triangle (comb[n][k] = C(n,k)) to efficiently compute
 * binomial coefficients for canonical ensemble dimensions.
 *
 * @param X Common data set containing model parameters [in,out]
 *          Sets X->Check.idim_max on success
 *
 * @return TRUE on success, FALSE on error, MPIFALSE on MPI setup failure
 *
 * @version 0.2 Added canonical ensemble support
 * @version 0.1
 *
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int check(struct BindStruct *X){
    
  FILE *fp;
  long unsigned int i,j,tmp_sdim;
  int NLocSpn,NCond,Nup,Ndown;
  long unsigned int u_tmp;
  long unsigned int tmp;
  long unsigned int Ns,comb_1,comb_2,comb_3,comb_sum, comb_up, comb_down;
  int u_loc;
  long int **comb;
  long unsigned int idimmax=0;
  long unsigned int idim=0;
  long unsigned int isite=0;
  int tmp_sz=0;
  int iMinup=0;
  if(X->Def.iCalcModel ==Spin ||X->Def.iCalcModel ==SpinGC )
  {
    X->Def.Ne=X->Def.Nup;
  }

  int iAllup=X->Def.Ne;

  if (X->Def.iFlgSymmetryBasis == TRUE) {
    X->Def.NsiteMPI = X->Def.Nsite;
    X->Def.Total2SzMPI = X->Def.Total2Sz;
  }
  else if(X->Def.iFlgScaLAPACK == 0) {
    /*
      Set Site number per MPI process
    */
    if (CheckMPI(X) != TRUE) {
      return MPIFALSE;
    }
  }
  else{
    X->Def.NsiteMPI = X->Def.Nsite;
    X->Def.Total2SzMPI = X->Def.Total2Sz;
  }

  Ns = X->Def.Nsite;

  comb = li_2d_allocate(Ns+1,Ns+1);

  //idim_max
  switch(X->Def.iCalcModel){
  case HubbardGC:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryFermionGCDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    //comb_sum = 2^(2*Ns)=4^Ns
    comb_sum = 1;
    for(i=0;i<2*X->Def.Nsite;i++){
      comb_sum= 2*comb_sum;     
    }
    break;
  case SpinGC:
  case SpinlessFermionGC:
    if (X->Def.iCalcModel == SpinlessFermionGC && X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryFermionGCDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    //comb_sum = 2^(Ns)
    comb_sum = 1;
    if(X->Def.iFlgGeneralSpin ==FALSE){
      for(i=0;i<X->Def.Nsite;i++){
        comb_sum= 2*comb_sum;
      }
    }
    else{
      for(i=0; i<X->Def.Nsite;i++){
        comb_sum=comb_sum*X->Def.SiteToBit[i];
      }
    }
    break;

  case Hubbard:
    comb_up= Binomial(Ns, X->Def.Nup, comb, Ns);
    comb_down= Binomial(Ns, X->Def.Ndown, comb, Ns);
    comb_sum=comb_up*comb_down;
    break;

  case HubbardNConserved:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryNConservedDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    comb_sum=0;
    if(X->Def.Ne > X->Def.Nsite){
      iMinup = X->Def.Ne-X->Def.Nsite;
      iAllup = X->Def.Nsite;
    }

    for(i=iMinup; i<= iAllup; i++){
      comb_up= Binomial(Ns, i, comb, Ns);
      comb_down= Binomial(Ns, X->Def.Ne-i, comb, Ns);
      comb_sum +=comb_up*comb_down;
    }
    //printf("Ns %ld iMinup %d iAllup %d Ne %d comb_sum %ld\n",Ns,iMinup,iAllup,X->Def.Ne,comb_sum);
    break;

  case tJ:
    if (X->Def.iFlgInvalidProc == TRUE
        || X->Def.Nup > (int)Ns || X->Def.Ndown > (int)Ns
        || X->Def.Nup + X->Def.Ndown > (int)Ns) {
      comb_sum = 0;
      break;
    }
    if (X->Def.Nup >= X->Def.Ndown) {
      comb_up   = Binomial(Ns, X->Def.Nup, comb, Ns);
      comb_down = Binomial(Ns-X->Def.Nup, X->Def.Ndown, comb, Ns);
    }
    else {
      comb_down = Binomial(Ns, X->Def.Ndown, comb, Ns);
      comb_up   = Binomial(Ns-X->Def.Ndown, X->Def.Nup, comb, Ns);
    }
    comb_sum = comb_up*comb_down;
    break;

  case tJNConserved:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryNConservedDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    if (X->Def.iFlgInvalidProc == TRUE
        || X->Def.Ne > (int)Ns) {
      comb_sum = 0;
      break;
    }
    comb_sum=0;
    if(X->Def.Ne > X->Def.Nsite){
      iMinup = X->Def.Ne-X->Def.Nsite;
      iAllup = X->Def.Nsite;
    }

    for(i=iMinup; i<= iAllup; i++){
      comb_up   = Binomial(Ns, i, comb, Ns);
      comb_down = Binomial(Ns-i, X->Def.Ne-i, comb, Ns);
      comb_sum += comb_up*comb_down;
    }
    //printf("Ns %ld iMinup %d iAllup %d Ne %d comb_sum %ld\n",Ns,iMinup,iAllup,X->Def.Ne,comb_sum);
    break;

  case tJGC:
    if (X->Def.iFlgInvalidProc == TRUE) {
      comb_sum = 0;
      break;
    }
    comb_sum = 1;
    for(i=0; i<X->Def.Nsite; i++){
      comb_sum = 3*comb_sum;
    }
    break;
    
  case Kondo:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryKondoDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    /* MPI subtraction can wrap an unsigned particle count on empty ranks.
       Reject these counts before converting to int or using a loop bound. */
    if (X->Def.Nup > Ns || X->Def.Ndown > Ns) {
      comb_sum = 0;
      break;
    }
    //idim_max
    // calculation of dimension
    // Nup      = u_loc+u_cond
    // Ndown    = d_loc+d_cond
    // NLocSpn  = u_loc+d_loc
    // Ncond    = Nsite-NLocSpn
    // idim_max = \sum_{u_loc=0}^{min(Nup,NLocSpn)}
    //              Binomial(NLocSpn,u_loc)
    //             *Binomial(NCond,Nup-u_loc)
    //             *Binomial(NCond,Ndown+u_loc-NLocSpn)
    //comb_1 = Binomial(NLocSpn,u_loc)
    //comb_2 = Binomial(NCond,Nup-u_loc)
    //comb_3 = Binomial(NCond,Ndown+u_loc-NLocSpn)
    Nup     = X->Def.Nup;
    Ndown   = X->Def.Ndown;
    NCond   = X->Def.Nsite-X->Def.NLocSpn;
    NLocSpn = X->Def.NLocSpn;
    comb_sum = 0;
    for(u_loc=0;u_loc<=Nup && u_loc<=NLocSpn;u_loc++){
      comb_1     = Binomial(NLocSpn,u_loc,comb,Ns);
      comb_2     = Binomial(NCond,Nup-u_loc,comb,Ns);
      comb_3     = Binomial(NCond,Ndown+u_loc-NLocSpn,comb,Ns);
      comb_sum  += comb_1*comb_2*comb_3;
    }
    break;
  case KondoNConserved:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryKondoDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    //idim_max
    // calculation of dimension
    // Nup      = u_loc+u_cond
    // Ndown    = d_loc+d_cond
    // NLocSpn  = u_loc+d_loc
    // Ncond    = Nsite-NLocSpn
    // idim_max = \sum_{u_loc=0}^{u_loc=Nup} 
    //              Binomial(NLocSpn,u_loc)
    //             *Binomial(NCond,Nup-u_loc)
    //             *Binomial(NCond,Ndown+u_loc-NLocSpn)
    //comb_1 = Binomial(NLocSpn,u_loc)
    //comb_2 = Binomial(NCond,Nup-u_loc)
    //comb_3 = Binomial(NCond,Ndown+u_loc-NLocSpn)
    NLocSpn  = X->Def.NLocSpn;
    NCond    = X->Def.Ne-NLocSpn;
    int NsCond   = X->Def.Nsite-NLocSpn;
    comb_1   = pow(2,NLocSpn);//Tpow is not defined
    comb_sum = 0;
    for(int tmp_Nup=0;tmp_Nup<=NCond;tmp_Nup++){
      comb_2     = Binomial(NsCond,tmp_Nup,comb,NsCond);
      comb_3     = Binomial(NsCond,NCond-tmp_Nup,comb,NsCond);
      comb_sum  += comb_1*comb_2*comb_3;
      //printf("tmp %ld %ld %ld\n",comb_sum,comb_2,comb_3);
    }
    //printf("Ne=%d NLocSpn=%d NsCond %d NCond=%d comb_1=%ld comb_2=%ld comb_3=%ld comb_sum=%ld\n",X->Def.Ne,NLocSpn,NsCond,NCond,comb_1,comb_2,comb_3,comb_sum);
    break;
 
  case KondoGC:
    if (X->Def.iFlgSymmetryBasis == TRUE) {
      unsigned long dimension;
      if (ComputeSymmetryKondoDimension(&X->Def, &dimension)) return FALSE;
      comb_sum = dimension;
      break;
    }
    comb_sum = 1;
    NCond   = X->Def.Nsite-X->Def.NLocSpn;
    NLocSpn = X->Def.NLocSpn;
    //4^Nc*2^Ns
    for(i=0;i<(2*NCond+NLocSpn);i++){
      comb_sum= 2*comb_sum;     
    }
    break;
  case Spin:
    if(X->Def.iFlgGeneralSpin ==FALSE){
      if(X->Def.Nup+X->Def.Ndown != X->Def.Nsite){
        fprintf(stderr, " 2Sz is incorrect.\n");
        return FALSE;
      }
      //comb_sum= Binomial(Ns, X->Def.Ne, comb, Ns);
      comb_sum= Binomial(Ns, X->Def.Nup, comb, Ns);
    }
    else{
      idimmax = 1;
      X->Def.Tpow[0]=idimmax;
      for(isite=0; isite<X->Def.Nsite;isite++){
        idimmax=idimmax*X->Def.SiteToBit[isite];
        X->Def.Tpow[isite+1]=idimmax;
      }
      comb_sum=0;
#pragma omp parallel for default(none) reduction(+:comb_sum) private(tmp_sz, isite) firstprivate(idimmax, X) 
      for(idim=0; idim<idimmax; idim++){
        tmp_sz=0;
        for(isite=0; isite<X->Def.Nsite;isite++){
          tmp_sz += GetLocal2Sz(isite+1,idim, X->Def.SiteToBit, X->Def.Tpow );          
        }
        if(tmp_sz == X->Def.Total2Sz){
          comb_sum +=1;
        }
      }
      
    }
    
    break;

  case SpinlessFermion:
    comb_sum = Binomial(Ns, X->Def.Ne, comb, Ns);
    break;

  default:
    fprintf(stderr, cErrNoModel, X->Def.iCalcModel);
    free_li_2d_allocate(comb);
    return FALSE;
  }

  //fprintf(stdoutMPI, "Debug: comb_sum= %ld \n",comb_sum);

  X->Check.idim_max = comb_sum;
  if (X->Def.iFlgSymmetryBasis == TRUE) {
    X->Check.idim_maxMPI = X->Check.idim_max;
  }
  switch(X->Def.iCalcType) {
    case Lanczos:
      switch (X->Def.iCalcModel) {
        case Hubbard:
        case HubbardNConserved:
        case Kondo:
        case KondoNConserved:
        case KondoGC:
        case tJ:
        case tJNConserved:
        case tJGC:
        case Spin:
        case SpinlessFermion:
          X->Check.max_mem = 5.5 * X->Check.idim_max * 8.0 / (pow(10, 9));
          break;
        case HubbardGC:
        case SpinGC:
        case SpinlessFermionGC:
          X->Check.max_mem = 4.5 * X->Check.idim_max * 8.0 / (pow(10, 9));
          break;
      }
      break;
    case CG:
      switch (X->Def.iCalcModel) {
        case Hubbard:
        case HubbardNConserved:
        case Kondo:
        case KondoNConserved:
        case KondoGC:
        case tJ:
        case tJNConserved:
        case tJGC:
        case Spin:
        case SpinlessFermion:
          X->Check.max_mem = (6 * X->Def.k_exct + 2
            + ((X->Def.NSingleExcitationOperatorBra > 0 || X->Def.NPairExcitationOperatorBra > 0) ? 1.0 : 0.0))
            * X->Check.idim_max * 16.0 / (pow(10, 9));
          X->Check.max_mem += SpectrumBlockMemory(X);
          break;
        case HubbardGC:
        case SpinGC:
        case SpinlessFermionGC:
          X->Check.max_mem = (6 * X->Def.k_exct + 1.5
            + ((X->Def.NSingleExcitationOperatorBra > 0 || X->Def.NPairExcitationOperatorBra > 0) ? 1.0 : 0.0))
            * X->Check.idim_max * 16.0 / (pow(10, 9));
          X->Check.max_mem += SpectrumBlockMemory(X);
          break;
      }
      break;
    case TPQCalc:
    case cTPQ:
      switch (X->Def.iCalcModel) {
        case Hubbard:
        case HubbardNConserved:
        case Kondo:
        case KondoNConserved:
        case KondoGC:
        case tJ:
        case tJNConserved:
        case tJGC:
        case Spin:
        case SpinlessFermion:
          if (X->Def.iFlgCalcSpec != CALCSPEC_NOT) {
            X->Check.max_mem = (2) * X->Check.idim_max * 16.0 / (pow(10, 9));
          } else {
            X->Check.max_mem = 4.5 * X->Check.idim_max * 16.0 / (pow(10, 9));
          }
          break;
        case HubbardGC:
        case SpinGC:
        case SpinlessFermionGC:
          if (X->Def.iFlgCalcSpec != CALCSPEC_NOT) {
            X->Check.max_mem = (2) * X->Check.idim_max * 16.0 / (pow(10, 9));
          } else {
            X->Check.max_mem = 3.5 * X->Check.idim_max * 16.0 / (pow(10, 9));
          }
          break;
      }
      break;
    case FullDiag:
      X->Check.max_mem = X->Check.idim_max * 8.0 * X->Check.idim_max * 8.0 / (pow(10, 9));
      break;
    case TimeEvolution:
      /* (TEKrylovDim > 0: the basis vectors of the Krylov subspace in addition) */
      /* (the number of the vectors as a double: (4 + 2 + 1) * idim_max, as
         before without them, and no integer product which could overflow) */
      X->Check.max_mem = (4 + 2 + 1) * X->Check.idim_max * 16.0 / (pow(10, 9));
      if (X->Def.iTEKrylovDim > 0)
        X->Check.max_mem = (4.0 + 2.0 + 1.0 + (double)X->Def.iTEKrylovDim)
                           * (double)X->Check.idim_max * 16.0 / (pow(10, 9));
      break;
    default:
      return FALSE;
      //break;
  }

  //fprintf(stdoutMPI, "  MAX DIMENSION idim_max=%ld \n",X->Check.idim_max);
  //fprintf(stdoutMPI, "  APPROXIMATE REQUIRED MEMORY  max_mem=%lf GB \n",X->Check.max_mem);
  unsigned long int li_dim_max=MaxMPI_li(X->Check.idim_max);
  fprintf(stdoutMPI, "  MAX DIMENSION idim_max=%ld \n",li_dim_max);
  double dmax_mem=MaxMPI_d(X->Check.max_mem);
  fprintf(stdoutMPI, "  APPROXIMATE REQUIRED MEMORY  max_mem=%lf GB \n",dmax_mem);
  if(childfopenMPI(cFileNameCheckMemory,"w", &fp)!=0){
    free_li_2d_allocate(comb);
    return FALSE;
  }
  fprintf(fp,"  MAX DIMENSION idim_max=%ld \n", li_dim_max);
  fprintf(fp,"  APPROXIMATE REQUIRED MEMORY  max_mem=%lf GB \n", dmax_mem);

  
  /*
  fprintf(fp,"  MAX DIMENSION idim_max=%ld \n",X->Check.idim_max);
  fprintf(fp,"  APPROXIMATE REQUIRED MEMORY  max_mem=%lf GB \n",X->Check.max_mem);
  */
  fclose(fp);

  //sdim 
  tmp=1;
  tmp_sdim=1;

  switch(X->Def.iCalcModel){
  case HubbardGC:
  case HubbardNConserved:
  case Hubbard:
  case Kondo:
  case KondoNConserved:
  case KondoGC:
  case tJ:
  case tJNConserved:
  case tJGC:
    while(tmp <= X->Def.Nsite){
      tmp_sdim=tmp_sdim*2;
      tmp+=1;
    }
    break;
  case Spin:
  case SpinGC:
  case SpinlessFermion:
  case SpinlessFermionGC:
    if(X->Def.iFlgGeneralSpin==FALSE){
      while(tmp <= X->Def.Nsite/2){
        tmp_sdim=tmp_sdim*2;
        tmp+=1;
      }
    }
    else{
      GetSplitBitForGeneralSpin(X->Def.Nsite, &tmp_sdim, X->Def.SiteToBit);
    }
    break;
  default:
    fprintf(stdoutMPI, cErrNoModel, X->Def.iCalcModel);
    free_li_2d_allocate(comb);
    return FALSE;
  }
  X->Check.sdim=tmp_sdim;
  
  if(childfopenMPI(cFileNameCheckSdim,"w", &fp)!=0){
    free_li_2d_allocate(comb);
    return FALSE;
  }

  switch(X->Def.iCalcModel){
  case HubbardGC:
  case KondoGC:
  case HubbardNConserved:
  case Hubbard:
  case Kondo:
  case KondoNConserved:
  case tJ:
  case tJNConserved:
  case tJGC:
    //fprintf(stdoutMPI, "sdim=%ld =2^%d\n",X->Check.sdim,X->Def.Nsite);
    fprintf(fp,"sdim=%ld =2^%d\n",X->Check.sdim,X->Def.Nsite);
    break;
  case Spin:
  case SpinGC:
  case SpinlessFermion:
  case SpinlessFermionGC:
    if(X->Def.iFlgGeneralSpin==FALSE){
      //fprintf(stdoutMPI, "sdim=%ld =2^%d\n",X->Check.sdim,X->Def.Nsite/2);
      fprintf(fp,"sdim=%ld =2^%d\n",X->Check.sdim,X->Def.Nsite/2);
    }
    break;
  default:
    break;
  }

  free_li_2d_allocate(comb);

  u_tmp=1;
  X->Def.Tpow[0]=u_tmp;
  switch(X->Def.iCalcModel){
  case HubbardGC:
  case KondoGC:
  case tJGC:
    for(i=1;i<=2*X->Def.Nsite;i++){
      u_tmp=u_tmp*2;
      X->Def.Tpow[i]=u_tmp;
      fprintf(fp,"%ld %ld \n",i,u_tmp);
    }
    break;
  case Hubbard:
  case HubbardNConserved:
  case Kondo:
  case KondoNConserved:
  case tJ:
  case tJNConserved:
    for(i=1;i<=2*X->Def.Nsite-1;i++){
      u_tmp=u_tmp*2;
      X->Def.Tpow[i]=u_tmp;
      fprintf(fp,"%ld %ld \n",i,u_tmp);
    }
    break;
 case SpinGC:
 case SpinlessFermionGC:
   if(X->Def.iFlgGeneralSpin==FALSE){
     for(i=1;i<=X->Def.Nsite;i++){
       u_tmp=u_tmp*2;
       X->Def.Tpow[i]=u_tmp;
       fprintf(fp,"%ld %ld \n",i,u_tmp);
     }
   }
   else{
     X->Def.Tpow[0]=u_tmp;
     fprintf(fp,"%d %ld \n", 0, u_tmp);
     for(i=1;i<X->Def.Nsite;i++){
       u_tmp=u_tmp*X->Def.SiteToBit[i-1];
       X->Def.Tpow[i]=u_tmp;
       fprintf(fp,"%ld %ld \n",i,u_tmp);
     }
   }
   break;
 case Spin:
 case SpinlessFermion:
   if(X->Def.iFlgGeneralSpin==FALSE){
     for(i=1;i<=X->Def.Nsite-1;i++){
       u_tmp=u_tmp*2;
       X->Def.Tpow[i]=u_tmp;
       fprintf(fp,"%ld %ld \n",i,u_tmp);
     }
   }
   else{
     for(i=0;i<X->Def.Nsite;i++){
       fprintf(fp,"%ld %ld \n",i,X->Def.Tpow[i]);
     }
   }     
    break;
  default:
    fprintf(stdoutMPI, cErrNoModel, X->Def.iCalcModel);
    free_li_2d_allocate(comb);
    return FALSE;
  }  
  fclose(fp);
  /*
    Print MPI-site information and Modify Tpow 
    in the inter process region.
  */
  if (X->Def.iFlgSymmetryBasis != TRUE) {
    CheckMPI_Summary(X);
  }
  
  return TRUE;
}    
