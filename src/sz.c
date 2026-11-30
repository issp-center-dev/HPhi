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

#include <bitcalc.h>
#include "common/setmemory.h"
#include "FileIO.h"
#include "sz.h"
#include "wrapperMPI.h"
#include "xsetmem.h"

/**
 * @file   sz.c
 *
 * @brief  Generate restricted Hilbert space for canonical ensembles
 *
 * This module constructs the mapping between restricted Hilbert space indices
 * (satisfying quantum number constraints like total Sz, particle number) and
 * full Hilbert space bit representations.
 *
 * Key data structures filled by sz():
 * - list_1[icnt]: Maps restricted index icnt -> full bit representation
 * - list_2_1, list_2_2: Inverse mapping via split-index scheme
 *
 * The split-index scheme enables O(1) lookup of restricted index from bit:
 *   icnt = list_2_1[bit & irght] + list_2_2[(bit >> half_shift) & mask]
 *
 * @version 0.2
 * @version 0.1
 *
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */

static void setup_tj_odd_split_guard(struct BindStruct *X)
{
    g_tj_odd_split_guard_enabled = 0;
    g_tj_odd_split_up_mask = 0;
    g_tj_odd_split_down_mask = 0;

    if (X->Def.iCalcModel != tJ &&
        X->Def.iCalcModel != tJNConserved &&
        X->Def.iCalcModel != tJGC) {
        return;
    }

    if (X->Def.Nsite % 2 == 0) {
        return;
    }

    {
        int split_site = X->Def.Nsite / 2;
        g_tj_odd_split_up_mask = X->Def.Tpow[2 * split_site];
        g_tj_odd_split_down_mask = X->Def.Tpow[2 * split_site + 1];
        g_tj_odd_split_guard_enabled = 1;
    }
}

static void calculate_jb_tJ_Hacker(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2);
static void calculate_jb_tJNConserved_Hacker(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2);


/**
 * @brief Generate restricted Hilbert space satisfying quantum number constraints
 *
 * Enumerates all bit patterns satisfying model-specific constraints:
 * - Hubbard: Fixed total particle number (Ne) and total Sz
 * - Spin: Fixed total Sz (canonical) or all states (grand canonical)
 * - SpinlessFermion: Fixed particle number
 *
 * The function fills three arrays that enable bidirectional mapping:
 *
 * Forward mapping (restricted -> full):
 *   list_1[icnt] = bit_representation
 *   where icnt is the 1-based restricted Hilbert space index
 *
 * Inverse mapping (full -> restricted) via split-index:
 *   For a given bit pattern, split into right and left halves:
 *     right_part = bit & irght
 *     left_part = (bit >> half_shift)
 *   Then: icnt = list_2_1[right_part] + list_2_2[left_part]
 *
 * Index convention:
 * - icnt is 1-based (icnt = 1, 2, ..., idim_max)
 * - list_1[0] is unused; valid entries start at list_1[1]
 *
 * @param X Struct containing model parameters and constraints [inout]
 * @param list_1_ Forward map: list_1[icnt] = full bit representation [out]
 * @param list_2_1_ Inverse map component for right bits [out]
 * @param list_2_2_ Inverse map component for left bits [out]
 *
 * @return 0 on success, -1 on error
 *
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int sz(
    struct BindStruct *X,
    long unsigned int *list_1_,
    long unsigned int *list_2_1_,
    long unsigned int *list_2_2_
){
    FILE *fp,*fp_err;
    char sdt[D_FileNameMax],sdt_err[D_FileNameMax];
    long unsigned int *HilbertNumToSz;
    long unsigned int i,icnt; 
    long unsigned int ib,jb,ib_start,ib_end, sdim_div, sdim_rest;
    
    long unsigned int j;
    long unsigned int div;
    long unsigned int num_up,num_down;
    long unsigned int irght,ilft,ihfbit;
    long unsigned int *jbthread;

    /*[s] for omp parall*/
    int mythread;
    unsigned int  all_up,all_down,tmp_res,num_threads;
    long unsigned int tmp_1,tmp_2,tmp_3;
    long int **comb, **comb2;
    /*[e] for omp parall*/

    /*[s] for Kondo*/
    unsigned int N_all_up, N_all_down;
    unsigned int all_loc;
    long unsigned int num_loc, div_down;
    unsigned int num_loc_up;
    int icheck_loc;
    int ihfSpinDown=0;
    /*[e] for Kondo*/
      
    long unsigned int i_max=0;
    double idim=0.0;
    long unsigned int div_up;

    /*[s] for general spin*/
    long int *list_2_1_Sz = NULL;
    long int *list_2_2_Sz = NULL;
    iBasisGeneration++; /* data derived from the previous basis is stale */
    if(X->Def.iFlgGeneralSpin==TRUE){
        list_2_1_Sz = li_1d_allocate(X->Check.sdim+2);
        list_2_2_Sz = li_1d_allocate((X->Def.Tpow[X->Def.Nsite-1]*X->Def.SiteToBit[X->Def.Nsite-1]/X->Check.sdim)+2);
        for(j=0; j<X->Check.sdim+2;j++){
            list_2_1_Sz[j]=0;
        }
        for(j=0; j< (X->Def.Tpow[X->Def.Nsite-1]*X->Def.SiteToBit[X->Def.Nsite-1]/X->Check.sdim)+2; j++){
            list_2_2_Sz[j]=0;
        }
    }
    /*[e] for general spin*/

    long unsigned int *list_jb;
    list_jb = lui_1d_allocate(X->Large.SizeOflistjb);
    for(i=0; i<X->Large.SizeOflistjb; i++){
        list_jb[i]=0;
    }

    /*hacker*/
    int hacker;
    long unsigned int tmp_i,tmp_j,tmp_pow,max_tmp_i;
    long unsigned int ia,ja;
    long unsigned int ibpatn=0;
    /*hacker*/

    int iSpnup, iMinup,iAllup;
    unsigned int N2 = 0;
    unsigned int N  = 0;
    fprintf(stdoutMPI, "%s", cProStartCalcSz);
    TimeKeeper(X, cFileNameSzTimeKeep, cInitalSz, "w");
    TimeKeeper(X, cFileNameTimeKeep, cInitalSz, "a");
    setup_tj_odd_split_guard(X);
    /* sz() entry guard: validate read_hacker (CalcHS) against the set */
    /* of values supported by each model before dispatching to the     */
    /* per-model enumeration routines. This keeps CalcHS validation    */
    /* consistent across all models and avoids both failure modes that */
    /* pre-date this PR:                                                */
    /*   - silent ignore (e.g. KondoGC / KondoNConserved / tJ* used to  */
    /*     accept any CalcHS value)                                     */
    /*   - stale-icnt opaque abort (e.g. Kondo with CalcHS=3 or -1 used */
    /*     to fall through with uninitialized icnt and surface as      */
    /*     "imax=1, idim_max=...")                                      */
    /*                                                                  */
    /* Supported CalcHS values:                                         */
    /*   Hubbard, HubbardNConserved:         0, 1, 2                    */
    /*   Spin (iFlgGeneralSpin == FALSE):   -1, 0, 1                    */
    /*   Everything else:                    0, 1                       */
    {
        int hs = X->Def.read_hacker;
        int valid_hs;
        if(X->Def.iCalcModel == Hubbard ||
           X->Def.iCalcModel == HubbardNConserved){
            valid_hs = (hs == 0 || hs == 1 || hs == 2);
        }else if(X->Def.iCalcModel == Spin &&
                 X->Def.iFlgGeneralSpin == FALSE){
            valid_hs = (hs == -1 || hs == 0 || hs == 1);
        }else{
            valid_hs = (hs == 0 || hs == 1);
        }
        if(!valid_hs){
            if(hs == 2){
                fprintf(stderr,
                        "Error: CalcHS=2 is only supported for Hubbard and HubbardNConserved models.\n");
            }else{
                fprintf(stderr,
                        "Error: CalcHS=%d in ModPara file is not a valid value for this model.\n",
                        hs);
            }
            return -1;
        }
    }
    if(X->Check.idim_max!=0){
        /*[s] calculating the maximum size of Hilbert dimensions*/
        switch(X->Def.iCalcModel){
            case HubbardGC:
            case HubbardNConserved:
            case Hubbard:
            case tJGC:
            case tJNConserved:
            case tJ:
                N2=2*X->Def.Nsite;
                idim = pow(2.0,N2);
                break;
            case KondoGC:
            case Kondo:
            case KondoNConserved:
                N2  = 2*X->Def.Nsite;
                N  =  X->Def.Nsite;
                idim = pow(2.0,N2);
                for(j=0;j<N;j++){
                    fprintf(stdoutMPI, cStateLocSpin,j,X->Def.LocSpn[j]);
                }
                break;
            case SpinGC:
            case Spin:
            case SpinlessFermion:
            case SpinlessFermionGC:
                N=X->Def.Nsite;
                if(X->Def.iFlgGeneralSpin==FALSE){
                    idim = pow(2.0, N);
                }else{
                    idim=1;
                    for(j=0; j<N; j++){
                        idim *= X->Def.SiteToBit[j];
                    }
                }
                break;
        }
        /*[e] calculating the maximum size of Hilbert dimensions*/

        comb  = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1); /*comb=Binomial coefficient */
        i_max = X->Check.idim_max; /*i_max, idim_max : Hilbert dimensions*/
    
        /*[s] calculating irght, ilht, ihfbit*/
        switch(X->Def.iCalcModel){
            case HubbardNConserved:
            case Hubbard:
            case tJGC:
            case tJNConserved:
            case tJ:
            case KondoGC:
            case Kondo:
            case KondoNConserved:
            case Spin:
            case SpinlessFermion:
            case SpinlessFermionGC:
                if(X->Def.iFlgGeneralSpin==FALSE){
                    if(GetSplitBitByModel(X->Def.Nsite, X->Def.iCalcModel, &irght, &ilft, &ihfbit)!=0){
                        exitMPI(-1);
                    }
                    X->Large.irght=irght;
                    X->Large.ilft=ilft;
                    X->Large.ihfbit=ihfbit;
                    //fprintf(stdoutMPI, "idim=%lf irght=%ld ilft=%ld ihfbit=%ld \n",idim,irght,ilft,ihfbit);
                }else{
                    ihfbit=X->Check.sdim;
                    //fprintf(stdoutMPI, "idim=%lf ihfbit=%ld \n",idim, ihfbit);
                }
                break;
            default:
                break;
        }
        /*[e] calculating irght, ilht, ihfbit*/
        
        icnt=1;
        jb=0;

        if(X->Def.READ==1){
            if(Read_sz(X, irght, ilft, ihfbit, &i_max)!=0){
                exitMPI(-1);
            }
        }else{ 
            sprintf(sdt, cFileNameSzTimeKeep, X->Def.CDataFileHead);
            #ifdef _OPENMP
                num_threads  = omp_get_max_threads();
            #else
                num_threads  = 1;
            #endif
            childfopenMPI(sdt,"a", &fp);
            fprintf(fp, "num_threads==%d\n",num_threads);
            fclose(fp);
          
            //*[s] omp parallel

            TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzStart, "a");
            TimeKeeper(X, cFileNameTimeKeep, cOMPSzStart, "a");
            switch(X->Def.iCalcModel){
                case HubbardGC:
                    icnt = X->Def.Tpow[2*X->Def.Nsite-1]*2+0;/*Tpow[2*X->Def.Nsit]=1*/
                    break;
                case SpinGC:
                case SpinlessFermionGC:
                    if(X->Def.iFlgGeneralSpin==FALSE){
                        icnt = X->Def.Tpow[X->Def.Nsite-1]*2+0;/*Tpow[X->Def.Nsit]=1*/
                    }else{
                        icnt = X->Def.Tpow[X->Def.Nsite-1]*X->Def.SiteToBit[X->Def.Nsite-1];
                    }
                    break;
                case Hubbard:
                    hacker = X->Def.read_hacker;
                    if(hacker==0){
                        calculate_jb_Hubbard(X,list_jb,ihfbit,N2);
                        TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                        TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");

                        icnt = 0;
                        for(ib=0;ib<X->Check.sdim;ib++){
                            icnt += omp_sz(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                        }
                        break;
                    }else if(hacker>=1){
                        calculate_jb_Hubbard_Hacker(X,list_jb,ihfbit,N2);
                        TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                        TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");

                        if(hacker==1){
                            icnt = 0;
                            #pragma omp parallel for default(none) \
                            reduction(+:icnt) private(ib) firstprivate(ihfbit, X) \
                            shared(list_1_, list_2_1_, list_2_2_, list_jb)
                            for(ib=0;ib<X->Check.sdim;ib++){
                                icnt += omp_sz_hacker(ib,ihfbit,X,list_1_, list_2_1_, list_2_2_, list_jb);
                            }
                        }else if(hacker==2){
                            icnt = sz_hacker_for_large_systems(ihfbit,X, list_1_, list_2_1_, list_2_2_,list_jb);
                        }else{
                            fprintf(stderr, "Error: CalcHS in ModPara file must be 0, 1, 2 for Hubbard model.");
                            return -1;
                        }
                        break;
                    }else{
                        fprintf(stderr, "Error: CalcHS in ModPara file must be 0, 1, 2 for Hubbard model.");
                        return -1;
                    }
                case HubbardNConserved:
                    hacker = X->Def.read_hacker;
                    if(hacker==0){
                        calculate_jb_HubbardNCoserved(X,list_jb,ihfbit,N2);
                        TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                        TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                        icnt = 0;
                        #pragma omp parallel for default(none) \
                        reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X) \
                        shared(list_1_, list_2_1_, list_2_2_, list_jb) 
                        for(ib=0;ib<X->Check.sdim;ib++){
                            icnt+=omp_sz(ib,ihfbit, X,list_1_, list_2_1_, list_2_2_, list_jb);
                        }
                        break;
                    }else if(hacker>=1){
                        calculate_jb_HubbardNCoserved_Hacker(X,list_jb,ihfbit,N2);
                        TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                        TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
            
                        if(hacker==1){
                            icnt = 0;
                            #pragma omp parallel for default(none) \
                            reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X) \
                            shared(list_1_, list_2_1_, list_2_2_, list_jb)
                            for(ib=0;ib<X->Check.sdim;ib++){
                                icnt+=omp_sz_hacker(ib,ihfbit, X,list_1_, list_2_1_, list_2_2_, list_jb);
                            }
                        }else if(hacker==2){
                            icnt = sz_hacker_for_large_systems(ihfbit,X, list_1_, list_2_1_, list_2_2_,list_jb);
                        }else{
                            fprintf(stderr, "Error: CalcHS in ModPara file must be 0, 1, 2 for HubbardNConserved model.");
                            return -1;
                        }
                        break;
                    }else{
                        fprintf(stderr, "Error: CalcHS in ModPara file must be 0, 1, 2 for Hubbard model.");
                        return -1;
                    }
                  case KondoGC:
                      /*[s] this part can not be simply parallelized*/
                      num_loc = count_localized_spins(X);
                      calculate_jb_KondoGC(X,num_loc,list_jb,ihfbit);
                      /*[e] this part can not be simply parallelized*/
                      icnt    = 0; 
                      #pragma omp parallel for default(none) \
                      reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X) \
                      shared(list_1_, list_2_1_, list_2_2_, list_jb)
                      for(ib=0;ib<X->Check.sdim;ib++){
                          icnt+=omp_sz_KondoGC(ib, ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                      }      
                      break;
                  case KondoNConserved:
                      calculate_jb_KondoNConserved(X, list_jb,ihfbit);
                      TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                      TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                      
                      icnt = 0;
                      #pragma omp parallel for default(none) \
                      reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X) \
                      shared(list_1_, list_2_1_, list_2_2_, list_jb)
                      for(ib=0;ib<X->Check.sdim;ib++){
                          icnt+=omp_sz_KondoNConserved(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                      }
                      //printf("AAA icnt=%ld\n",icnt);
                      break;
                  case Kondo:
                      calculate_jb_Kondo(X, list_jb,ihfbit);
                      TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                      TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
            
                      /* CalcHS=2 is rejected at the top of sz() by the */
                      /* common guard; here we validate the remaining    */
                      /* allowed values (0 and 1) explicitly so that     */
                      /* e.g. CalcHS=3 or CalcHS=-1 also produces a      */
                      /* clear error instead of falling through with a   */
                      /* stale icnt.                                     */
                      hacker = X->Def.read_hacker;
                      if(hacker==0){
                          icnt = 0;
                          #pragma omp parallel for default(none) \
                          reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X) \
                          shared(list_1_, list_2_1_, list_2_2_, list_jb)
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt+=omp_sz_Kondo(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else if(hacker==1){
                          icnt = 0;
                          #pragma omp parallel for default(none) \
                          reduction(+:icnt) private(ib) firstprivate(ihfbit, N2, X)\
                          shared(list_1_, list_2_1_, list_2_2_, list_jb)
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt+=omp_sz_Kondo_hacker(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else{
                          fprintf(stderr, "Error: CalcHS in ModPara file must be 0 or 1 for Kondo model.\n");
                          return -1;
                      }
                      break;
                  case tJ:
                      hacker = X->Def.read_hacker;
                      if(hacker==0){
                          calculate_jb_tJ(X,list_jb,ihfbit,N2);
                          TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                          TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                          icnt = 0;
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt += omp_sz_tJ(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else if(hacker==1){
                          calculate_jb_tJ_Hacker(X,list_jb,ihfbit,N2);
                          TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                          TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                          icnt = 0;
                          #pragma omp parallel for default(none) \
                          reduction(+:icnt) private(ib) firstprivate(ihfbit, X) \
                          shared(list_1_, list_2_1_, list_2_2_, list_jb)
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt += omp_sz_hacker(ib,ihfbit,X,list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else{
                          fprintf(stderr, "Error: CalcHS in ModPara file must be 0 or 1 for tJ model.\n");
                          return -1;
                      }
                      break;
                  case tJNConserved:
                      hacker = X->Def.read_hacker;
                      if(hacker==0){
                          calculate_jb_tJNConserved(X,list_jb,ihfbit,N2);
                          TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                          TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                          icnt = 0;
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt += omp_sz_tJ(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else if(hacker==1){
                          calculate_jb_tJNConserved_Hacker(X,list_jb,ihfbit,N2);
                          TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                          TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                          icnt = 0;
                          #pragma omp parallel for default(none) \
                          reduction(+:icnt) private(ib) firstprivate(ihfbit, X) \
                          shared(list_1_, list_2_1_, list_2_2_, list_jb)
                          for(ib=0;ib<X->Check.sdim;ib++){
                              icnt += omp_sz_hacker(ib,ihfbit,X,list_1_, list_2_1_, list_2_2_, list_jb);
                          }
                      }else{
                          fprintf(stderr, "Error: CalcHS in ModPara file must be 0 or 1 for tJNConserved model.\n");
                          return -1;
                      }
                      break;
                  case tJGC:
                      calculate_jb_tJGC(X,list_jb,ihfbit,N2);
                      TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                      TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                      icnt = 0;
                      for(ib=0;ib<X->Check.sdim;ib++){
                          icnt += omp_sz_tJ(ib,ihfbit, X, list_1_, list_2_1_, list_2_2_, list_jb);
                      }
                      break;
                  case Spin:
                  case SpinlessFermion:
                      if(X->Def.iFlgGeneralSpin==FALSE){
                          hacker = X->Def.read_hacker;
                          if(hacker        ==  -1){
                              icnt = calculate_jb_Spin_m1(X,list_jb,list_1_,list_2_1_,list_2_2_,ihfbit,irght,ilft,ibpatn, N);
                          }else if(hacker  ==  1){
                              calculate_jb_Spin_Hacker(X,list_jb,ihfbit,N);
                              TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                              TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");
                              icnt = 0;
                              #pragma omp parallel for default(none)\
                              reduction(+:icnt) private(ib) \
                              firstprivate(ihfbit, N, X, list_1_, list_2_1_, list_2_2_, list_jb)
                              for(ib=0;ib<X->Check.sdim;ib++){
                                  icnt+=omp_sz_spin_hacker(ib,ihfbit,N,X, list_1_, list_2_1_, list_2_2_, list_jb);
                              }
                          }else if(hacker  ==  0){
                              calculate_jb_Spin_Old(X,list_jb,ihfbit,N);
                              //#pragma omp barrier
                              TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                              TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");

                              icnt = 0;
                              #pragma omp parallel for default(none) reduction(+:icnt)\
                              private(ib) firstprivate(ihfbit, N, X)\
                              shared(list_1_, list_2_1_, list_2_2_, list_jb)
                              for(ib=0;ib<X->Check.sdim;ib++){
                                  icnt+=omp_sz_spin(ib,ihfbit,N,X,list_1_, list_2_1_, list_2_2_, list_jb);
                              }
                          }else{
                              fprintf(stderr, "Error: CalcHS in ModPara file must be -1 or 0 or 1 for Spin model.");
                              return -1;
                          }
                      }else{
                          long unsigned int ilftdim = (X->Def.Tpow[X->Def.Nsite-1]*X->Def.SiteToBit[X->Def.Nsite-1])/ihfbit;
                          calculate_jb_GeneralSpin(X,list_jb,list_2_1_Sz,list_2_2_Sz,ihfbit,ilftdim,N);
                          TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzMid, "a");
                          TimeKeeper(X, cFileNameTimeKeep, cOMPSzMid, "a");

                          icnt = 0;
                          #pragma omp parallel for default(none)\
                          reduction(+:icnt) private(ib) firstprivate(ilftdim, ihfbit,  X)\
                          shared(list_1_, list_2_1_, list_2_2_, list_2_1_Sz, list_2_2_Sz,list_jb)
                          for(ib=0;ib<ilftdim; ib++){
                              icnt+=omp_sz_GeneralSpin(ib,ihfbit,X, list_1_, list_2_1_, list_2_2_, list_2_1_Sz, list_2_2_Sz,list_jb);
                          }
                      }
                      break;
                  default:
                      exitMPI(-1);
              }    
              i_max=icnt;
              //printf("BBB i_max %ld icnt=%ld\n",i_max,icnt);
              //fprintf(stdoutMPI, "Debug: Xicnt=%ld \n",icnt);
              TimeKeeper(X, cFileNameSzTimeKeep, cOMPSzFinish, "a");
              TimeKeeper(X, cFileNameTimeKeep, cOMPSzFinish, "a");
          }
          /* NConserved -> Normal */
          // this part is move to the ene of sz.c so that this change is made even 
          // when idim_max=0
          /*
          if(X->Def.iFlgCalcSpec == CALCSPEC_NOT){
              if(X->Def.iCalcModel  == HubbardNConserved){
                  X->Def.iCalcModel =  Hubbard;
              }
              if(X->Def.iCalcModel  == KondoNConserved){
                  X->Def.iCalcModel  = Kondo;
              }
              if(X->Def.iCalcModel  == tJNConserved){
                  X->Def.iCalcModel  = tJ;
              }
          }
          */
          //Error message
          if(i_max!=X->Check.idim_max){
            //printf("DDD %d %lu %lu  \n",i_max, X->Check.idim_max);
            fprintf(stderr, "%s", cErrSz);
            fprintf(stderr, cErrSz_ShowDim, i_max, X->Check.idim_max);
            strcpy(sdt_err,cFileNameErrorSz);
            if(childfopenMPI(sdt_err,"a",&fp_err)!=0){
              exitMPI(-1);
            }
            fprintf(fp_err, "%s",cErrSz_OutFile);
            fclose(fp_err);
            exitMPI(-1);
          }
          free_li_2d_allocate(comb);
    }
    fprintf(stdoutMPI, "%s", cProEndCalcSz);
    free(list_jb);

    /* NConserved -> Normal */
    if(X->Def.iFlgCalcSpec == CALCSPEC_NOT){
        if(X->Def.iCalcModel  == HubbardNConserved){
            X->Def.iCalcModel =  Hubbard;
        }
        if(X->Def.iCalcModel  == KondoNConserved){
            X->Def.iCalcModel  = Kondo;
        }
        if(X->Def.iCalcModel  == tJNConserved){
            X->Def.iCalcModel  = tJ;
        }
    }

    if(X->Def.iFlgGeneralSpin==TRUE){
        free(list_2_1_Sz);
        free(list_2_2_Sz);
    }
    BarrierMPI();
    return 0;    
}

/** 
 * 
 * @file   sz.c
 * @brief  calculating binomial coefficients
 * 
 * @param[in] n      n for @f$_nC_k = \frac{n!}{(n-k)!k!}@f$
 * @param[in] k      k for @f$_nC_k = \frac{n!}{(n-k)!k!}@f$
 * @param[out] comb   binomial coefficients @f$_nC_k@f$
 * @param[in] Nsite  # of sites
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
long int Binomial(int n,int k,long int **comb,int Nsite){
  // nCk, Nsite=max(n)
  int tmp_i,tmp_j;

  if(n==0 && k==0){
      return 1;
  } else if(n<0 || k<0 || n<k){
      return 0;
  }
  
  for(tmp_i=0;tmp_i<=Nsite;tmp_i++){
      for(tmp_j=0;tmp_j<=Nsite;tmp_j++){
          comb[tmp_i][tmp_j] = 0;
      }
  }

  comb[0][0] = 1;
  comb[1][0] = 1;
  comb[1][1] = 1;
  for(tmp_i=2;tmp_i<=n;tmp_i++){
      for(tmp_j=0;tmp_j<=tmp_i;tmp_j++){
          if(tmp_j==0){
              comb[tmp_i][tmp_j] = 1;
          }else if(tmp_j==tmp_i){
              comb[tmp_i][tmp_j] = 1;
          }else{
              comb[tmp_i][tmp_j] = comb[tmp_i-1][tmp_j-1]+comb[tmp_i-1][tmp_j];
          }
      }
  }
  return comb[n][k];
}

/** 
 * @brief calculating restricted Hilbert space for the tJ systems
 * 
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_tJ(
                 long unsigned int ib,    //!<[in]
                 long unsigned int ihfbit, //!<[in]
                 struct BindStruct *X,     //!<[in]
                 long unsigned int *list_1_, //!<[out]
                 long unsigned int *list_2_1_,//!<[out]
                 long unsigned int *list_2_2_,//!<[out]
                 long unsigned int *list_jb_ //!<[in]
                 )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  long unsigned int num_up,num_down,num_doublon,num_doublon_total;
  long unsigned int tmp_num_up,tmp_num_down,tmp_num_doublon;
  long unsigned int split_site, split_down_ib, split_up_ia;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
    
  num_up      = 0;
  num_down    = 0;
  num_doublon = 0;
  for(j=0;j< X->Def.Nsite ;j++){
    div_up       = i & X->Def.Tpow[2*j];
    div_up       = div_up/X->Def.Tpow[2*j];
    div_down     = i & X->Def.Tpow[2*j+1];
    div_down     = div_down/X->Def.Tpow[2*j+1];
    num_up      += div_up;
    num_down    += div_down;
    num_doublon += div_up*div_down;
  }
  
  ja=1;
  tmp_num_up      = num_up;
  tmp_num_down    = num_down;
  tmp_num_doublon = num_doublon;
  split_site = X->Def.Nsite / 2;
  split_down_ib = 0;
  if (X->Def.Nsite % 2 == 1) {
    split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
  }

  if(X->Def.iCalcModel==tJ){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up      = tmp_num_up;
      num_down    = tmp_num_down;
      num_doublon = tmp_num_doublon;
      for(j=0;j<X->Def.Nsite;j++){
        div_up       = i & X->Def.Tpow[2*j];
        div_up       = div_up/X->Def.Tpow[2*j];
        div_down     = i & X->Def.Tpow[2*j+1];
        div_down     = div_down/X->Def.Tpow[2*j+1];
        num_up      += div_up;
        num_down    += div_down;
        num_doublon += div_up*div_down;
      }
      num_doublon_total = num_doublon;
      if (X->Def.Nsite % 2 == 1) {
        split_up_ia = (i & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
        num_doublon_total += split_up_ia * split_down_ib;
      }
      if(num_up == X->Def.Nup && num_down == X->Def.Ndown && num_doublon_total==0){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      } 
    }
  }else if(X->Def.iCalcModel==tJNConserved){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up      = tmp_num_up;
      num_down    = tmp_num_down;
      num_doublon = tmp_num_doublon;
      for(j=0;j<X->Def.Nsite;j++){
        div_up       = i & X->Def.Tpow[2*j];
        div_up       = div_up/X->Def.Tpow[2*j];
        div_down     = i & X->Def.Tpow[2*j+1];
        div_down     = div_down/X->Def.Tpow[2*j+1];
        num_up      += div_up;
        num_down    += div_down;
        num_doublon += div_up*div_down;
      }
      num_doublon_total = num_doublon;
      if (X->Def.Nsite % 2 == 1) {
        split_up_ia = (i & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
        num_doublon_total += split_up_ia * split_down_ib;
      }
      if( (num_up+num_down) == X->Def.Ne && num_doublon_total==0){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      } 
    }  
  }else if(X->Def.iCalcModel==tJGC){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up      = tmp_num_up;
      num_down    = tmp_num_down;
      num_doublon = tmp_num_doublon;
      for(j=0;j<X->Def.Nsite;j++){
        div_up       = i & X->Def.Tpow[2*j];
        div_up       = div_up/X->Def.Tpow[2*j];
        div_down     = i & X->Def.Tpow[2*j+1];
        div_down     = div_down/X->Def.Tpow[2*j+1];
        num_up      += div_up;
        num_down    += div_down;
        num_doublon += div_up*div_down;
      }
      num_doublon_total = num_doublon;
      if (X->Def.Nsite % 2 == 1) {
        split_up_ia = (i & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
        num_doublon_total += split_up_ia * split_down_ib;
      }
      if(num_doublon_total==0){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      } 
    }  
  }
  ja=ja-1;    
  return ja; 
}


/** 
 * @brief calculating restricted Hilbert space for Hubbard systems
 * 
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int omp_sz(
                 long unsigned int ib,    //!<[in]
                 long unsigned int ihfbit, //!<[in]
                 struct BindStruct *X,     //!<[in]
                 long unsigned int *list_1_, //!<[out]
                 long unsigned int *list_2_1_,//!<[out]
                 long unsigned int *list_2_2_,//!<[out]
                 long unsigned int *list_jb_ //!<[in]
                 )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  long unsigned int num_up,num_down;
  long unsigned int tmp_num_up,tmp_num_down;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
    
  num_up   = 0;
  num_down = 0;
  for(j=0;j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];
    num_up += div_up;
    num_down += div_down;
  }
  
  ja=1;
  tmp_num_up   = num_up;
  tmp_num_down = num_down;

  if(X->Def.iCalcModel==Hubbard){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up =  tmp_num_up;
      num_down =  tmp_num_down;
      
      for(j=0;j<X->Def.Nsite;j++){
        div_up    = i & X->Def.Tpow[2*j];
        div_up    = div_up/X->Def.Tpow[2*j];
        div_down  = i & X->Def.Tpow[2*j+1];
        div_down  = div_down/X->Def.Tpow[2*j+1];
        num_up += div_up;
        num_down += div_down;
      }
      if(num_up == X->Def.Nup && num_down == X->Def.Ndown){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      } 
    }
  }
  else if(X->Def.iCalcModel==HubbardNConserved){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up =  tmp_num_up;
      num_down =  tmp_num_down;
      
      for(j=0;j<X->Def.Nsite;j++){
        div_up    = i & X->Def.Tpow[2*j];
        div_up    = div_up/X->Def.Tpow[2*j];
        div_down  = i & X->Def.Tpow[2*j+1];
        div_down  = div_down/X->Def.Tpow[2*j+1];
        num_up += div_up;
        num_down += div_down;
      }
      if( (num_up+num_down) == X->Def.Ne){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      } 
    }  
  }
  ja=ja-1;    
  return ja; 
}
/** 
 * @brief efficient version of calculating restricted Hilbert space for Hubbard systems  using snoob
 * details of snoob is found in S.H. Warren, Hacker's delight(Bs Delight, second ed., Addison-Wesley, ISBN: 0321842685, 2012.
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_hacker(long unsigned int ib,
                        long unsigned int ihfbit,
                        struct BindStruct *X,
                        long unsigned int *list_1_,
                        long unsigned int *list_2_1_,
                        long unsigned int *list_2_2_,
                        long unsigned int *list_jb_
                        )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  long unsigned int num_up,num_down,num_doublon,num_doublon_total;
  long unsigned int tmp_num_up,tmp_num_down,tmp_num_doublon;
  long unsigned int split_site, split_down_ib, split_up_ia;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
    
  num_up      = 0;
  num_down    = 0;
  num_doublon = 0;
  for(j=0;j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];
    num_up      += div_up;
    num_down    += div_down;
    num_doublon += div_up*div_down;
  }
  
  ja              = 1;
  tmp_num_up      = num_up;
  tmp_num_down    = num_down;
  tmp_num_doublon = num_doublon;
  split_site = X->Def.Nsite / 2;
  split_down_ib = 0;
  if (X->Def.Nsite % 2 == 1) {
    split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
  }

  if(X->Def.iCalcModel==Hubbard){
    if(tmp_num_up <= X->Def.Nup && tmp_num_down <= X->Def.Ndown){ //do not exceed Nup and Ndown
      ia = X->Def.Tpow[X->Def.Nup+X->Def.Ndown-tmp_num_up-tmp_num_down]-1;
      if(ia < X->Check.sdim){
        num_up   =  tmp_num_up;
        num_down =  tmp_num_down;
        for(j=0;j<X->Def.Nsite;j++){
          div_up    = ia & X->Def.Tpow[2*j];
          div_up    = div_up/X->Def.Tpow[2*j];
          div_down  = ia & X->Def.Tpow[2*j+1];
          div_down  = div_down/X->Def.Tpow[2*j+1];
          num_up   += div_up;
          num_down += div_down;
        }
        if(num_up == X->Def.Nup && num_down == X->Def.Ndown){
          list_1_[ja+jb]=ia+ib*ihfbit;
          list_2_1_[ia]=ja+1;
          list_2_2_[ib]=jb+1;
          ja+=1;
        }
        if(ia!=0){
          ia = snoob(ia);
          while(ia < X->Check.sdim){
            num_up   =  tmp_num_up;
            num_down =  tmp_num_down;
            for(j=0;j<X->Def.Nsite;j++){
              div_up    = ia & X->Def.Tpow[2*j];
              div_up    = div_up/X->Def.Tpow[2*j];
              div_down  = ia & X->Def.Tpow[2*j+1];
              div_down  = div_down/X->Def.Tpow[2*j+1];
              num_up   += div_up;
              num_down += div_down;
            }
            if(num_up == X->Def.Nup && num_down == X->Def.Ndown){
              list_1_[ja+jb]=ia+ib*ihfbit;
              list_2_1_[ia]=ja+1;
              list_2_2_[ib]=jb+1;
              ja+=1;
            }
            ia = snoob(ia);
          }
        }
      }
    }
  }
  else if(X->Def.iCalcModel==HubbardNConserved){
    long unsigned int rem_electrons = X->Def.Ne-tmp_num_up-tmp_num_down;
    if(tmp_num_up+tmp_num_down <= X->Def.Ne &&
       rem_electrons <= X->Def.Nsite){ // remaining electrons must fit in the right half (max Nsite)
      ia = X->Def.Tpow[rem_electrons]-1;
      if(ia < X->Check.sdim){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
        if(ia!=0){
          ia = snoob(ia);
          while(ia < X->Check.sdim){
            list_1_[ja+jb]=ia+ib*ihfbit;
            list_2_1_[ia]=ja+1;
            list_2_2_[ib]=jb+1;
            ja+=1;
            ia = snoob(ia);
          }
        } 
      }  
    }
  }
  else if(X->Def.iCalcModel==tJ){
    if(tmp_num_up <= X->Def.Nup && tmp_num_down <= X->Def.Ndown){ //do not exceed Nup and Ndown
      ia = X->Def.Tpow[X->Def.Nup+X->Def.Ndown-tmp_num_up-tmp_num_down]-1;
      if(ia < X->Check.sdim){
        num_up      =  tmp_num_up;
        num_down    =  tmp_num_down;
        num_doublon =  tmp_num_doublon;
        for(j=0;j<X->Def.Nsite;j++){
          div_up       = ia & X->Def.Tpow[2*j];
          div_up       = div_up/X->Def.Tpow[2*j];
          div_down     = ia & X->Def.Tpow[2*j+1];
          div_down     = div_down/X->Def.Tpow[2*j+1];
          num_up      += div_up;
          num_down    += div_down;
          num_doublon += div_up*div_down;
        }
        num_doublon_total = num_doublon;
        if (X->Def.Nsite % 2 == 1) {
          split_up_ia = (ia & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
          num_doublon_total += split_up_ia * split_down_ib;
        }
        if(num_up == X->Def.Nup && num_down == X->Def.Ndown && num_doublon_total==0){
          list_1_[ja+jb]=ia+ib*ihfbit;
          list_2_1_[ia]=ja+1;
          list_2_2_[ib]=jb+1;
          ja+=1;
        }
        if(ia!=0){
          ia = snoob(ia);
          while(ia < X->Check.sdim){
            num_up      =  tmp_num_up;
            num_down    =  tmp_num_down;
            num_doublon =  tmp_num_doublon;
            for(j=0;j<X->Def.Nsite;j++){
              div_up    = ia & X->Def.Tpow[2*j];
              div_up    = div_up/X->Def.Tpow[2*j];
              div_down  = ia & X->Def.Tpow[2*j+1];
              div_down  = div_down/X->Def.Tpow[2*j+1];
              num_up   += div_up;
              num_down    += div_down;
              num_doublon += div_up*div_down;
            }
            num_doublon_total = num_doublon;
            if (X->Def.Nsite % 2 == 1) {
              split_up_ia = (ia & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
              num_doublon_total += split_up_ia * split_down_ib;
            }
            if(num_up == X->Def.Nup && num_down == X->Def.Ndown && num_doublon_total==0){
              list_1_[ja+jb]=ia+ib*ihfbit;
              list_2_1_[ia]=ja+1;
              list_2_2_[ib]=jb+1;
              ja+=1;
            }
            ia = snoob(ia);
          }
        }
      }
    }
  }
  else if(X->Def.iCalcModel==tJNConserved){
    if(tmp_num_up+tmp_num_down <= X->Def.Ne){
      ia = X->Def.Tpow[X->Def.Ne-tmp_num_up-tmp_num_down]-1;
      if(ia < X->Check.sdim){
        num_up      =  tmp_num_up;
        num_down    =  tmp_num_down;
        num_doublon =  tmp_num_doublon;
        for(j=0;j<X->Def.Nsite;j++){
          div_up       = ia & X->Def.Tpow[2*j];
          div_up       = div_up/X->Def.Tpow[2*j];
          div_down     = ia & X->Def.Tpow[2*j+1];
          div_down     = div_down/X->Def.Tpow[2*j+1];
          num_up      += div_up;
          num_down    += div_down;
          num_doublon += div_up*div_down;
        }
        num_doublon_total = num_doublon;
        if (X->Def.Nsite % 2 == 1) {
          split_up_ia = (ia & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
          num_doublon_total += split_up_ia * split_down_ib;
        }
        if(num_up+num_down == X->Def.Ne && num_doublon_total==0){
          list_1_[ja+jb]=ia+ib*ihfbit;
          list_2_1_[ia]=ja+1;
          list_2_2_[ib]=jb+1;
          ja+=1;
        }
        if(ia!=0){
          ia = snoob(ia);
          while(ia < X->Check.sdim){
            num_up   =  tmp_num_up;
            num_down =  tmp_num_down;
            num_doublon =  tmp_num_doublon;
            for(j=0;j<X->Def.Nsite;j++){
              div_up    = ia & X->Def.Tpow[2*j];
              div_up    = div_up/X->Def.Tpow[2*j];
              div_down  = ia & X->Def.Tpow[2*j+1];
              div_down  = div_down/X->Def.Tpow[2*j+1];
              num_up   += div_up;
              num_down += div_down;
              num_doublon += div_up*div_down;
            }
            num_doublon_total = num_doublon;
            if (X->Def.Nsite % 2 == 1) {
              split_up_ia = (ia & X->Def.Tpow[2*split_site]) / X->Def.Tpow[2*split_site];
              num_doublon_total += split_up_ia * split_down_ib;
            }
            if(num_up+num_down == X->Def.Ne && num_doublon_total==0){
              list_1_[ja+jb]=ia+ib*ihfbit;
              list_2_1_[ia]=ja+1;
              list_2_2_[ib]=jb+1;
              ja+=1;
            }
            ia = snoob(ia);
          }
        }
      }
    }
  }
  ja=ja-1;    
  return ja; 
}

/** 
 * @brief calculating restricted Hilbert space for KondoNConserved systems
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in]  list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_KondoNConserved(
    long unsigned int ib,        //[in]
    long unsigned int ihfbit,    //[in]
    struct BindStruct *X,        //[in]
    long unsigned int *list_1_,  //[out]
    long unsigned int *list_2_1_,//[out]
    long unsigned int *list_2_2_,//[out]
    long unsigned int *list_jb_  //[in]
)
{
    long unsigned int i,j; 
    long unsigned int ia,ja,jb;
    long unsigned int div_down, div_up;
    long unsigned int num_up,num_down;
    long unsigned int tmp_num_up,tmp_num_down;
    int icheck_loc;

  jb = list_jb_[ib];
  i  = ib*ihfbit;
  num_up     = 0;
  num_down   = 0;
  icheck_loc = 1;
  for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];

    if(X->Def.LocSpn[j] == ITINERANT){
      num_up   += div_up;        
      num_down += div_down;  
    }else{    
      num_up   += div_up;        
      num_down += div_down;
      if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
        icheck_loc= icheck_loc;
      }
      else{
        icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
      }
    }
  }

  ja=1;
  tmp_num_up   = num_up;
  tmp_num_down = num_down;
  if(icheck_loc ==1){
    for(ia=0;ia<X->Check.sdim;ia++){
      i        =  ia;
      num_up   =  tmp_num_up;
      num_down =  tmp_num_down;
      icheck_loc=1;
      for(j=0;j<(X->Def.Nsite+1)/2;j++){
        div_up    = i & X->Def.Tpow[2*j];
        div_up    = div_up/X->Def.Tpow[2*j];
        div_down  = i & X->Def.Tpow[2*j+1];
        div_down  = div_down/X->Def.Tpow[2*j+1];

        if(X->Def.LocSpn[j] ==  ITINERANT){
          num_up   += div_up;        
          num_down += div_down;  
        }else{    
          num_up   += div_up;        
          num_down += div_down;  
          if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
            icheck_loc= icheck_loc;
          }
          else{
            icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
          }
        }
      }
      
      if(icheck_loc == 1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT && X->Def.Nsite%2==1){
        div_up    = ia & X->Def.Tpow[X->Def.Nsite-1];
        div_up    = div_up/X->Def.Tpow[X->Def.Nsite-1];
        div_down  = (ib*ihfbit) & X->Def.Tpow[X->Def.Nsite];
        div_down  = div_down/X->Def.Tpow[X->Def.Nsite];
        icheck_loc= icheck_loc*(div_up^div_down);
      }
      
      if(num_up+num_down == X->Def.Ne && icheck_loc==1){
        list_1_[ja+jb]=ia+ib*ihfbit;
        /*
        list_2_1_[ia]=ja;
        list_2_2_[ib]=jb;
         */
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        //printf("DEBUG: rank=%d, list_1[%d]=%d, list_2_1_[%d]=%d, list_2_2_[%d]=%d\n", myrank, ja+jb, list_1_[ja+jb], ia, list_2_1[ia], ib, list_2_2[ib]);
        ja+=1;
      }
    }
  }
  //printf("XXX ib  %lu ja %lu\n",ib,ja);
  ja=ja-1;    
  return ja; 
}



/** 
 * @brief calculating restricted Hilbert space for Kondo systems
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_Kondo(
                       long unsigned int ib,        //[in]
                       long unsigned int ihfbit,    //[in]
                       struct BindStruct *X,        //[in]
                       long unsigned int *list_1_,  //[out]
                       long unsigned int *list_2_1_,//[out]
                       long unsigned int *list_2_2_,//[out]
                       long unsigned int *list_jb_  //[in]
                       )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  long unsigned int num_up,num_down;
  long unsigned int tmp_num_up,tmp_num_down;
  int icheck_loc;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
    
  num_up   = 0;
  num_down = 0;
  icheck_loc=1;
  for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];

    if(X->Def.LocSpn[j] == ITINERANT){
      num_up   += div_up;        
      num_down += div_down;  
    }else{    
      num_up   += div_up;        
      num_down += div_down;
      if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
        icheck_loc= icheck_loc;
      }
      else{
        icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
      }
    }
  }
  
  ja=1;
  tmp_num_up   = num_up;
  tmp_num_down = num_down;
  if(icheck_loc ==1){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      num_up =  tmp_num_up;
      num_down =  tmp_num_down;
      icheck_loc=1;
      for(j=0;j<(X->Def.Nsite+1)/2;j++){
        div_up    = i & X->Def.Tpow[2*j];
        div_up    = div_up/X->Def.Tpow[2*j];
        div_down  = i & X->Def.Tpow[2*j+1];
        div_down  = div_down/X->Def.Tpow[2*j+1];

        if(X->Def.LocSpn[j] ==  ITINERANT){
          num_up   += div_up;        
          num_down += div_down;  
        }else{    
          num_up   += div_up;        
          num_down += div_down;  
          if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
            icheck_loc= icheck_loc;
          }
          else{
            icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
          }
        }
      }
      
      if(icheck_loc == 1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT && X->Def.Nsite%2==1){
        div_up    = ia & X->Def.Tpow[X->Def.Nsite-1];
        div_up    = div_up/X->Def.Tpow[X->Def.Nsite-1];
        div_down  = (ib*ihfbit) & X->Def.Tpow[X->Def.Nsite];
        div_down  = div_down/X->Def.Tpow[X->Def.Nsite];
        icheck_loc= icheck_loc*(div_up^div_down);
      }
      
      if(num_up == X->Def.Nup && num_down == X->Def.Ndown && icheck_loc==1){
        list_1_[ja+jb]=ia+ib*ihfbit;
        /*
        list_2_1_[ia]=ja;
        list_2_2_[ib]=jb;
         */
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        //printf("DEBUG: rank=%d, list_1[%d]=%d, list_2_1_[%d]=%d, list_2_2_[%d]=%d\n", myrank, ja+jb, list_1_[ja+jb], ia, list_2_1[ia], ib, list_2_2[ib]);
        ja+=1;
      }
    }
  }
  ja=ja-1;    
  return ja; 
}
/** 
 * @brief calculating restricted Hilbert space for Kondo-GC systems
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_Kondo_hacker(
                       long unsigned int ib,
                       long unsigned int ihfbit,
                       struct BindStruct *X,
                       long unsigned int *list_1_,
                       long unsigned int *list_2_1_,
                       long unsigned int *list_2_2_,
                       long unsigned int *list_jb_
                       )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  long unsigned int num_up,num_down;
  long unsigned int tmp_num_up,tmp_num_down;
  int icheck_loc;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
    
  num_up   = 0;
  num_down = 0;
  icheck_loc=1;
  for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];

    if(X->Def.LocSpn[j] == ITINERANT){
      num_up   += div_up;        
      num_down += div_down;  
    }else{    
      num_up   += div_up;        
      num_down += div_down;
      if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
        icheck_loc= icheck_loc;
      }
      else{
        icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubly occupied site
      }
    }
  }
//[s] get ja  
  ja           = 1;
  tmp_num_up   = num_up;
  tmp_num_down = num_down;
  // Reject impossible upper halves before subtracting unsigned occupations.
  if(icheck_loc == 1 && tmp_num_up <= X->Def.Nup &&
     tmp_num_down <= X->Def.Ndown){
    const long unsigned int remaining =
      (X->Def.Nup - tmp_num_up) + (X->Def.Ndown - tmp_num_down);
    // Each half contains Nsite bits, including a split site for odd Nsite.
    if(remaining > (long unsigned int)X->Def.Nsite) return 0;
    ia = X->Def.Tpow[remaining]-1;
    while(ia < X->Check.sdim){
        //[s] proceed ja
        i        = ia;
        num_up   =  tmp_num_up;
        num_down =  tmp_num_down;
        icheck_loc=1;
        for(j=0;j<(X->Def.Nsite+1)/2;j++){
          div_up    = i & X->Def.Tpow[2*j];
          div_up    = div_up/X->Def.Tpow[2*j];
          div_down  = i & X->Def.Tpow[2*j+1];
          div_down  = div_down/X->Def.Tpow[2*j+1];

          if(X->Def.LocSpn[j] ==  ITINERANT){
            num_up   += div_up;        
            num_down += div_down;  
          }else{    
            num_up   += div_up;        
            num_down += div_down;  
            if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
              icheck_loc= icheck_loc;
            }
            else{
              icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
            }
          }
        }
        
        if(icheck_loc == 1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT && X->Def.Nsite%2==1){
          div_up    = ia & X->Def.Tpow[X->Def.Nsite-1];
          div_up    = div_up/X->Def.Tpow[X->Def.Nsite-1];
          div_down  = (ib*ihfbit) & X->Def.Tpow[X->Def.Nsite];
          div_down  = div_down/X->Def.Tpow[X->Def.Nsite];
          icheck_loc= icheck_loc*(div_up^div_down);
        }
        
        if(num_up == X->Def.Nup && num_down == X->Def.Ndown && icheck_loc==1){
          //printf("ia=%ud ja=%ud \n",ia,ja);
          list_1_[ja+jb]=ia+ib*ihfbit;
          list_2_1_[ia]=ja+1;
          list_2_2_[ib]=jb+1;
          ja+=1;
        }
        // The vacuum is a candidate once; snoob(0) would divide by zero.
        if(ia == 0) break;
        ia = snoob(ia);
        //[e] proceed ja
    }
  }
//[e] get ja
  ja=ja-1;    
  return ja; 
}


/** 
 * 
 * 
 * @param ib 
 * @param ihfbit 
 * @param N2 
 * @param X 
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int omp_sz_KondoGC(
                         long unsigned int ib,  //!<[in]
                         long unsigned int ihfbit,//!<[in]
                         struct BindStruct *X,    //!<[in]
                         long unsigned int *list_1_, //!<[out]
                         long unsigned int *list_2_1_,//!<[out]
                         long unsigned int *list_2_2_,//!<[out]
                         long unsigned int *list_jb_//!<[in]
                         )
{
  long unsigned int i,j; 
  long unsigned int ia,ja,jb;
  long unsigned int div_down, div_up;
  int icheck_loc;
    
  jb = list_jb_[ib];
  i  = ib*ihfbit;
  icheck_loc=1;
  for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
    div_up    = i & X->Def.Tpow[2*j];
    div_up    = div_up/X->Def.Tpow[2*j];
    div_down  = i & X->Def.Tpow[2*j+1];
    div_down  = div_down/X->Def.Tpow[2*j+1];
    if(X->Def.LocSpn[j] !=  ITINERANT){
      if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
        icheck_loc= icheck_loc;
      }
      else{
        icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
      }
    }
  }

  ja=1;
  if(icheck_loc ==1){
    for(ia=0;ia<X->Check.sdim;ia++){
      i=ia;
      icheck_loc =1;
      for(j=0;j<(X->Def.Nsite+1)/2;j++){
        div_up    = i & X->Def.Tpow[2*j];
        div_up    = div_up/X->Def.Tpow[2*j];
        div_down  = i & X->Def.Tpow[2*j+1];
        div_down  = div_down/X->Def.Tpow[2*j+1];
        if(X->Def.LocSpn[j] !=  ITINERANT){
          if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
            icheck_loc= icheck_loc;
          }
          else{
            icheck_loc   = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
          }
        }
      }

      if(icheck_loc == 1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT && X->Def.Nsite%2==1){
        div_up    = ia & X->Def.Tpow[X->Def.Nsite-1];
        div_up    = div_up/X->Def.Tpow[X->Def.Nsite-1];
        div_down  = (ib*ihfbit) & X->Def.Tpow[X->Def.Nsite];
        div_down  = div_down/X->Def.Tpow[X->Def.Nsite];
        icheck_loc= icheck_loc*(div_up^div_down);
      }
      
      if(icheck_loc==1){
        list_1_[ja+jb]=ia+ib*ihfbit;
        list_2_1_[ia]=ja+1;
        list_2_2_[ib]=jb+1;
        ja+=1;
      }
    }
  }
  ja=ja-1;
    
  return ja; 
}

/** 
 * @brief calculating restricted Hilbert space for spin-1/2 systems
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X          
 * @param[in] N ???
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia)
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_spin(
                      long unsigned int ib, 
                      long unsigned int ihfbit,
                      unsigned int N,
                      struct BindStruct *X,
                      long unsigned int *list_1_,
                      long unsigned int *list_2_1_,
                      long unsigned int *list_2_2_,
                      long unsigned int *list_jb_
                      )
{
  long unsigned int i,j,div; 
  long unsigned int ia,ja,jb;
  long unsigned int num_up;
  unsigned int tmp_num_up;
  
  jb = list_jb_[ib];
  i  = ib*ihfbit;
  num_up=0;
  for(j=0;j<N;j++){
    div=i & X->Def.Tpow[j];
    div=div/X->Def.Tpow[j];
    num_up+=div;
  }
  ja=1;
  tmp_num_up   = num_up;
  
  for(ia=0;ia<ihfbit;ia++){
    i=ia;
    num_up =  tmp_num_up;
    for(j=0;j<N;j++){
      div=i & X->Def.Tpow[j];
      div=div/X->Def.Tpow[j];
      num_up+=div;
    }

    if(num_up == X->Def.Ne){
      list_1_[ja+jb]=ia+ib*ihfbit;
      list_2_1_[ia]=ja+1;
      list_2_2_[ib]=jb+1;
      ja+=1;
    } 
  }
  ja=ja-1;
  return ja; 
}


/** 
 * @brief efficient version of calculating restricted Hilbert space for spin-1/2 systems 
 * details of snoob is found in S.H. Warren, Hacker's delight(Bs Delight, second ed., Addison-Wesley, ISBN: 0321842685, 2012.
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X          
 * @param[in] N ???
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia)
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_spin_hacker(
                             long unsigned int ib, 
                             long unsigned int ihfbit,
                             unsigned int N,
                             struct BindStruct *X,
                             long unsigned int *list_1_,
                             long unsigned int *list_2_1_,
                             long unsigned int *list_2_2_,
                             long unsigned int *list_jb_
                             )
{
  long unsigned int i,j,div; 
  long unsigned int ia,ja,jb;
  long unsigned int num_up;
  unsigned int tmp_num_up;
  
  jb = list_jb_[ib];
  i  = ib*ihfbit;
  num_up=0;
  for(j=0;j<N;j++){
    div=i & X->Def.Tpow[j];
    div=div/X->Def.Tpow[j];
    num_up+=div;
  }
  ja=1;
  tmp_num_up   = num_up;
  
  // using hacker's delight
  if(tmp_num_up<=X->Def.Ne && (X->Def.Ne-tmp_num_up)<= X->Def.Nsite-1){ // do not exceed Ne
    ia = X->Def.Tpow[X->Def.Ne-tmp_num_up]-1;
    if(ia<ihfbit ){          // do not exceed Ne
      list_1_[ja+jb] = ia+ib*ihfbit;
      list_2_1_[ia]  = ja+1;
      list_2_2_[ib]  = jb+1;
      ja           += 1;

      if(ia!=0){
        ia = snoob(ia);
        while(ia < ihfbit){
          //fprintf(stdoutMPI, " X: ia= %ld ia=%ld \n", ia,ia);
          list_1_[ja+jb]    = ia+ib*ihfbit;
          list_2_1_[ia]     = ja+1;
          list_2_2_[ib]     = jb+1;
          ja+=1;
          ia = snoob(ia);
        }
      }
    }
  }
  ja=ja-1;
  return ja; 
}

/** 
 * @brief calculating restricted Hilbert space for general spin systems (S>1/2)
 *
 * @param[in] ib   upper half bit of i    
 * @param[in] ihfbit 2^(Ns/2) 
 * @param[in] X          
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia) 
 * @param[out] list_2_1_  list_2_1_[ib] = jb  
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[out] list_2_1_Sz_  
 * @param[out] list_2_2_Sz_  
 * @param[in] list_jb_   list_jb_[ib]  = jb  
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 */
int omp_sz_GeneralSpin(
                             long unsigned int ib, 
                             long unsigned int ihfbit,
                             struct BindStruct *X,
                             long unsigned int *list_1_,
                             long unsigned int *list_2_1_,
                             long unsigned int *list_2_2_,
                             long int *list_2_1_Sz_,
                             long int *list_2_2_Sz_,
                             long unsigned int *list_jb_
                             )
{
  long unsigned int ia,ja,jb;  
  int list_2_2_Sz_ib=0;
  int tmp_2Sz=0;
  jb = list_jb_[ib];
  list_2_2_Sz_ib =list_2_2_Sz_[ib];
  ja=1;
  for(ia=0;ia<ihfbit;ia++){
    tmp_2Sz=list_2_1_Sz_[ia]+list_2_2_Sz_ib;
    if(tmp_2Sz == X->Def.Total2Sz){
      list_1_[ja+jb]=ia+ib*ihfbit;
      list_2_1_[ia]=ja+1;
      list_2_2_[ib]=jb+1;
      ja+=1;
    } 
  }
  ja=ja-1;
  return ja; 
}

/** 
 * @brief reading the list of the restricted Hilbert space
 * 
 * @param[in] X 
 * @param[in] irght 
 * @param[in] ilft 
 * @param[in] ihfbit 
 * @param[in] i_max 
 * 
 * @return 
 * @author Takahiro Misawa (The University of Tokyo)
 * @author Kazuyoshi Yoshimi (The University of Tokyo)
 */
int Read_sz
(
 struct BindStruct *X,
 const long unsigned int irght,
 const long unsigned int ilft,
 const long unsigned int ihfbit,
 long unsigned int *i_max
 )
{
  FILE *fp,*fp_err;
  char sdt[D_FileNameMax];
  char buf[D_FileNameMax];
    
  long unsigned int icnt=0; 
  long unsigned int ia,ib;
  long unsigned int ja=0;
  long unsigned int jb=0;
  long unsigned int ibpatn=0;
  long unsigned int dam; 

  TimeKeeper(X,cFileNameSzTimeKeep,cReadSzStart, "a");
  TimeKeeper(X,cFileNameTimeKeep,cReadSzStart, "a");

  switch(X->Def.iCalcModel){
  case Hubbard:
  case HubbardGC:
  case Spin:
  case SpinGC:
  case SpinlessFermion:
  case SpinlessFermionGC:
    sprintf(sdt,cFileNameListModel, X->Def.Nsite, X->Def.Nup, X->Def.Ndown);
    break;
  case Kondo:
    sprintf(sdt,"ListForKondo_Ns%d_Ncond%d.dat",X->Def.Nsite,X->Def.Ne);
    break;
  case KondoNConserved:
    sprintf(sdt,"ListForKondo_Ns%d_Ncond%d.dat",X->Def.Nsite,X->Def.Ne);
    break;
  }
  if(childfopenMPI(sdt,"r", &fp)!=0){
    exitMPI(-1);
  }  

  if(fp == NULL){
    if(childfopenMPI(cFileNameErrorSz,"a",&fp_err)!=0){
      exitMPI(-1);
    }
    fprintf(fp_err, "%s", cErrSz_NoFile);
    fprintf(stderr, "%s", cErrSz_NoFile);
    fprintf(fp_err, cErrSz_NoFile_Show,sdt);
    fprintf(stderr, cErrSz_NoFile_Show, sdt);
    fclose(fp_err);
  }else{
    while(NULL != fgetsMPI(buf,sizeof(buf),fp)){  
      dam=atol(buf);  
      list_1[icnt]=dam;
            
      ia= dam & irght;
      ib= dam & ilft;
      ib=ib/ihfbit; 
            
      if(ib==ibpatn){
        ja=ja+1;
      }else{
        ibpatn=ib;
        ja=1;
        jb=icnt-1;
      }
            
      list_2_1[ia]=ja;
      list_2_2[ib]=jb;
      icnt+=1;
                
    }
    fclose(fp);
    *i_max=icnt-1;
  }

  TimeKeeper(X, cFileNameSzTimeKeep, cReadSzEnd, "a");
  TimeKeeper(X, cFileNameTimeKeep, cReadSzEnd, "a");

  return 0;
}

/**
 * @brief calculating restricted Hilbert space for large systems
 *
 * @param[in] ihfbit 2^(Ns/2)
 * @param[in] X
 * @param[out] list_1_    list_1_[icnt] = i : i is divided into ia and ib (i=ib*ihfbit+ia)
 * @param[out] list_2_1_  list_2_1_[ib] = jb
 * @param[out] list_2_2_  list_2_2_[ia] = ja  : icnt=jb+ja
 * @param[in] list_jb_   list_jb_[ib]  = jb
 *
 * @return number of states i_cnt-1==X->Check.idim_max
 * @author Takahiro Misawa (The University of Tokyo)
 */
unsigned long int sz_hacker_for_large_systems(
                        long unsigned int ihfbit,
                        struct BindStruct *X,
                        long unsigned int *list_1_,
                        long unsigned int *list_2_1_,
                        long unsigned int *list_2_2_,
                        long unsigned int *list_jb_
                        )
{
  long unsigned int i,j;
  long unsigned int ia,ja,jb,ib;
  long unsigned int i_up,i_down,tmp_i_max,ini_i_up,ini_i_down;
  long unsigned int prev_ib,i_max,tmp_i_up,tmp_i_down;
  long unsigned int cnt;
  long unsigned int i_cnt = 0;

  tmp_i_max  = X->Def.Tpow[X->Def.Nsite];

  if(X->Def.iCalcModel==Hubbard){
      /*[s]generate minimum bit*/
      tmp_i_up    = 0;
      for(j=0;j<X->Def.Nup;j++){
        tmp_i_up   += X->Def.Tpow[j];
      }
      tmp_i_down  = 0;
      for(j=0;j<X->Def.Ndown;j++){
        tmp_i_down  += X->Def.Tpow[j];
      }
      i          = tmp_i_up + tmp_i_down*ihfbit;
      ini_i_up   = tmp_i_up;
      ini_i_down = tmp_i_down;
      /*[e]generate minimum bit*/
      i_cnt           = 1;
      list_1_[i_cnt]  = i;
      if (ini_i_up==0 && ini_i_down==0) {
          /* vacuum sector: single state i=0.                               */
          /* Must not call snoob(0) here (divide-by-zero: SIGFPE on x86_64, */
          /* returns 0 on arm64 which would cause an infinite loop).        */
          list_2_1_[0] = 2;                /* ja+1 pattern, matches non-vacuum path */
          list_2_2_[0] = list_jb_[0] + 1;  /* jb+1 pattern, matches non-vacuum path */
          return 1;
      }
      if (ini_i_down !=0){
          while (tmp_i_down < tmp_i_max) {
              if (ini_i_up!= 0) {
                  while (tmp_i_up < tmp_i_max) {
                      tmp_i_up    = snoob(tmp_i_up);
                      i           = tmp_i_up + tmp_i_down*ihfbit;
                      if (tmp_i_up >= tmp_i_max ) {
                          break;
                      }else{
                          i_cnt                  += 1;
                          list_1_[i_cnt]          = tmp_i_up + tmp_i_down*ihfbit;
                      }
                  }
              }
              tmp_i_down    = snoob(tmp_i_down);
              tmp_i_up      = ini_i_up;
              i             = tmp_i_up + tmp_i_down*ihfbit;
              i_cnt        += 1;
              if (tmp_i_down >= tmp_i_max) {
                  break;
              }
              list_1_[i_cnt]  = i;
          }
      }else{
          while (tmp_i_up < tmp_i_max) {
              tmp_i_up    = snoob(tmp_i_up);
              i           = tmp_i_up + tmp_i_down*ihfbit;
              i_cnt      += 1;
              if (tmp_i_up >= tmp_i_max ) {
                  break;
              }
              list_1_[i_cnt]          = i;
          }
      }
      for(cnt=1; cnt<=X->Check.idim_max; cnt++){
          i                     = list_1_[cnt];
          tmp_i_up              = i & (ihfbit-1);
          tmp_i_down            = i >> (X->Def.Nsite);
          i_up                  = make_true_spin(tmp_i_up,  0, X->Def.Nsite);
          i_down                = make_true_spin(tmp_i_down,1, X->Def.Nsite);
          list_1_[cnt]          = i_up + i_down;
      }
      /*[s]sort*/
      long unsigned int len_n = X->Check.idim_max + 1;
      long unsigned int *tmp = malloc(len_n * sizeof(long unsigned int));

      for (cnt = 0;cnt < len_n; cnt++) {
          tmp[cnt] = list_1_[cnt];
      }
      qsort(tmp, len_n, sizeof(long unsigned int), compare_ulong);

      cnt            = 1;
      ia             = tmp[1] & (ihfbit-1);
      ib             = tmp[1] >> (X->Def.Nsite);
      ja             = 1;
      jb             = list_jb_[ib];
      prev_ib        = ib;
      list_1_[ja+jb] = tmp[1];
      list_2_1_[ia]  = ja+1;
      list_2_2_[ib]  = jb+1;
      ja            += 1;

      for (cnt = 2; cnt < len_n; cnt++) {
          list_1_[cnt]     = tmp[cnt];
          ia             = tmp[cnt] & (ihfbit-1);
          ib             = tmp[cnt] >> (X->Def.Nsite);
          if(ib!=prev_ib){
              ja             = 1;
              jb             = list_jb_[ib];
              list_2_1_[ia]  = ja+1;
              list_2_2_[ib]  = jb+1;
              ja            += 1;
              prev_ib        = ib;
          }else{
              list_2_1_[ia]  = ja+1;
              list_2_2_[ib]  = jb+1;
              ja            += 1;
          }
      }
      free(tmp);
      /*[e]sort*/
      return i_cnt-1;
  }else if(X->Def.iCalcModel==HubbardNConserved){
      /*[s]generate minimum bit*/
      i_max   = X->Def.Tpow[X->Def.Nsite*2-1]*2;
      /*[s]generate minimum bit*/
      i = 0;
      for(j=0;j<X->Def.Ne;j++){
          i  += X->Def.Tpow[j];
      }
      /*[e]generate minimum bit*/
      ia             = i & (ihfbit-1);
      ib             = i >> (X->Def.Nsite);
      ja             = 1;
      jb             = 0;
      prev_ib        = ib;
      list_1_[ja+jb] = i;
      list_2_1_[ia]  = ja+1;
      list_2_2_[ib]  = jb+1;
      i_cnt          = 1;
      if (i == 0) {
          /* vacuum sector: the single state is already registered above.
             Do not call snoob(0). */
          return i_cnt;
      }
      while (1) {
          long unsigned int next = snoob(i);
          if (next >= i_max) break;
          i      = next;
          i_cnt += 1;
          update_lists(i, ihfbit, list_1_, list_2_1_, list_2_2_, &ja, &jb, &prev_ib, X->Def.Nsite);
      }
      return i_cnt;
  }
  return 0;
}

/**
 * @brief Convert a spin representation to a true spin representation.
 *
 * This function converts a spin representation (where each site has a single bit for up-spin and down-spin)
 * into a true spin representation (where each site has two bits: one for up-spin and one for down-spin).
 *
 * @param spin The input spin representation.
 * @param shift_offset 0 for up-spin, 1 for down-spin.
 * @param Nsite The number of sites in the system.
 * @return The true spin representation (long unsigned int).
 */
long unsigned int make_true_spin(long unsigned int spin, int shift_offset, int Nsite) {
    long unsigned int true_spin = 0;
    for (int n = 0; n < Nsite; n++) {
        if ((spin >> n) & 1UL) {
            true_spin |= (1UL << (2 * n + shift_offset));
        }
    }
    return true_spin;
}

/**
 * @brief Update the lists of the restricted Hilbert space.
 *
 * This function updates the lists of the restricted Hilbert space based on the current index `i`.
 * It increments the counters for `ja` and `jb`, and updates the lists accordingly.
 *
 * @param i The current index in the Hilbert space.
 * @param ihfbit The half-bit value (2^(Nsite/2)).
 * @param list_1_ The first list to be updated.
 * @param list_2_1_ The second list for indices of `ia`.
 * @param list_2_2_ The third list for indices of `ib`.
 * @param ja Pointer to the counter for `ja`.
 * @param jb Pointer to the counter for `jb`.
 * @param prev_ib The previous value of `ib` to check if it has changed.
 * @param Nsite The number of sites in the system.
 * @return void
 *
 * @author Takahiro Misawa (The University of Tokyo)
 */
void update_lists(
    long unsigned int i, long unsigned int ihfbit,
    long unsigned int *list_1_, long unsigned int *list_2_1_, long unsigned int *list_2_2_,
    long unsigned int *ja, long unsigned int *jb,
    long unsigned int *prev_ib, long unsigned int Nsite
){
    long unsigned int ia = i & (ihfbit-1);
    long unsigned int ib = i >> Nsite;

    if (ib != *prev_ib) {
        *jb += *ja;
        *ja  = 1;
        *prev_ib = ib;
    }else{
        (*ja)++;
    }
    list_1_[(*ja) + (*jb)] = ia + ib * ihfbit;
    list_2_1_[ia] = *ja+1;
    list_2_2_[ib] = *jb+1;
}

int compare_ulong(const void *a, const void *b) {
    long unsigned int arg1 = *(const long unsigned int *)a;
    long unsigned int arg2 = *(const long unsigned int *)b;

    if (arg1 < arg2) return -1;
    if (arg1 > arg2) return 1;
    return 0;
}

int count_localized_spins(struct BindStruct *X){
    int num_loc = 0;
    for (int j = X->Def.Nsite / 2; j < X->Def.Nsite; j++) {  /*counting # of localized spins*/
        if(X->Def.LocSpn[j] != ITINERANT) {/*ITINERANT ==0 -> itinerant*/
            num_loc += 1;
        }
    }
    return num_loc;
}

void calculate_jb_GeneralSpin(struct BindStruct *X, long unsigned int *list_jb, long int *list_2_1_Sz,long int *list_2_2_Sz, long unsigned int ihfbit,long unsigned int ilftdim,unsigned int N){
    unsigned int Max2Sz=0;
    unsigned int irghtsite=1;
    long unsigned int itmpSize=1;
    int i2Sz=0;
    long unsigned int *HilbertNumToSz;
    long unsigned int ib,jb,j;

    for(j=0; j<X->Def.Nsite; j++){
        itmpSize *= X->Def.SiteToBit[j];
        if(itmpSize==ihfbit){
            break;
        }
        irghtsite++;
    }
    for(j=0; j<X->Def.Nsite; j++){
        Max2Sz += X->Def.LocSpn[j];
    }
            
    HilbertNumToSz = lui_1d_allocate(2*Max2Sz+1);
    for(ib=0; ib<2*Max2Sz+1; ib++){
        HilbertNumToSz[ib]=0;
    }
            
    for(ib =0; ib<ihfbit; ib++){
        i2Sz=0;
        for(j=1; j<= irghtsite; j++){
            i2Sz += GetLocal2Sz(j,ib, X->Def.SiteToBit, X->Def.Tpow);
        }
        list_2_1_Sz[ib]=i2Sz;
        HilbertNumToSz[i2Sz+Max2Sz]++;
    }
    jb = 0;
    for(ib=0;ib<ilftdim;ib++){
        list_jb[ib]=jb;
        i2Sz=0;
        for(j=1;j<=(N-irghtsite); j++){
            i2Sz += GetLocal2Sz(j+irghtsite,ib*ihfbit, X->Def.SiteToBit, X->Def.Tpow);
        }
        list_2_2_Sz[ib]=i2Sz;
        if((X->Def.Total2Sz- i2Sz +(int)Max2Sz)>=0 && (X->Def.Total2Sz- i2Sz) <= (int)Max2Sz){
            jb += HilbertNumToSz[X->Def.Total2Sz- i2Sz +Max2Sz];
        }
    }
    free_lui_1d_allocate(HilbertNumToSz);
}

long unsigned int calculate_jb_Spin_m1(struct BindStruct *X, long unsigned int *list_jb, long unsigned int *list_1_, long unsigned int *list_2_1_,long unsigned int *list_2_2_,\
long unsigned int ihfbit,long unsigned int irght,long unsigned int ilft,long unsigned int ibpatn, unsigned int N){
    long unsigned int ia,ja,ib,jb,div_up,i,j,tmp_1;
    long unsigned int tmp_pow,tmp_i,tmp_j,icnt,max_tmp_i;
    int num_up,all_up;

    icnt    = 1;
    tmp_pow = 1;
    tmp_i   = 0;
    jb      = 0;
    ja      = 0;
    while(tmp_pow < X->Def.Tpow[X->Def.Ne]){
        tmp_i   += tmp_pow;
        tmp_pow  = tmp_pow*2;
    }
    if(X->Def.Nsite%2==0){
        max_tmp_i = X->Check.sdim*X->Check.sdim;
    }else{
        max_tmp_i = X->Check.sdim*X->Check.sdim*2-1;
    }  
    while(tmp_i<max_tmp_i){
        list_1_[icnt]=tmp_i;
                  
        ia= tmp_i & irght;
        ib= tmp_i & ilft;
        ib= ib/ihfbit; 
        if(ib==ibpatn){
            ja=ja+1;
        }else{
            ibpatn = ib;
            ja     = 1;
            jb     = icnt-1;
        }
                  
        list_2_1_[ia] = ja+1;
        list_2_2_[ib] = jb+1;
        tmp_j         = snoob(tmp_i);
        tmp_i         = tmp_j;
        icnt         += 1;
    }
    // old version + hacker's delight
    return icnt-1;
}

void calculate_jb_Spin_Hacker(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit,unsigned int N){
    long unsigned int ib,jb,div_up,i,j,tmp_1;
    int num_up,all_up;
    long int **comb;
    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    jb   = 0;
    for(ib=0;ib<X->Check.sdim;ib++){
        list_jb[ib] = jb;
        i           = ib*ihfbit;
        num_up      = 0;
        for(j=0;j<N; j++){
            div_up =  i & X->Def.Tpow[j];
            div_up =  div_up/X->Def.Tpow[j];
            num_up += div_up;
        }
        all_up = (X->Def.Nsite+1)/2;
        tmp_1  = Binomial(all_up,X->Def.Ne-num_up,comb,all_up);
        jb    += tmp_1;
    }
    free_li_2d_allocate(comb);
}

void calculate_jb_Spin_Old(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit,unsigned int N){
    long unsigned int ib,jb,div_up,i,j,tmp_1;
    int num_up,all_up;
    long int **comb;
    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    jb   = 0;
    for(ib=0;ib<X->Check.sdim;ib++){
        list_jb[ib] = jb;
        i           = ib*ihfbit;
        num_up=0;
        for(j=0;j<N; j++){
            div_up  = i & X->Def.Tpow[j];
            div_up  = div_up/X->Def.Tpow[j];
            num_up += div_up;
        }
        all_up   = (X->Def.Nsite+1)/2;
        tmp_1    = Binomial(all_up,X->Def.Ne-num_up,comb,all_up);
        jb      += tmp_1;
    }
    free_li_2d_allocate(comb);
}

void calculate_jb_Kondo(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit){
    long unsigned int jb = 0,i,ib,j;
    long unsigned int div_up, div_down,ihfSpinDown;
    int N_all_up, N_all_down;
    int num_up, num_down, icheck_loc;
    int all_up, all_down, all_loc,tmp_res,num_loc,num_loc_up,num_loc_down;
    long unsigned int tmp_1,tmp_2,tmp_3;
    long int **comb;

    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    N_all_up   = X->Def.Nup;
    N_all_down = X->Def.Ndown;
    //printf("DEBUG N_all_up N_all_down Ne %d %d %d\n",N_all_up,N_all_down,X->Def.Ne);
    fprintf(stdoutMPI, cStateNupNdown, N_all_up,N_all_down);
            
    jb      = 0;
    num_loc = 0;
    for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){// counting localized # of spins
        if(X->Def.LocSpn[j] != ITINERANT){
            num_loc += 1;
        }
    }
    //printf("DEBUG num_loc %d  \n",num_loc);
    for(ib=0;ib<X->Check.sdim;ib++){ //sdim = 2^(N/2)
        list_jb[ib] = jb;
        //printf("DEBUG ib %lu jb %lu %lu\n",ib,jb,X->Large.SizeOflistjb);
        i           = ib*ihfbit; // ihfbit=pow(2,((Nsite+1)/2))
        num_up      = 0;
        num_down    = 0;
        icheck_loc  = 1;
        //printf("DEBUG num_loc %lu %d i=%lu %lu\n",ib,X->Def.Nsite,i,ihfbit);
            
        for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
            //printf("DEBUG j=%lu %d %d\n",j,X->Def.LocSpn[j],ITINERANT);
            div_up    = i & X->Def.Tpow[2*j];
            div_up    = div_up/X->Def.Tpow[2*j];
            div_down  = i & X->Def.Tpow[2*j+1];
            div_down  = div_down/X->Def.Tpow[2*j+1];
            if(X->Def.LocSpn[j] == ITINERANT){
                num_up   += div_up;        
                num_down += div_down;  
            }else{    
                /*this part may not be used*/
                num_up   += div_up;     
                num_down += div_down;
                if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){ // odd site
                    icheck_loc  = icheck_loc;
                    ihfSpinDown = div_down;
                    if(div_down ==0){
                        num_up += 1;
                    }
                }else{
                    icheck_loc   = icheck_loc*(div_up^div_down);// exclude empty or doubly occupied site
                }
            }
        }
            
        if(icheck_loc == 1){ // itinerant of local spins without holon or doublon
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_loc  = X->Def.NLocSpn-num_loc; // # of local spins
            all_up   = (X->Def.Nsite+tmp_res)/2-all_loc;
            all_down = (X->Def.Nsite-tmp_res)/2-all_loc;
            if(X->Def.Nsite%2==1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT){
                all_up   = (X->Def.Nsite)/2-all_loc;
                all_down = (X->Def.Nsite)/2-all_loc;
            }
            //printf("all_loc %d all_up %d  all_down %d \n",all_loc,all_up,all_down);
     
            for(num_loc_up=0; num_loc_up <= all_loc; num_loc_up++){
                tmp_1 = Binomial(all_loc, num_loc_up, comb, all_loc);
                if( X->Def.Nsite%2==1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT){
                    if(ihfSpinDown !=0){
                        tmp_2 = Binomial(all_up, X->Def.Nup-num_up-num_loc_up, comb, all_up);
                        tmp_3 = Binomial(all_down, X->Def.Ndown-num_down-(all_loc-num_loc_up), comb, all_down);
                    }else{
                        tmp_2 = Binomial(all_up, X->Def.Nup-num_up-num_loc_up, comb, all_up);
                        tmp_3 = Binomial(all_down, X->Def.Ndown-num_down-(all_loc-num_loc_up), comb, all_down);
                    }
                }else{
                    tmp_2 = Binomial(all_up, X->Def.Nup-num_up-num_loc_up, comb, all_up);
                    tmp_3 = Binomial(all_down, X->Def.Ndown-num_down-(all_loc-num_loc_up), comb, all_down);
                }
                jb  += tmp_1*tmp_2*tmp_3;
            }
        }
    }
    free_li_2d_allocate(comb);
}

void calculate_jb_KondoNConserved(struct BindStruct *X, long unsigned int *list_jb, long unsigned int ihfbit){
    long unsigned int jb = 0,i,ib,j;
    long unsigned int div_up, div_down,ihfSpinDown;
    int Ne;
    int num_up, num_down, icheck_loc;
    int all_up, all_down, all_loc,tmp_res,num_loc,num_loc_up,num_loc_down;
    long unsigned int tmp_1,tmp_2,tmp_3;
    int all_cond,all_cond_up,all_cond_down,num_cond;
    long int **comb;

    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    Ne   = X->Def.Ne;
            
    jb      = 0;
    num_loc = 0;
    for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){// counting localized # of spins
        if(X->Def.LocSpn[j] != ITINERANT){
            num_loc += 1;
        }
    }
    //printf("DEBUG num_loc %d  \n",num_loc);
    all_loc     = X->Def.NLocSpn;
    for(ib=0;ib<X->Check.sdim;ib++){ //sdim = 2^(N/2)
        list_jb[ib] = jb;
        i           = ib*ihfbit; // ihfbit=pow(2,((Nsite+1)/2))
        num_up      = 0;
        num_down    = 0;
        icheck_loc  = 1;
            
        for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
            div_up    = i & X->Def.Tpow[2*j];
            div_up    = div_up/X->Def.Tpow[2*j];
            div_down  = i & X->Def.Tpow[2*j+1];
            div_down  = div_down/X->Def.Tpow[2*j+1];
            if(X->Def.LocSpn[j] == ITINERANT){
                num_up   += div_up;        
                num_down += div_down;  
            }else{    
                /*this part may not be used*/
                num_up   += div_up;     
                num_down += div_down;
                if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){ // odd site
                    icheck_loc  = icheck_loc;
                    ihfSpinDown = div_down;
                    if(div_down ==0){
                        num_up += 1;
                    }
                }else{
                    icheck_loc   = icheck_loc*(div_up^div_down);// exclude empty or doubly occupied site
                }
            }
        }
            
        if(icheck_loc == 1){ // itinerant of local spins without holon or doublon
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_loc  = X->Def.NLocSpn-num_loc; // # of local spins
            all_up   = (X->Def.Nsite+tmp_res)/2-all_loc;
            all_down = (X->Def.Nsite-tmp_res)/2-all_loc;
            if(X->Def.Nsite%2==1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT){
                all_up   = (X->Def.Nsite)/2-all_loc;
                all_down = (X->Def.Nsite)/2-all_loc;
            }
            //printf("all_loc %d all_up %d  all_down %d Ne %d Nsite %d\n",all_loc,all_up,all_down,X->Def.Ne,X->Def.Nsite);
            // The lower half holds all_loc local spins (2^all_loc states) and
            // all_up+all_down itinerant spin-orbitals, which have to take
            // the electrons that are left over from the upper half.
            num_cond = X->Def.Ne-all_loc-(num_up+num_down);
            tmp_1    = Binomial(all_up+all_down, num_cond, comb, X->Def.Nsite);
            jb      += X->Def.Tpow[all_loc]*tmp_1;
        }
    }
    free_li_2d_allocate(comb);
/*           
        list_jb[ib] = jb;
        i           = ib*ihfbit; // ihfbit=pow(2,((Nsite+1)/2))
        num_up      = 0;
        num_down    = 0;
        for(j=X->Def.Nsite/2; j< X->Def.Nsite ;j++){
            //printf("DEBUG j=%lu %d %d\n",j,X->Def.LocSpn[j],ITINERANT);
            div_up    = i & X->Def.Tpow[2*j];
            div_up    = div_up/X->Def.Tpow[2*j];
            div_down  = i & X->Def.Tpow[2*j+1];
            div_down  = div_down/X->Def.Tpow[2*j+1];
            if(X->Def.LocSpn[j] == ITINERANT){
                num_up   += div_up;        
                num_down += div_down;  
            }
        }
        if (num_up+num_down==X->Def.Ne-all_loc){
            jb       += X->Def.Tpow[all_loc];
        }
*/
}

void calculate_jb_KondoGC(struct BindStruct *X, int num_loc, long unsigned int *list_jb, long unsigned int ihfbit){
    long unsigned int jb = 0;
    for(long unsigned int ib=0;ib < X->Check.sdim;ib++){
        list_jb[ib]         = jb;
        long unsigned int i = ib*ihfbit;
        int icheck_loc      = 1;
        for(long unsigned int j=(X->Def.Nsite+1)/2; j< X->Def.Nsite ;j++){
            long unsigned int div_up    = i & X->Def.Tpow[2*j];
            div_up                      = div_up/X->Def.Tpow[2*j];
            long unsigned int div_down  = i & X->Def.Tpow[2*j+1];
            div_down                    = div_down/X->Def.Tpow[2*j+1];
            if(X->Def.LocSpn[j] != ITINERANT){
                if(X->Def.Nsite%2==1 && j==(X->Def.Nsite/2)){
                    icheck_loc  = icheck_loc;
                }else{
                    icheck_loc  = icheck_loc*(div_up^div_down);// exclude doubllly ocupited site
                }
            }
        }
        if(icheck_loc == 1){
            if(X->Def.Nsite%2==1 && X->Def.LocSpn[X->Def.Nsite/2] != ITINERANT){
                jb += X->Def.Tpow[X->Def.Nsite-1-(X->Def.NLocSpn-num_loc)];
            }else{
                jb += X->Def.Tpow[X->Def.Nsite-(X->Def.NLocSpn-num_loc)];
            }
        }
    }
}


void calculate_jb_Hubbard(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    /*[s] this part can not be parallelized*/
    long unsigned int jb = 0,div,i,j,tmp_1,tmp_2;
    long int **comb;
    int num_up,num_down;
    int tmp_res,all_up,all_down;
    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    for(long unsigned ib=0;ib<X->Check.sdim;ib++){ // sdim = 2^(N/2)
        list_jb[ib] = jb;
        i           = ib*ihfbit;
        //[s] counting # of up and down electrons
        num_up      = 0;
        for(j=0;j<=N2-2;j+=2){ // even -> up spin
            div      = i & X->Def.Tpow[j];
            div      = div/X->Def.Tpow[j];
            num_up  += div;
        }
        num_down=0;
        for(j=1;j<=N2-1;j+=2){ // odd -> down spin
            div=i & X->Def.Tpow[j];
            div=div/X->Def.Tpow[j];
            num_down+=div;
        }
        //[e] counting # of up and down electrons
        tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
        all_up   = (X->Def.Nsite+tmp_res)/2;
        all_down = (X->Def.Nsite-tmp_res)/2;
          
        tmp_1 = Binomial(all_up,X->Def.Nup-num_up,comb,all_up);
        tmp_2 = Binomial(all_down,X->Def.Ndown-num_down,comb,all_down);
        jb   += tmp_1*tmp_2;
    }
    free_li_2d_allocate(comb);
    /*[e] this part can not be parallelized*/
}

void calculate_jb_Hubbard_Hacker(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    long unsigned int sdim_div,sdim_rest,ib_start,ib_end;
    long unsigned int i,ib,j,jb,div,tmp_res,tmp_1,tmp_2;
    int  mythread,num_up,num_down,all_up,all_down;
    long int **comb2;
    long unsigned int *jbthread;

    jbthread = lui_1d_allocate(nthreads);
    #pragma omp parallel default(none) \
    shared(X,list_jb,ihfbit,N2,nthreads,jbthread) \
    private(ib,i,j,num_up,num_down,div,tmp_res,tmp_1,tmp_2,jb,all_up,all_down, \
    comb2,mythread,sdim_div,sdim_rest,ib_start,ib_end)
    {
        jb = 0;
        #ifdef _OPENMP
            mythread = omp_get_thread_num();
        #else
            mythread = 0;
        #endif
        comb2 = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
        /* explict loop decomposition is nessesary to fix the asignment to each thread*/
        sdim_div  = X->Check.sdim / nthreads;
        sdim_rest = X->Check.sdim % nthreads;
        if(mythread < sdim_rest){
            ib_start = sdim_div*mythread + mythread;
            ib_end = ib_start + sdim_div + 1;
        }else{
            ib_start = sdim_div*mythread + sdim_rest;
            ib_end = ib_start + sdim_div;
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] = jb;
            i           = ib*ihfbit;
            num_up      = 0;
            for(j=0;j<=N2-2;j+=2){
                div     = i & X->Def.Tpow[j];
                div     = div/X->Def.Tpow[j];
                num_up += div;
            }
            num_down=0;
            for(j=1;j<=N2-1;j+=2){
                div=i & X->Def.Tpow[j];
                div=div/X->Def.Tpow[j];
                num_down+=div;
            }
                  
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_up   = (X->Def.Nsite+tmp_res)/2;
            all_down = (X->Def.Nsite-tmp_res)/2;
                  
            tmp_1 = Binomial(all_up,X->Def.Nup-num_up,comb2,all_up);
            tmp_2 = Binomial(all_down,X->Def.Ndown-num_down,comb2,all_down);
            jb   += tmp_1*tmp_2;
        }
        free_li_2d_allocate(comb2);
        if(mythread != nthreads-1) jbthread[mythread+1] = jb;
        #pragma omp barrier
        #pragma omp single
        {
            jbthread[0] = 0;
            for(j=1;j<nthreads;j++){
                jbthread[j] += jbthread[j-1];
            }
        }
        for(ib = ib_start;ib < ib_end;ib++){
            list_jb[ib] += jbthread[mythread];
        }
    }
    free_lui_1d_allocate(jbthread);
}

void calculate_jb_HubbardNCoserved(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    long unsigned int sdim_div,sdim_rest,ib_start,ib_end;
    long unsigned int i,ib,j,jb,div,tmp_res,tmp_1,tmp_2;
    int  mythread,num_up,num_down,all_up,all_down;
    long int **comb;
    long unsigned int *jbthread;
    int iSpnup, iMinup,iAllup;

    comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    // this part can not be parallelized
    jb     = 0;
    iSpnup = 0;
    iMinup = 0;
    iAllup = X->Def.Ne;
    if(X->Def.Ne > X->Def.Nsite){
        iMinup = X->Def.Ne-X->Def.Nsite;
        iAllup = X->Def.Nsite;
    }
    for(ib=0;ib<X->Check.sdim;ib++){
        list_jb[ib] = jb;
        i           = ib*ihfbit;
        num_up      = 0;
        for(j=0;j<=N2-2;j+=2){
            div     = i & X->Def.Tpow[j];
            div     = div/X->Def.Tpow[j];
            num_up += div;
        }
        num_down=0;
        for(j=1;j<=N2-1;j+=2){
            div       = i & X->Def.Tpow[j];
            div       = div/X->Def.Tpow[j];
            num_down += div;
        }
        tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
        all_up   = (X->Def.Nsite+tmp_res)/2;
        all_down = (X->Def.Nsite-tmp_res)/2;
            
        for(iSpnup=iMinup; iSpnup<= iAllup; iSpnup++){
            tmp_1 = Binomial(all_up, iSpnup-num_up,comb,all_up);
            tmp_2 = Binomial(all_down, X->Def.Ne-iSpnup-num_down,comb,all_down);
            jb   += tmp_1*tmp_2;
        }
    }
    free_li_2d_allocate(comb);
}

void calculate_jb_HubbardNCoserved_Hacker(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    long unsigned int sdim_div,sdim_rest,ib_start,ib_end;
    long unsigned int i,ib,j,jb,div,tmp_res,tmp_1,tmp_2;
    int  mythread,num_up,num_down,all_up,all_down;
    long int **comb2;
    long unsigned int *jbthread;
    int iSpnup, iMinup,iAllup;

    iMinup = 0;
    iAllup = X->Def.Ne;
    if(X->Def.Ne > X->Def.Nsite){
        iMinup = X->Def.Ne-X->Def.Nsite;
        iAllup = X->Def.Nsite;
    }
    jbthread = lui_1d_allocate(nthreads);
    #pragma omp parallel default(none) \
    shared(X,iMinup,iAllup,list_jb,ihfbit,N2,nthreads,jbthread) \
    private(ib,i,j,num_up,num_down,div,tmp_res,tmp_1,tmp_2,iSpnup,jb,all_up,all_down,comb2, \
    mythread,sdim_rest,sdim_div,ib_start,ib_end)
    {
        jb = 0;
        iSpnup=0;
    #ifdef _OPENMP
        mythread = omp_get_thread_num();
    #else
        mythread = 0;
    #endif
        comb2 = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
        /* explict loop decomposition is nessesary to fix the asignment to each thread*/
        sdim_div  = X->Check.sdim / nthreads;
        sdim_rest = X->Check.sdim % nthreads;
        if(mythread < sdim_rest){
            ib_start = sdim_div*mythread + mythread;
            ib_end = ib_start + sdim_div + 1;
        }else{
            ib_start = sdim_div*mythread + sdim_rest;
            ib_end = ib_start + sdim_div;
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] = jb;
            i       = ib*ihfbit;
            num_up  = 0;
            for(j=0;j<=N2-2;j+=2){
                div     = i & X->Def.Tpow[j];
                div     = div/X->Def.Tpow[j];
                num_up += div;
            }
            num_down=0;
            for(j=1;j<=N2-1;j+=2){
                div=i & X->Def.Tpow[j];
                div=div/X->Def.Tpow[j];
                num_down+=div;
            }
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_up   = (X->Def.Nsite+tmp_res)/2;
            all_down = (X->Def.Nsite-tmp_res)/2;
            
            for(iSpnup=iMinup; iSpnup<= iAllup; iSpnup++){
                tmp_1 = Binomial(all_up, iSpnup-num_up,comb2,all_up);
                tmp_2 = Binomial(all_down, X->Def.Ne-iSpnup-num_down,comb2,all_down);
                jb   += tmp_1*tmp_2;
            }
        }
        free_li_2d_allocate(comb2);
        if(mythread != nthreads-1) jbthread[mythread+1] = jb;
        #pragma omp barrier
        #pragma omp single
        {
            jbthread[0] = 0;
            for(j=1;j<nthreads;j++){
                jbthread[j] += jbthread[j-1];
            }
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] += jbthread[mythread];
        }
    }//omp parallel
    free_lui_1d_allocate(jbthread);
}

void calculate_jb_tJ(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    /*[s] this part can not be parallelized*/
    long unsigned int jb = 0,div_up,div_down,i,j,tmp_1,tmp_2;
    long int **comb;
    int num_up,num_down,check_doublon;
    int tmp_res,all_up,all_down;
    long unsigned int split_site, split_down_ib;
    int rem_up, rem_down;
    comb          = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);

    for(long unsigned ib=0;ib<X->Check.sdim;ib++){ // sdim = 2^(N/2)
        list_jb[ib]   = jb;
        i             = ib*ihfbit;
        check_doublon = 0;
        //[s] counting # of up and down electrons
        num_up   = 0;
        num_down = 0;
        for(j=0;j<(N2/2);j++){ 
            div_up         = i & X->Def.Tpow[2*j];// even -> up spin
            div_up         = div_up/X->Def.Tpow[2*j];
            div_down       = i & X->Def.Tpow[2*j+1];//odd -> down spin
            div_down       = div_down/X->Def.Tpow[2*j+1];
            check_doublon  = div_up*div_down;
            if (check_doublon==1){
                break;
            }
            num_up        += div_up;
            num_down      += div_down;
        }
        //[e] counting # of up and down electrons
          
        /* eg of even sites: 4site-> |DU|DU || |DU|DU|*/
        /* eg of odd  sites: 3site-> |DU|D  ||  |U|DU|*/
        /* all_up   -> # of up   sites in the lower half of bits*/
        /* all_down -> # of down sites in the lower half of bits*/
        if (check_doublon==0){
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_up   = (X->Def.Nsite+tmp_res)/2;
            all_down = (X->Def.Nsite-tmp_res)/2;
            split_site = X->Def.Nsite / 2;
            split_down_ib = 0;
            if (X->Def.Nsite % 2 == 1) {
                split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
            }
            rem_up = X->Def.Nup - num_up;
            rem_down = X->Def.Ndown - num_down;
            if (X->Def.Nsite % 2 == 1) {
                tmp_1 = Binomial(all_down, rem_up, comb, all_down);
                tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                jb   += tmp_1*tmp_2;
                if (split_down_ib == 0) {
                    tmp_1 = Binomial(all_down, rem_up-1, comb, all_down);
                    tmp_2 = Binomial(all_down-(rem_up-1), rem_down, comb, all_down);
                    jb   += tmp_1*tmp_2;
                }
            }else{
                tmp_1 = Binomial(all_up, rem_up, comb, all_up);
                tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                jb   += tmp_1*tmp_2;
            }
        }
    }
    free_li_2d_allocate(comb);
    /*[e] this part can not be parallelized*/
}

static void calculate_jb_tJ_Hacker(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    long unsigned int sdim_div,sdim_rest,ib_start,ib_end;
    long unsigned int i,ib,j,jb,div_up,div_down,tmp_1,tmp_2;
    long unsigned int split_site, split_down_ib;
    int mythread,num_up,num_down,check_doublon;
    int tmp_res,all_up,all_down;
    int rem_up,rem_down;
    long int **comb;
    long unsigned int *jbthread;

    jbthread = lui_1d_allocate(nthreads);
    #pragma omp parallel default(none) \
    shared(X,list_jb,ihfbit,N2,nthreads,jbthread) \
    private(ib,i,j,num_up,num_down,check_doublon,div_up,div_down,tmp_1,tmp_2,jb, \
    tmp_res,all_up,all_down,split_site,split_down_ib,rem_up,rem_down,comb, \
    mythread,sdim_rest,sdim_div,ib_start,ib_end)
    {
        jb = 0;
    #ifdef _OPENMP
        mythread = omp_get_thread_num();
    #else
        mythread = 0;
    #endif
        comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
        /* Explicit loop decomposition fixes the ib range assigned to each thread. */
        sdim_div  = X->Check.sdim / nthreads;
        sdim_rest = X->Check.sdim % nthreads;
        if(mythread < sdim_rest){
            ib_start = sdim_div*mythread + mythread;
            ib_end = ib_start + sdim_div + 1;
        }else{
            ib_start = sdim_div*mythread + sdim_rest;
            ib_end = ib_start + sdim_div;
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] = jb;
            i = ib*ihfbit;
            check_doublon = 0;
            num_up = 0;
            num_down = 0;
            for(j=0;j<(N2/2);j++){
                div_up = i & X->Def.Tpow[2*j];
                div_up = div_up/X->Def.Tpow[2*j];
                div_down = i & X->Def.Tpow[2*j+1];
                div_down = div_down/X->Def.Tpow[2*j+1];
                check_doublon = div_up*div_down;
                if(check_doublon==1){
                    break;
                }
                num_up += div_up;
                num_down += div_down;
            }
            if(check_doublon==0){
                tmp_res = X->Def.Nsite%2;
                all_up = (X->Def.Nsite+tmp_res)/2;
                all_down = (X->Def.Nsite-tmp_res)/2;
                split_site = X->Def.Nsite / 2;
                split_down_ib = 0;
                if(X->Def.Nsite % 2 == 1){
                    split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
                }
                rem_up = X->Def.Nup - num_up;
                rem_down = X->Def.Ndown - num_down;
                if(X->Def.Nsite % 2 == 1){
                    tmp_1 = Binomial(all_down, rem_up, comb, all_down);
                    tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                    jb += tmp_1*tmp_2;
                    if(split_down_ib == 0){
                        tmp_1 = Binomial(all_down, rem_up-1, comb, all_down);
                        tmp_2 = Binomial(all_down-(rem_up-1), rem_down, comb, all_down);
                        jb += tmp_1*tmp_2;
                    }
                }else{
                    tmp_1 = Binomial(all_up, rem_up, comb, all_up);
                    tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                    jb += tmp_1*tmp_2;
                }
            }
        }
        free_li_2d_allocate(comb);
        if(mythread != nthreads-1) jbthread[mythread+1] = jb;
        #pragma omp barrier
        #pragma omp single
        {
            jbthread[0] = 0;
            for(j=1;j<nthreads;j++){
                jbthread[j] += jbthread[j-1];
            }
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] += jbthread[mythread];
        }
    }
    free_lui_1d_allocate(jbthread);
}

void calculate_jb_tJNConserved(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    /*[s] this part can not be parallelized*/
    long unsigned int jb = 0,div_up,div_down,i,j,tmp_1,tmp_2;
    long int **comb;
    int num_up,num_down,check_doublon;
    int tmp_res,all_up,all_down;
    int iSpnup, iMinup,iAllup;
    long unsigned int split_site, split_down_ib;
    int rem_up, rem_down;

    comb          = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
    iMinup        = 0;
    iAllup        = X->Def.Ne;
    if(X->Def.Ne > X->Def.Nsite){
        iMinup = X->Def.Ne-X->Def.Nsite;
        iAllup = X->Def.Nsite;
    }

    for(long unsigned ib=0;ib<X->Check.sdim;ib++){ // sdim = 2^(N/2)
        list_jb[ib]   = jb;
        i             = ib*ihfbit;
        check_doublon = 0;
        //[s] counting # of up and down electrons
        num_up        = 0;
        num_down      = 0;
        for(j=0;j<(N2/2);j++){ 
            div_up         = i & X->Def.Tpow[2*j];// even -> up spin
            div_up         = div_up/X->Def.Tpow[2*j];
            div_down       = i & X->Def.Tpow[2*j+1];//odd -> down spin
            div_down       = div_down/X->Def.Tpow[2*j+1];
            check_doublon  = div_up*div_down;
            if (check_doublon==1){
                break;
            }
            num_up        += div_up;
            num_down      += div_down;
        }
        //[e] counting # of up and down electrons
          
        /* eg of even sites: 4site-> |DU|DU || |DU|DU|*/
        /* eg of odd  sites: 3site-> |DU|D  ||  |U|DU|*/
        /* all_up   -> # of up   sites in the lower half of bits*/
        /* all_down -> # of down sites in the lower half of bits*/
        if (check_doublon==0){
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_up   = (X->Def.Nsite+tmp_res)/2;
            all_down = (X->Def.Nsite-tmp_res)/2;
            split_site = X->Def.Nsite / 2;
            split_down_ib = 0;
            if (X->Def.Nsite % 2 == 1) {
                split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
            }

            for(iSpnup=iMinup; iSpnup<= iAllup; iSpnup++){
                rem_up = iSpnup - num_up;
                rem_down = X->Def.Ne - iSpnup - num_down;
                if (X->Def.Nsite % 2 == 1) {
                    tmp_1 = Binomial(all_down, rem_up, comb, all_down);
                    tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                    jb   += tmp_1*tmp_2;
                    if (split_down_ib == 0) {
                        tmp_1 = Binomial(all_down, rem_up-1, comb, all_down);
                        tmp_2 = Binomial(all_down-(rem_up-1), rem_down, comb, all_down);
                        jb   += tmp_1*tmp_2;
                    }
                }else{
                    tmp_1 = Binomial(all_up, rem_up, comb, all_up);
                    tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                    jb   += tmp_1*tmp_2;
                }
            }
        }
    }
    free_li_2d_allocate(comb);
    /*[e] this part can not be parallelized*/
}

static void calculate_jb_tJNConserved_Hacker(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    long unsigned int sdim_div,sdim_rest,ib_start,ib_end;
    long unsigned int i,ib,j,jb,div_up,div_down,tmp_1,tmp_2;
    long unsigned int split_site, split_down_ib;
    int mythread,num_up,num_down,check_doublon;
    int tmp_res,all_up,all_down;
    int iSpnup,iMinup,iAllup;
    int rem_up,rem_down;
    long int **comb;
    long unsigned int *jbthread;

    iMinup = 0;
    iAllup = X->Def.Ne;
    if(X->Def.Ne > X->Def.Nsite){
        iMinup = X->Def.Ne-X->Def.Nsite;
        iAllup = X->Def.Nsite;
    }

    jbthread = lui_1d_allocate(nthreads);
    #pragma omp parallel default(none) \
    shared(X,iMinup,iAllup,list_jb,ihfbit,N2,nthreads,jbthread) \
    private(ib,i,j,num_up,num_down,check_doublon,div_up,div_down,tmp_1,tmp_2,jb, \
    tmp_res,all_up,all_down,split_site,split_down_ib,iSpnup,rem_up,rem_down,comb, \
    mythread,sdim_rest,sdim_div,ib_start,ib_end)
    {
        jb = 0;
    #ifdef _OPENMP
        mythread = omp_get_thread_num();
    #else
        mythread = 0;
    #endif
        comb = li_2d_allocate(X->Def.Nsite+1,X->Def.Nsite+1);
        /* Explicit loop decomposition fixes the ib range assigned to each thread. */
        sdim_div  = X->Check.sdim / nthreads;
        sdim_rest = X->Check.sdim % nthreads;
        if(mythread < sdim_rest){
            ib_start = sdim_div*mythread + mythread;
            ib_end = ib_start + sdim_div + 1;
        }else{
            ib_start = sdim_div*mythread + sdim_rest;
            ib_end = ib_start + sdim_div;
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] = jb;
            i = ib*ihfbit;
            check_doublon = 0;
            num_up = 0;
            num_down = 0;
            for(j=0;j<(N2/2);j++){
                div_up = i & X->Def.Tpow[2*j];
                div_up = div_up/X->Def.Tpow[2*j];
                div_down = i & X->Def.Tpow[2*j+1];
                div_down = div_down/X->Def.Tpow[2*j+1];
                check_doublon = div_up*div_down;
                if(check_doublon==1){
                    break;
                }
                num_up += div_up;
                num_down += div_down;
            }
            if(check_doublon==0){
                tmp_res = X->Def.Nsite%2;
                all_up = (X->Def.Nsite+tmp_res)/2;
                all_down = (X->Def.Nsite-tmp_res)/2;
                split_site = X->Def.Nsite / 2;
                split_down_ib = 0;
                if(X->Def.Nsite % 2 == 1){
                    split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
                }
                for(iSpnup=iMinup; iSpnup<=iAllup; iSpnup++){
                    rem_up = iSpnup - num_up;
                    rem_down = X->Def.Ne - iSpnup - num_down;
                    if(X->Def.Nsite % 2 == 1){
                        tmp_1 = Binomial(all_down, rem_up, comb, all_down);
                        tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                        jb += tmp_1*tmp_2;
                        if(split_down_ib == 0){
                            tmp_1 = Binomial(all_down, rem_up-1, comb, all_down);
                            tmp_2 = Binomial(all_down-(rem_up-1), rem_down, comb, all_down);
                            jb += tmp_1*tmp_2;
                        }
                    }else{
                        tmp_1 = Binomial(all_up, rem_up, comb, all_up);
                        tmp_2 = Binomial(all_down-rem_up, rem_down, comb, all_down);
                        jb += tmp_1*tmp_2;
                    }
                }
            }
        }
        free_li_2d_allocate(comb);
        if(mythread != nthreads-1) jbthread[mythread+1] = jb;
        #pragma omp barrier
        #pragma omp single
        {
            jbthread[0] = 0;
            for(j=1;j<nthreads;j++){
                jbthread[j] += jbthread[j-1];
            }
        }
        for(ib=ib_start;ib<ib_end;ib++){
            list_jb[ib] += jbthread[mythread];
        }
    }
    free_lui_1d_allocate(jbthread);
}

void calculate_jb_tJGC(struct BindStruct *X,long unsigned int *list_jb, long unsigned int ihfbit, unsigned int N2){
    /*[s] this part can not be parallelized*/
    long unsigned int jb = 0,div_up,div_down,i,j,div,tmp_3;
    int check_doublon;
    int tmp_res,all_down;
    long unsigned int split_site, split_down_ib;

    for(long unsigned ib=0;ib<X->Check.sdim;ib++){ // sdim = 2^(N/2)
        list_jb[ib]   = jb;
        i             = ib*ihfbit;
        check_doublon = 0;
        //[s] counting # of up and down electrons
        for(j=0;j<(N2/2);j++){ 
            div_up         = i & X->Def.Tpow[2*j];// even -> up spin
            div_up         = div_up/X->Def.Tpow[2*j];
            div_down       = i & X->Def.Tpow[2*j+1];//odd -> down spin
            div_down       = div_down/X->Def.Tpow[2*j+1];
            check_doublon  = div_up*div_down;
            if (check_doublon==1){
                break;
            }
        }
        //[e] counting # of up and down electrons
          
        /* eg of even sites: 4site-> |DU|DU || |DU|DU|*/
        /* eg of odd  sites: 3site-> |DU|D  ||  |U|DU|*/
        /* all_up   -> # of up   sites in the lower half of bits*/
        /* all_down -> # of down sites in the lower half of bits*/
        if (check_doublon==0){
            tmp_res  = X->Def.Nsite%2; // even Ns-> 0, odd Ns -> 1
            all_down = (X->Def.Nsite-tmp_res)/2;
            split_site = X->Def.Nsite / 2;
            split_down_ib = 0;
            if (X->Def.Nsite % 2 == 1) {
                split_down_ib = (i & X->Def.Tpow[2*split_site+1]) / X->Def.Tpow[2*split_site+1];
            }
            tmp_3 = 1;
            for (div = 0; div < (long unsigned int)all_down; div++) {
                tmp_3 *= 3;
            }
            if (X->Def.Nsite % 2 == 1 && split_down_ib == 0) {
                tmp_3 *= 2;
            }
            jb += tmp_3;
        }
    }
    /*[e] this part can not be parallelized*/
}
