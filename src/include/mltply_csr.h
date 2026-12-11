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

#ifndef HPHI_MLTPLY_CSR_H
#define HPHI_MLTPLY_CSR_H

#include <complex.h>
#include "struct.h"

/**
 * @file mltply_csr.h
 *
 * MatvecMode 1: the Hamiltonian is built once as a sparse (CSR) matrix and
 * every H|v> in mltply() is a sparse matrix-vector product, instead of the
 * default on-the-fly multiplication that re-applies every term to every
 * basis state at each step.
 *
 * The matrix is collected with TraceHamCollect() (expec_trace_ham.c), i.e.
 * by makeHam()'s element enumeration, so it is exactly the matrix FullDiag
 * diagonalizes. Supported: no symmetry basis, no Boost, CalcType
 * Lanczos, CG, TPQ, cTPQ, FullDiag or time-independent TimeEvolution,
 * CalcSpec none, InputHam 0. With more than one MPI process only the canonical
 * S=1/2 Spin model (not general spin or SpinGC; not FullDiag; terms across
 * processes limited to Exchange and InterAll spin exchanges) is supported,
 * stored per process as a CsrMpi (mltply_csr_mpi.h). Otherwise, or when the
 * matrix does not fit under the memory limit on any process, every process
 * uses on-the-fly multiplication and says so on stdout (one INFO line).
 *
 * Memory limit per process: HPHI_MATVEC_CSR_MAX_MB (MB) if set, else half
 * of the physical memory of the node divided by the processes on it. If any
 * process exceeds it, all processes fall back.
 *
 * Environment variables for tests and diagnostics (not user options):
 * HPHI_MATVEC_CSR_SELFCHECK=1 runs MltplyCsrSelfCheck() after the build;
 * HPHI_MATVEC_CSR_TEST_FAIL_RANK=r makes the build on process r count as
 * failed (tests the agreement of the fallback over processes);
 * HPHI_MATVEC_CSR_DEBUG=1 prints per-process byte counts of the MPI build on
 * stderr (see mltply_csr_mpi.h).
 */

/**
 * If MatvecMode 1 is requested but the run is not eligible (symmetry basis,
 * CalcSpec, InputHam, Boost, time-dependent Hamiltonian, other CalcType; with
 * more than one process also FullDiag, other models, general spin, or terms
 * across processes that are not supported), print
 * an INFO line and set X->Def.iMatvecMode to 0. Called from main() before the
 * calculation paths split, and again by MltplyCsrSetup().
 */
void MltplyCsrCheckEligible(struct BindStruct *X);

/**
 * Build the stored matrix if X->Def.iMatvecMode == MATVECMODE_CSR and the
 * run is eligible. Call after diagonalcalc() and before the solver. Clobbers
 * the global v0 and v1 (makeHam() uses them) and zeroes them afterwards.
 * Returns 0 on success (stored or not), nonzero on a fatal error.
 */
int MltplyCsrSetup(struct BindStruct *X);

/**
 * 1 if a stored matrix of dimension i_max is in use, else 0. With more than
 * one process the answer is the same on every process (agreed at setup), and
 * a dimension that differs from the stored one stops the run on every
 * process (MPI_Abort) instead of sending one process to the on-the-fly path
 * while its partners wait in the stored product.
 */
int MltplyCsrActive(long unsigned int i_max);

/**
 * tmp_v0 += H tmp_v1 (1-based vectors) with the stored matrix; returns
 * <tmp_v1|H|tmp_v1>, the value mltply() leaves in X->Large.prdct.
 */
double complex MltplyCsrApply(double complex *tmp_v0, double complex *tmp_v1);

/**
 * Self-check (collective: every process calls it). Multiplies a random vector
 * (fixed seed, different on each process) by the stored matrix and, with the
 * stored matrix switched off for one call, by mltply()'s on-the-fly path.
 * Returns the maximum over all processes of |H v (stored) - H v (on the fly)|
 * and |prdct (stored) - prdct (on the fly)|. Leaves iMatvecMode, the stored
 * matrix and X->Large.prdct as they were. Returns 0, or nonzero on an
 * allocation or mltply() failure (the differences are then NaN).
 * Run by MltplyCsrSetup() when HPHI_MATVEC_CSR_SELFCHECK=1.
 */
int MltplyCsrSelfCheck(struct BindStruct *X, double *max_abs_diff, double *prdct_diff);

/** Free the stored matrix (safe if none). */
void MltplyCsrFree(void);

#endif /* HPHI_MLTPLY_CSR_H */
