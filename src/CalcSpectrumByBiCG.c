/* HPhi  -  Quantum Lattice Model Simulator */
/* Copyright (C) 2015 Takahiro Misawa, Kazuyoshi Yoshimi, Mitsuaki Kawamura, Youhei Yamaji, Synge Todo, Naoki Kawashima */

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
/**@file
@author Mitsuaki Kawamura (The University of Tokyo)
@brief  File for givinvg functions of calculating spectrum by Lanczos
*/
#include "Common.h"
#include "CalcSpectrumByLanczos.h"
#include "Lanczos_EigenValue.h"
#include "FileIO.h"
#include "wrapperMPI.h"
#include "common/setmemory.h"
#include "komega/komega.h"
#include "mltply.h"
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include <sys/stat.h>
#ifdef MPI
#include <mpi.h>
#endif

#define BICG_STATUS_NONFINITE 5
#define BICG_DIAG_SAMPLES 3
#define BICG_SPIKE_RATIO_WARN 1.0e3

typedef struct {
  double sum2;
  double sum_real;
  double sum_imag;
  double weighted_sum_real;
  double weighted_sum_imag;
  unsigned long nbad;
  int nsample;
  unsigned long sample_index[BICG_DIAG_SAMPLES];
  double sample_real[BICG_DIAG_SAMPLES];
  double sample_imag[BICG_DIAG_SAMPLES];
} BiCGVectorDiag;

static int IsFiniteComplex(double complex z) {
  return isfinite(creal(z)) && isfinite(cimag(z));
}

static void AnalyzeBiCGVector(const double complex *v, unsigned long n, BiCGVectorDiag *diag) {
  unsigned long i;
  diag->sum2 = 0.0;
  diag->sum_real = 0.0;
  diag->sum_imag = 0.0;
  diag->weighted_sum_real = 0.0;
  diag->weighted_sum_imag = 0.0;
  diag->nbad = 0;
  diag->nsample = 0;
  for (i = 0; i < n; i++) {
    const double real = creal(v[i]);
    const double imag = cimag(v[i]);
    if (IsFiniteComplex(v[i])) {
      const double weight = (double)(i + 1);
      diag->sum2 += real * real + imag * imag;
      diag->sum_real += real;
      diag->sum_imag += imag;
      diag->weighted_sum_real += weight * real;
      diag->weighted_sum_imag += weight * imag;
    } else {
      if (diag->nsample < BICG_DIAG_SAMPLES) {
        diag->sample_index[diag->nsample] = i + 1;
        diag->sample_real[diag->nsample] = real;
        diag->sample_imag[diag->nsample] = imag;
        diag->nsample++;
      }
      diag->nbad++;
    }
  }
}

static const char *BiCGStatusReason(int status) {
  switch (status) {
    case 0: return "converged";
    case 1: return "not converged";
    case 2: return "alpha breakdown";
    case 3: return "pi breakdown";
    case 4: return "rho breakdown";
    case BICG_STATUS_NONFINITE: return "non-finite detected";
    default: return "unknown";
  }
}

static const char *BiCGStageName(int stage) {
  switch (stage) {
    case 1: return "entered update";
    case 2: return "rho reduced";
    case 3: return "beta ready";
    case 4: return "seed matvecs ready";
    case 5: return "alpha denominator reduced";
    case 6: return "alpha ready";
    case 7: return "shifted-equation checks";
    case 8: return "shifted-equation checks passed";
    case 9: return "shifted equation updated";
    case 10: return "residual vectors updated";
    case 11: return "seed switch";
    case 12: return "seed switch complete";
    case 13: return "residual norm reduced";
    case 14: return "residual norm valid";
    case 15: return "update complete";
    default: return "not recorded";
  }
}

static void PrintBiCGScalarStageDiag(const int status[3]) {
  int stage, iter, seed;
  double complex value[KOMEGA_BICG_DIAG_VALUE_COUNT];
  komega_bicg_getdiag(&stage, &iter, &seed, value);
  fprintf(stderr,
          "BiCG scalar-stage diagnostic: rank=%d trigger_status=(%d,%d,%d) "
          "stage=%d [%s] iter=%d seed=%d "
          "rho_local=(%25.17e,%25.17e) rho_global=(%25.17e,%25.17e) "
          "beta=(%25.17e,%25.17e) "
          "alpha_inner_local=(%25.17e,%25.17e) "
          "alpha_inner_global=(%25.17e,%25.17e) "
          "alpha_denom=(%25.17e,%25.17e) "
          "alpha_old=(%25.17e,%25.17e) alpha=(%25.17e,%25.17e) "
          "residual_first=(%25.17e,%25.17e) "
          "shadow_residual_first=(%25.17e,%25.17e) "
          "resdot_local=(%25.17e,%25.17e) "
          "resdot_global=(%25.17e,%25.17e) "
          "z_seed=(%25.17e,%25.17e) pi_seed=(%25.17e,%25.17e)\n",
          myrank, status[0], status[1], status[2], stage, BiCGStageName(stage), iter, seed,
          creal(value[0]), cimag(value[0]), creal(value[1]), cimag(value[1]),
          creal(value[2]), cimag(value[2]), creal(value[3]), cimag(value[3]),
          creal(value[4]), cimag(value[4]), creal(value[5]), cimag(value[5]),
          creal(value[6]), cimag(value[6]), creal(value[7]), cimag(value[7]),
          creal(value[8]), cimag(value[8]), creal(value[9]), cimag(value[9]),
          creal(value[10]), cimag(value[10]), creal(value[11]), cimag(value[11]),
          creal(value[12]), cimag(value[12]), creal(value[13]), cimag(value[13]));
  fflush(stderr);
}

static void PrintBiCGIteration1Diag(
  const BiCGVectorDiag *v2_diag,
  const BiCGVectorDiag *v12_diag,
  int status0,
  int status1,
  int status2,
  double residual
) {
  int i;
  fprintf(stderr,
          "BiCG iteration-1 diagnostic: rank=%d trigger_status=(%d,%d,%d) "
          "iter1_residual=%25.17e "
          "v2_sum2=%25.17e v2_sum=(%25.17e,%25.17e) "
          "v2_weighted_sum=(%25.17e,%25.17e) v2_nbad=%lu "
          "Hv2_sum2=%25.17e Hv2_sum=(%25.17e,%25.17e) "
          "Hv2_weighted_sum=(%25.17e,%25.17e) Hv2_nbad=%lu\n",
          myrank, status0, status1, status2, residual,
          v2_diag->sum2, v2_diag->sum_real, v2_diag->sum_imag,
          v2_diag->weighted_sum_real, v2_diag->weighted_sum_imag, v2_diag->nbad,
          v12_diag->sum2, v12_diag->sum_real, v12_diag->sum_imag,
          v12_diag->weighted_sum_real, v12_diag->weighted_sum_imag, v12_diag->nbad);
  for (i = 0; i < v2_diag->nsample; i++) {
    fprintf(stderr,
            "BiCG iteration-1 non-finite sample: rank=%d vector=v2 sample=%d "
            "index=%lu value=(%25.17e,%25.17e)\n",
            myrank, i, v2_diag->sample_index[i],
            v2_diag->sample_real[i], v2_diag->sample_imag[i]);
  }
  for (i = 0; i < v12_diag->nsample; i++) {
    fprintf(stderr,
            "BiCG iteration-1 non-finite sample: rank=%d vector=Hv2 sample=%d "
            "index=%lu value=(%25.17e,%25.17e)\n",
            myrank, i, v12_diag->sample_index[i],
            v12_diag->sample_real[i], v12_diag->sample_imag[i]);
  }
  fflush(stderr);
}

static double BiCGResidualRatio(double residual, double initial_residual) {
  if (isfinite(residual) == FALSE || isfinite(initial_residual) == FALSE ||
      initial_residual <= 0.0) {
    return NAN;
  }
  return residual / initial_residual;
}

static void PrintBiCGStatusHeader(
  FILE *fp,
  const struct EDMainCalStruct *X,
  int nBra,
  int Nomega,
  const double complex *dcomega,
  double initial_residual
) {
  fprintf(fp, "# HPhi BiCG residual diagnostics\n");
  fprintf(fp, "# nproc=%d nthreads=%d mpi_batching=%s nBra=%d Nomega=%d idim_max=%lu Lanczos_max=%u threshold=%25.17e\n",
          nproc, nthreads, iFlgMPIBatch ? "ON" : "OFF", nBra, Nomega,
          X->Bind.Check.idim_max, X->Bind.Def.Lanczos_max, eps_Lanczos);
  fprintf(fp, "# omega_org=(%25.17e,%25.17e) omega_first=(%25.17e,%25.17e) omega_last=(%25.17e,%25.17e)\n",
          creal(X->Bind.Def.dcOmegaOrg), cimag(X->Bind.Def.dcOmegaOrg),
          creal(dcomega[0]), cimag(dcomega[0]),
          creal(dcomega[Nomega - 1]), cimag(dcomega[Nomega - 1]));
  fprintf(fp, "# initial_residual_2_norm=%25.17e spike_warning_ratio=%25.17e\n",
          initial_residual, BICG_SPIKE_RATIO_WARN);
  /* Komega status[2] is the 1-based seed index unless a shift-specific
     failure identifies another shift. The seed from getdiag is independent. */
  fprintf(fp, "# columns: iter status shift unshifted_resnorm initial_resnorm max_unshifted_resnorm ratio_to_initial first_spike_iter shifted_residual_max shifted_residual_min shifted_below_threshold shifted_nonfinite\n");
}

static void PrintBiCGStatusTrace(
  FILE *fp,
  int stp,
  const int status[3],
  double unshifted_residual,
  double initial_residual,
  double max_unshifted_residual,
  int first_spike_iter,
  int Nomega,
  const double *shifted_residual
) {
  int iomega;
  double ratio = BiCGResidualRatio(max_unshifted_residual, initial_residual);
  double shifted_max = NAN;
  double shifted_min = NAN;
  int n_below_threshold = 0;
  int n_nonfinite = 0;
  for (iomega = 0; iomega < Nomega; iomega++) {
    const double res = shifted_residual == NULL ? NAN : shifted_residual[iomega];
    if (isfinite(res) == FALSE) {
      n_nonfinite++;
      continue;
    }
    if (isfinite(shifted_max) == FALSE || res > shifted_max) shifted_max = res;
    if (isfinite(shifted_min) == FALSE || res < shifted_min) shifted_min = res;
    if (res < eps_Lanczos) n_below_threshold++;
  }
  fprintf(fp,
          "%7d %7d %7d %25.17e %25.17e %25.17e %25.17e %7d "
          "%25.17e %25.17e %7d %7d\n",
          stp, status[1], status[2], unshifted_residual,
          initial_residual, max_unshifted_residual, ratio, first_spike_iter,
          shifted_max, shifted_min, n_below_threshold, n_nonfinite);
}

static void PrintBiCGResidualSummary(
  FILE *stream,
  const char *prefix,
  int last_iter,
  const int status[3],
  double initial_residual,
  double max_unshifted_residual,
  int first_spike_iter
) {
  const double ratio = BiCGResidualRatio(max_unshifted_residual, initial_residual);
  fprintf(stream,
          "%sBiCG residual summary: last_iter=%d status=%d [%s] shift=%d "
          "initial_resnorm=%25.17e max_resnorm=%25.17e max_over_initial=%25.17e "
          "first_spike_iter=%d spike_warning_ratio=%25.17e\n",
          prefix, last_iter, status[1], BiCGStatusReason(status[1]), status[2],
          initial_residual, max_unshifted_residual, ratio, first_spike_iter,
          BICG_SPIKE_RATIO_WARN);
}
/* LAPACK tridiagonal solve with partial pivoting. */
extern void zgtsv_(const int *n, const int *nrhs, double complex *lower,
                   double complex *diag, double complex *upper,
                   double complex *rhs, const int *ldb, int *info);

/* In the residual basis R, (seed-H) R = R L diag(1/alpha) U up to the
 * last Krylov residual. L has subdiagonal -1, U has superdiagonal -beta,
 * and both have unit diagonal. For the coordinates c at a new z solve
 *   (z-seed) c + L y = e_1,   U c - diag(alpha) y = 0.
 * Interleaving c[j], y[j] makes this system tridiagonal without dividing
 * by intermediate shifted residual polynomials. */
static int ReplayBiCGSpectrum(int steps, const double complex *alpha,
    const double complex *beta, const double complex *projected, double complex seed,
    int Nomega, const double complex *omega, double complex *spectrum) {
  if (steps > INT_MAX / 2) {
    fprintf(stderr, "Error: too many saved BiCG steps for LAPACK.\n");
    return FALSE;
  }
  const int n = 2 * steps;
  const int nrhs = 1;
  double complex *work = calloc((size_t)n, 4 * sizeof(*work));
  if (work == NULL) {
    fprintf(stderr, "Error: could not allocate BiCG replay workspace for %d steps.\n", steps);
    return FALSE;
  }
  double complex *lower = work;
  double complex *diag = lower + n;
  double complex *upper = diag + n;
  double complex *rhs = upper + n;
  int ok = TRUE;
  for (int i = 0; i < Nomega; ++i) {
    const double complex shift = omega[i] - seed;
    if (!IsFiniteComplex(shift)) {
      fprintf(stderr, "Error: nonfinite BiCG replay shift at frequency %d.\n", i + 1);
      ok = FALSE;
      break;
    }
    for (int j = 0; j < steps; ++j) {
      const int k = 2 * j;
      diag[k] = shift;
      diag[k+1] = -alpha[j];
      upper[k] = lower[k] = 1.0;
      if (j > 0) {
        lower[k-1] = -1.0;
        upper[k-1] = -beta[j];
      }
      rhs[k] = rhs[k+1] = 0.0;
    }
    rhs[0] = 1.0;
    int info;
    zgtsv_(&n, &nrhs, lower, diag, upper, rhs, &n, &info);
    double complex value = 0.0;
    if (info == 0) {
      for (int j = 0; j < steps; ++j) value += projected[j] * rhs[2*j];
    }
    if (info != 0 || !IsFiniteComplex(value)) {
      fprintf(stderr, "Error: BiCG coefficient replay failed at frequency %d "
              "(%.17g %+.17gi, LAPACK info=%d).\n", i + 1, creal(omega[i]), cimag(omega[i]), info);
      ok = FALSE;
      break;
    }
    spectrum[i] = value;
  }
  free(work);
  return ok;
}

enum BiCGStart { BICG_INPUT_ERROR, BICG_ITERATE, BICG_REPLAYED, BICG_CONVERGED };

/** Number of the products with the Hamiltonian done by CalcSpectrumByBiCG() since the start
    of the program (two in each iteration). The same on all the processes. */
static unsigned long int nBiCGProduct = 0;

/** @return the number of the products with the Hamiltonian done so far by CalcSpectrumByBiCG() */
unsigned long int GetBiCGProductCount(void)
{
  return nBiCGProduct;
}

enum BiCGCheckpointFile { BICG_FILE_OPENED, BICG_FILE_ABSENT, BICG_FILE_UNREADABLE };

/* Open a BiCG checkpoint file in the output folder for reading and tell a file that
 * does not exist (ENOENT) from one that exists but cannot be used (permissions, a
 * directory of that name, I/O error): only the former may mean "no checkpoint".
 * With all_ranks == FALSE the file is opened as by fopenMPI (first process only).
 * The result is local: the caller reduces it over the processes before acting. */
static enum BiCGCheckpointFile OpenBiCGCheckpoint(const char *name, const char *mode,
    int all_ranks, FILE **fp) {
  char path[D_FileNameMax];
  struct stat info;
  int error = 0;
  *fp = NULL;
  if (snprintf(path, sizeof(path), "%s%s", cParentOutputFolder, name) >= (int)sizeof(path)) {
    error = ENAMETOOLONG;
  } else {
    errno = 0;
    *fp = all_ranks ? fopen(path, mode) : fopenMPI(path, mode);
    if (*fp == NULL) {
      error = errno;
      if (error == ENOENT) return BICG_FILE_ABSENT;
      if (error == 0) error = EIO;
    } else if ((all_ranks || myrank == 0) && stat(path, &info) == 0 && S_ISDIR(info.st_mode)) {
      /* fopen() for reading succeeds on a directory on some systems. */
      fclose(*fp);
      *fp = NULL;
      error = EISDIR;
    }
  }
  if (error == 0) return BICG_FILE_OPENED;
  fprintf(stderr, "Error: BiCG restart file %s exists but cannot be opened on rank %d: %s.\n",
          path, myrank, strerror(error));
  return BICG_FILE_UNREADABLE;
}

/* Return the saved step count, -1 when ALL rank files are absent, or -2 on
 * an incomplete/unreadable/malformed checkpoint. All ranks take the same error path. */
static int ReadBiCGRestartVectors(struct EDMainCalStruct *X,
    double complex *v2, double complex *v12, double complex *v4, double complex *v14) {
  char name[D_FileNameMax];
  FILE *fp = NULL;
  sprintf(name, cFileNameOutputRestartVec, X->Bind.Def.CDataFileHead, myrank);
  const enum BiCGCheckpointFile opened = OpenBiCGCheckpoint(name, "rb", TRUE, &fp);
  const int unreadable_ranks = SumMPI_i(opened == BICG_FILE_UNREADABLE);
  const int missing_ranks = SumMPI_i(opened == BICG_FILE_ABSENT);
  if (unreadable_ranks != 0 || missing_ranks != 0) {
    if (fp != NULL) fclose(fp);
    if (unreadable_ranks != 0) {
      fprintf(stdoutMPI, "Error: BiCG restart vectors exist but cannot be opened on %d MPI rank(s).\n",
              unreadable_ranks);
      return -2;
    }
    if (missing_ranks == nproc) return -1;
    fprintf(stdoutMPI, "Error: BiCG restart vectors are missing on some MPI ranks.\n");
    return -2;
  }
  int saved_steps = 0;
  unsigned long dim = 0;
  const size_t count = X->Bind.Check.idim_max + 1;
  int ok = fread(&saved_steps, sizeof(saved_steps), 1, fp) == 1 &&
           fread(&dim, sizeof(dim), 1, fp) == 1 &&
           dim == X->Bind.Check.idim_max && saved_steps != 0 && saved_steps != INT_MIN;
  if (ok) {
    ok = fread(v2, sizeof(*v2), count, fp) == count &&
         fread(v12, sizeof(*v12), count, fp) == count &&
         fread(v4, sizeof(*v4), count, fp) == count &&
         fread(v14, sizeof(*v14), count, fp) == count;
  }
  fclose(fp);
  if (SumMPI_i(!ok)) {
    fprintf(stdoutMPI, "Error: BiCG restart vector header/size is invalid or data are truncated.\n");
    return -2;
  }
  /* The solver returns a negative iteration count when it stops (converged or at the limit). */
  return abs(saved_steps);
}

/** Read saved BiCG coefficients for replay or continuation, or initialize a fresh solve. */
static enum BiCGStart ReadTMComponents_BiCG(
  struct EDMainCalStruct *X, double complex *v2, double complex *v4,
  double complex *v12, double complex *v14, int nBra, int Nomega,
  double complex *dcSpectrum, double complex *dcomega, int vector_steps
) {
  int comm = 0;
#ifdef MPI
  comm = MPI_Comm_c2f(MPI_COMM_WORLD);
#endif
  int idim_max2int = (int)X->Bind.Check.idim_max;
  int max_step = (int)X->Bind.Def.Lanczos_max;
  const int mode = X->Bind.Def.iFlgCalcSpec;
  FILE *fp = NULL;
  if (mode == RECALC_FROM_TMComponents || mode == RECALC_FROM_TMComponents_VEC ||
      mode == RECALC_INOUT_TMComponents_VEC) {
    char name[D_FileNameMax];
    sprintf(name, cFileNameTridiagonalMatrixComponents, X->Bind.Def.CDataFileHead);
    const enum BiCGCheckpointFile opened = OpenBiCGCheckpoint(name, "r", FALSE, &fp);
    const int unreadable = SumMPI_i(opened == BICG_FILE_UNREADABLE);
    if (unreadable != 0 || SumMPI_i(opened == BICG_FILE_ABSENT) != 0) {
      if (fp != NULL) fclose(fp);
      fp = NULL;
      if (unreadable != 0) {
        /* Not "no checkpoint": a start from scratch would ignore it, and CalcSpec 5 overwrite it. */
        fprintf(stdoutMPI, "Error: BiCG restart coefficients exist but cannot be opened.\n");
        return BICG_INPUT_ERROR;
      }
      if (mode == RECALC_FROM_TMComponents || vector_steps >= 0) {
        fprintf(stdoutMPI, "Error: BiCG restart coefficients are missing.\n");
        return BICG_INPUT_ERROR;
      }
      fprintf(stdoutMPI, "INFO: Files for the restart are not found.\n      Start from SCRATCH.\n");
    }
  }
  if (fp == NULL) {
    komega_bicg_init(&idim_max2int, &nBra, &Nomega, dcSpectrum, dcomega, &max_step, &eps_Lanczos, &comm);
    return BICG_ITERATE;
  }

  if (mode != RECALC_FROM_TMComponents && vector_steps < 0) {
    fprintf(stdoutMPI, "Error: BiCG restart vectors (%s%s_recalcvec_rank_*.dat) are missing although the "
            "coefficients (%s%s_TMComponents.dat) exist: start a resumable run with CalcSpec 3, or use "
            "CalcSpec 2 to replay the coefficients.\n",
            cParentOutputFolder, X->Bind.Def.CDataFileHead, cParentOutputFolder, X->Bind.Def.CDataFileHead);
    fclose(fp);
    return BICG_INPUT_ERROR;
  }

  char line[256];
  int steps;
  double sr, si;
  if (!fgetsMPI(line, sizeof(line), fp) || sscanf(line, "%d", &steps) != 1 || steps < 1 ||
      !fgetsMPI(line, sizeof(line), fp) || sscanf(line, "%lf %lf", &sr, &si) != 2 ||
      !isfinite(sr) || !isfinite(si)) {
    fprintf(stdoutMPI, "Error: invalid BiCG coefficient header.\n");
    fclose(fp);
    return BICG_INPUT_ERROR;
  }

  if (mode != RECALC_FROM_TMComponents && SumMPI_i(vector_steps != steps)) {
    fprintf(stdoutMPI, "Error: BiCG restart vector/coefficient step counts do not match.\n");
    fclose(fp);
    return BICG_INPUT_ERROR;
  }
  double complex seed = sr + I * si;
  double complex *alpha = malloc((size_t)steps * sizeof(*alpha));
  double complex *beta = malloc((size_t)steps * sizeof(*beta));
  double complex *projected = malloc((size_t)steps * sizeof(*projected));
  enum BiCGStart result = BICG_INPUT_ERROR;
  if (SumMPI_i(alpha == NULL || beta == NULL || projected == NULL)) {
    fprintf(stdoutMPI, "Error: could not allocate %d saved BiCG steps.\n", steps);
    goto cleanup;
  }
  for (int j = 0; j < steps; ++j) {
    double ar, ai, br, bi, rr, ri;
    if (!fgetsMPI(line, sizeof(line), fp) ||
        sscanf(line, "%lf %lf %lf %lf %lf %lf", &ar, &ai, &br, &bi, &rr, &ri) != 6 ||
        !isfinite(ar) || !isfinite(ai) || !isfinite(br) || !isfinite(bi) ||
        !isfinite(rr) || !isfinite(ri)) {
      fprintf(stdoutMPI, "Error: invalid saved BiCG coefficients at step %d.\n", j + 1);
      goto cleanup;
    }
    alpha[j] = ar + I * ai;
    beta[j] = br + I * bi;
    projected[j] = rr + I * ri;
  }

  if (mode == RECALC_FROM_TMComponents) {
    int ok = TRUE;
    if (myrank == 0) ok = ReplayBiCGSpectrum(steps, alpha, beta, projected, seed, Nomega, dcomega, dcSpectrum);
    if (BcastMPI_i(0, ok)) {
#ifdef MPI
      if (MPI_Bcast(dcSpectrum, Nomega, MPI_C_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD) != MPI_SUCCESS)
        exitMPI(-1);
#endif
      result = BICG_REPLAYED;
    }
  } else {
    int status[3];
    if (steps > INT_MAX - max_step) {
      fprintf(stdoutMPI, "Error: BiCG restart exceeds the maximum iteration count.\n");
      goto cleanup;
    }
    max_step += steps;
    komega_bicg_restart(&idim_max2int, &nBra, &Nomega, dcSpectrum, dcomega, &max_step, &eps_Lanczos, status,
                        &steps, &v2[1], &v12[1], &v4[1], &v14[1], alpha, beta, &seed, projected, &comm);
    if (status[1] >= 2) {
      /* Breakdown or non-finite restart data (the status is the same on all processes):
         do not iterate on a state the solver has rejected. */
      fprintf(stdoutMPI, "Error: BiCG restart data were rejected by the solver after %d saved steps "
                         "(status=%d: %s, shift=%d).\n",
              steps, status[1], BiCGStatusReason(status[1]), status[2]);
      komega_bicg_finalize();
      goto cleanup;
    }
    /* The solver judges the convergence of the restored state for the shifts of this
       run (the residual of the seed, the least converged shift, against the threshold)
       and has already put the solution of the saved iterations into dcSpectrum. One
       more update on a converged state is not harmless: on an exhausted Krylov space
       it divides by rho = 0. */
    result = (status[0] < 0 && status[1] == 0) ? BICG_CONVERGED : BICG_ITERATE;
  }

cleanup:
  fclose(fp);
  free(alpha);
  free(beta);
  free(projected);
  return result;
}
/* Report a failed step of the save on this process (stderr: any process may fail). */
static int BiCGSaveError(const char *what, const char *path) {
  fprintf(stderr, "Error: BiCG restart file %s: %s failed on rank %d: %s.\n",
          path, what, myrank, strerror(errno != 0 ? errno : EIO));
  return FALSE;
}

/* Write alpha, beta and the projected residual of the saved iterations to *path*
 * (first process only). *made* tells that the file was created. @return TRUE or FALSE */
static int WriteBiCGCoefficients(const char *path, int steps, int *made) {
  double complex z_seed;
  double complex *alpha = malloc((size_t)steps * sizeof(*alpha));
  double complex *beta = malloc((size_t)steps * sizeof(*beta));
  double complex *projected = malloc((size_t)steps * sizeof(*projected));
  FILE *fp = NULL;
  int ok = alpha != NULL && beta != NULL && projected != NULL;
  errno = ok ? 0 : ENOMEM;
  if (!ok) BiCGSaveError("allocation", path);
  if (ok) {
    komega_bicg_getcoef(alpha, beta, &z_seed, projected);
    errno = 0;
    fp = fopen(path, "w");
    if (fp == NULL) ok = BiCGSaveError("open", path);
  }
  if (ok) {
    *made = TRUE;
    ok = fprintf(fp, "%d \n", steps) > 0 &&
         fprintf(fp, "%.17g %.17g\n", creal(z_seed), cimag(z_seed)) > 0;
    for (int stp = 0; ok && stp < steps; stp++) {
      ok = fprintf(fp, "%25.16le %25.16le %25.16le %25.16le %25.16le %25.16le\n",
                   creal(alpha[stp]), cimag(alpha[stp]), creal(beta[stp]), cimag(beta[stp]),
                   creal(projected[stp]), cimag(projected[stp])) > 0;
    }
    if (!ok) BiCGSaveError("write", path);
  }
  /* A full disk is often reported only when the buffer is flushed. */
  if (fp != NULL) {
    errno = 0;
    if (fclose(fp) != 0 && ok) ok = BiCGSaveError("close", path);
  }
  free(alpha);
  free(beta);
  free(projected);
  return ok;
}

/* Write the residual vectors of this process to *path*. @return TRUE or FALSE */
static int WriteBiCGVectors(const char *path, int step_or_status, unsigned long int idim_max,
    const double complex *v2, const double complex *v12,
    const double complex *v4, const double complex *v14, int *made) {
  const size_t count = idim_max + 1;
  errno = 0;
  FILE *fp = fopen(path, "wb");
  if (fp == NULL) return BiCGSaveError("open", path);
  *made = TRUE;
  int ok = fwrite(&step_or_status, sizeof(step_or_status), 1, fp) == 1 &&
           fwrite(&idim_max, sizeof(idim_max), 1, fp) == 1 &&
           fwrite(v2, sizeof(*v2), count, fp) == count &&
           fwrite(v12, sizeof(*v12), count, fp) == count &&
           fwrite(v4, sizeof(*v4), count, fp) == count &&
           fwrite(v14, sizeof(*v14), count, fp) == count;
  if (!ok) BiCGSaveError("write", path);
  errno = 0;
  if (fclose(fp) != 0 && ok) ok = BiCGSaveError("close", path);
  return ok;
}

/** Save the coefficients (first process) and, with @p with_vectors, the residual vectors
 * (every process) of the current solver state.
 *
 * Every file is written under a temporary name and replaces the previous one only
 * after all the processes have written and closed theirs: when a save fails (full
 * disk, quota, no permission), the previous restart data stay as they were. The
 * renames themselves are done one file after another; a process killed between
 * them leaves coefficients and vectors of different saves, which a later CalcSpec
 * 4/5 rejects when their iteration counts differ.
 *
 * Collective: all the processes return the same value.
 * @return TRUE when everything is saved, FALSE otherwise (reported) */
static int SaveBiCGRestart(struct EDMainCalStruct *X, int step_or_status,
    const double complex *v2, const double complex *v12,
    const double complex *v4, const double complex *v14, int with_vectors) {
  char name[D_FileNameMax];
  char coef[D_FileNameMax], coef_tmp[D_FileNameMax], vec[D_FileNameMax], vec_tmp[D_FileNameMax];
  int coef_made = FALSE, vec_made = FALSE;
  int ok = TRUE;

  sprintf(name, cFileNameTridiagonalMatrixComponents, X->Bind.Def.CDataFileHead);
  if (snprintf(coef, sizeof(coef), "%s%s", cParentOutputFolder, name) >= (int)sizeof(coef) ||
      snprintf(coef_tmp, sizeof(coef_tmp), "%s.tmp", coef) >= (int)sizeof(coef_tmp)) ok = FALSE;
  sprintf(name, cFileNameOutputRestartVec, X->Bind.Def.CDataFileHead, myrank);
  if (snprintf(vec, sizeof(vec), "%s%s", cParentOutputFolder, name) >= (int)sizeof(vec) ||
      snprintf(vec_tmp, sizeof(vec_tmp), "%s.tmp", vec) >= (int)sizeof(vec_tmp)) ok = FALSE;
  if (!ok) fprintf(stderr, "Error: the name of a BiCG restart file is too long on rank %d.\n", myrank);

  if (ok && myrank == 0) ok = WriteBiCGCoefficients(coef_tmp, abs(step_or_status), &coef_made);
  if (ok && with_vectors)
    ok = WriteBiCGVectors(vec_tmp, step_or_status, X->Bind.Check.idim_max, v2, v12, v4, v14, &vec_made);

  int failed = SumMPI_i(!ok);
  int replaced = FALSE;
  if (failed == 0) {
    /* Nothing failed anywhere: put the new files in place. */
    if (myrank == 0) {
      errno = 0;
      if (rename(coef_tmp, coef) != 0) ok = BiCGSaveError("rename", coef);
      else coef_made = FALSE;
    }
    if (ok && with_vectors) {
      errno = 0;
      if (rename(vec_tmp, vec) != 0) ok = BiCGSaveError("rename", vec);
      else vec_made = FALSE;
    }
    failed = SumMPI_i(!ok);
    replaced = TRUE;
  }
  /* Only files created here are removed (remove() would also delete an empty directory). */
  if (coef_made) remove(coef_tmp);
  if (vec_made) remove(vec_tmp);
  if (failed != 0) {
    fprintf(stdoutMPI, "Error: BiCG restart data could not be saved (failure on %d MPI process(es)). %s\n",
            failed, replaced
            ? "Some files were already replaced: the restart data may be inconsistent."
            : "The previous restart data, if any, are unchanged.");
    fflush(stdoutMPI);
    return FALSE;
  }
  return TRUE;
}
/**@brief
Initialize Shadow Residual as a random vector (Experimental)
*/
void InitShadowRes(
  struct BindStruct *X,//!<[inout]
  double complex *v4//!<[out] [CheckList::idim_max] shadow residual vector
)
{

  long int iv;
  long unsigned int idim;
  int mythread;
  double dnorm;
  /*
  For DSFMT
  */
  long unsigned int u_long_i;
  dsfmt_t dsfmt;

  iv = X->Def.initial_iv;
#pragma omp parallel default(none) private(idim, u_long_i, mythread, dsfmt) \
              shared(v4, iv, X, nthreads, myrank)
  {
    /*
     Initialise MT
    */
#ifdef _OPENMP
    mythread = omp_get_thread_num();
#else
    mythread = 0;
#endif
    u_long_i = 123432 + labs(iv) + mythread + nthreads * myrank;
    dsfmt_init_gen_rand(&dsfmt, u_long_i);

#pragma omp for
    for (idim = 1; idim <= X->Check.idim_max; idim++)
      v4[idim] = 2.0*(dsfmt_genrand_close_open(&dsfmt) - 0.5)
               + 2.0*(dsfmt_genrand_close_open(&dsfmt) - 0.5)*I;
  }/*#pragma omp parallel*/

  dnorm = sqrt(creal(VecProdMPI(X->Check.idim_max, v4, v4)));
#pragma omp parallel for default(none) shared(X,v4,dnorm) private(idim)
  for (idim = 1; idim <= X->Check.idim_max; idim++) v4[idim] /= dnorm;

}/*void InitShadowRes*/
/** 
 * @brief A main function to calculate spectrum by BiCG method
 * In this function, the @f$K\omega@f$ library is used.
 * The detailed procedure is written in the document of @f$K\omega@f$.
 * https://issp-center-dev.github.io/Komega/library/en/_build/html/komega_workflow_en.html#the-schematic-workflow-of-shifted-bicg-library
 * 
 * @retval 0 normally finished
 * @retval -1 error
 *
 * @author Mitsuaki Kawamura (The University of Tokyo)
 * 
 */
int CalcSpectrumByBiCG(
  struct EDMainCalStruct *X,//!<[inout]
  double complex *vrhs,//!<[in] [CheckList::idim_max] Right hand side vector, excited (ket) state A|phi>.
  double complex **vlhs_Bra,//!<[in] [nBra][CheckList::idim_max] Left (bra) states B_b|phi>, projection <B_b phi|r>. Pass {vrhs} for the diagonal G_AA.
  int nBra,//!<[in] Number of left (bra) vectors. One BiCG solve yields the spectrum for every bra (Komega nl projections).
  double complex *v2,//!<[inout] [CheckList::idim_max] Work space for residual vector @f${\bf r}@f$
  double complex *v4,//!<[inout] [CheckList::idim_max] Work space for shadow residual vector @f${\bf {\tilde r}}@f$
  int Nomega,//!<[in] Number of Frequencies
  double complex *dcSpectrum,//!<[out] [nBra*Nomega] Spectrum, Fortran layout x(nBra, Nomega): dcSpectrum[iomega*nBra + ibra]
  double complex *dcomega//!<[in] [Nomega] Frequency
)
{
  unsigned long int idim;
  FILE *fp, *fp_status;
  int iret, ibra;
  int vector_steps = -1;
  double complex *v12, *v14, *res_proj;
  int stp, status[3], iomega;
  double *resz;
  double initial_residual_sq;
  int ran_bicg_loop = FALSE;
  int bicg_failed = FALSE;
  double final_shifted_max_residual = 0.0;
  double initial_residual = 0.0;
  double max_unshifted_residual = 0.0;
  int first_spike_iter = 0;
  int force_iter1_diag = FALSE;
  BiCGVectorDiag iter1_v2_diag, iter1_v12_diag;
  int have_iter1_diag = FALSE;
  int iter1_diag_printed = FALSE;
  int scalar_stage_diag_printed = FALSE;
  double iter1_residual = NAN;

  fprintf(stdoutMPI, "#####  Spectrum calculation with BiCG  #####\n\n");
  status[0] = 0;
  status[1] = 0;
  status[2] = 0;
  {
    const char *diag_env = getenv("HPHI_BICG_DIAG_ITER1");
    force_iter1_diag = (diag_env != NULL && atoi(diag_env) != 0);
  }
  /* Defense in depth (independent of the top-level SpectrumNumBra validation): the
     tridiagonal-component restart format stores ONE projected residual stream per BiCG step,
     so multi-bra (nBra>1) is only valid for CalcSpec=Normal. Fail hard before touching any
     restart buffer or file rather than under-allocating res_save by a factor of nBra. */
  if (nBra > 1 && X->Bind.Def.iFlgCalcSpec != RECALC_NOT) {
    fprintf(stderr, "Error: multi-bra BiCG (SpectrumNumBra>1) supports only CalcSpec=\"Normal\" "
                    "(no restart/recalc); the restart format carries one residual stream per step.\n");
    return FALSE;
  }
  /* Komega takes the local dimension as a C int. Refuse a dimension beyond its range
     instead of passing a truncated value; the decision is reduced over the processes
     so that all of them return together. */
  if (SumMPI_i(X->Bind.Check.idim_max > (unsigned long int)INT_MAX) != 0) {
    fprintf(stdoutMPI, "Error: the dimension per process (%lu on this process) exceeds INT_MAX=%d, "
                       "the limit of the shifted BiCG solver. Use more MPI processes.\n",
            X->Bind.Check.idim_max, INT_MAX);
    return FALSE;
  }
  /**
  <ul>
  <li>Malloc vector for old residual vector (@f${\bf r}_{\rm old}@f$)
  and old shadow residual vector (@f${\bf {\tilde r}}_{\rm old}@f$).</li>
  */
  v12 = (double complex*)malloc((X->Bind.Check.idim_max + 1) * sizeof(double complex));
  v14 = (double complex*)malloc((X->Bind.Check.idim_max + 1) * sizeof(double complex));
  resz = (double*)malloc(Nomega * sizeof(double));
  /* One projected residual per bra; Komega advances all nBra spectra from a single solve. */
  res_proj = (double complex*)malloc(nBra * sizeof(double complex));
  if (v12 == NULL || v14 == NULL || resz == NULL || res_proj == NULL) {
    fprintf(stderr, "Error: out of memory in CalcSpectrumByBiCG (nBra=%d, Nomega=%d).\n", nBra, Nomega);
    free(v12); free(v14); free(resz); free(res_proj);
    return FALSE;
  }
  /**
  <li>Set initial result vector(+shadow result vector)
  Read residual vectors if restart</li>
  */
  if (X->Bind.Def.iFlgCalcSpec == RECALC_FROM_TMComponents_VEC ||
      X->Bind.Def.iFlgCalcSpec == RECALC_INOUT_TMComponents_VEC) {
    fprintf(stdoutMPI, "  Start: Input vectors for recalculation.\n");
    TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_InputSpectrumRecalcvecStart, "a");

    vector_steps = ReadBiCGRestartVectors(X, v2, v12, v4, v14);
    if (vector_steps == -2) {
      free(v12); free(v14); free(resz); free(res_proj);
      return FALSE;
    }
    TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_InputSpectrumRecalcvecEnd, "a");
  }
  if (vector_steps < 0) {
#pragma omp parallel for default(none) shared(v2,v4,vrhs,X) private(idim)
    for (idim = 1; idim <= X->Bind.Check.idim_max; idim++) {
      v2[idim] = vrhs[idim];
      v4[idim] = vrhs[idim];
    }
  }
  /**
  <li>Input @f$\alpha, \beta@f$, projected residual, or start from scratch</li>
  */
  enum BiCGStart start = ReadTMComponents_BiCG(X, v2, v4, v12, v14, nBra, Nomega, dcSpectrum, dcomega, vector_steps);
  if (start == BICG_CONVERGED) {
    /* Nothing to iterate and nothing new to save: CalcSpec 5 would write the same
       iterations again, so the restart files are left as they are (as with 4). */
    fprintf(stdoutMPI, "  INFO: The BiCG restart data are already converged (%d iterations). "
                       "No further iteration; the restart files are not changed.\n\n", vector_steps);
    komega_bicg_finalize();
  }
  if (start != BICG_ITERATE) {
    free(resz);
    free(res_proj);
    free(v12);
    free(v14);
    return start == BICG_REPLAYED || start == BICG_CONVERGED;
  }
  initial_residual_sq = creal(VecProdMPI(X->Bind.Check.idim_max, v2, v2));
  if (isfinite(initial_residual_sq) == TRUE && initial_residual_sq >= 0.0) {
    initial_residual = sqrt(initial_residual_sq);
  } else {
    initial_residual = NAN;
  }
  max_unshifted_residual = initial_residual;
  /**
  <li>@b DO BiCG loop</li>
  <ul>
  */
  fprintf(stdoutMPI, "    Start: Calculate tridiagonal matrix components.\n");
  TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_GetTridiagonalStart, "a");
  fprintf(stdoutMPI, "\n  Iteration     Status    Shift     Residual-2-Norm\n");
  childfopenMPI("residual.dat", "w", &fp);
  childfopenMPI("bicg_status.dat", "w", &fp_status);
  PrintBiCGStatusHeader(fp_status, X, nBra, Nomega, dcomega, initial_residual);
  fflush(fp_status);

  for (stp = 1; stp <= X->Bind.Def.Lanczos_max; stp++) {
    ran_bicg_loop = TRUE;
    const int has_local_residual = X->Bind.Check.idim_max > 0;
    double unshifted_residual = NAN;
    if (stp == 1) {
      /* Capture the input before the first matvec so a later finite-valued
         breakdown can distinguish a bad excitation vector from a bad H|r>. */
      AnalyzeBiCGVector(&v2[1], X->Bind.Check.idim_max, &iter1_v2_diag);
    }
    /**
    <li>@f${\bf v}_{2}={\hat H}{\bf v}_{12}, {\bf v}_{4}={\hat H}{\bf v}_{14}@f$,
    where @f${\bf v}_{12}, {\bf v}_{14}@f$ are old (shadow) residual vector.</li>
    */
#pragma omp parallel for default(none) shared(X,v12,v14) private(idim)
    for (idim = 1; idim <= X->Bind.Check.idim_max; idim++) {
      v12[idim] = 0.0;
      v14[idim] = 0.0;
    }
    iret = mltply(&X->Bind, v12, v2);
    if (iret == -1){
      return FALSE;
    }
    iret = mltply(&X->Bind, v14, v4);
    if (iret == -1) return FALSE;
    nBiCGProduct += 2;

    if (stp == 1) {
      AnalyzeBiCGVector(&v12[1], X->Bind.Check.idim_max, &iter1_v12_diag);
      have_iter1_diag = TRUE;
    }

    for (ibra = 0; ibra < nBra; ibra++)
      res_proj[ibra] = VecProdMPI(X->Bind.Check.idim_max, vlhs_Bra[ibra], v2);
    /**
    <li>Update projected result vector dcSpectrum (all nBra spectra at once).</li>
    */

    komega_bicg_update(&v12[1], &v2[1], &v14[1], &v4[1], dcSpectrum, res_proj, status);
    if (status[1] >= 2) {
      PrintBiCGScalarStageDiag(status);
      scalar_stage_diag_printed = TRUE;
    }
    /* Komega writes the norm into v12 only after a completed update. */
    if (has_local_residual && status[1] < 2) unshifted_residual = creal(v12[1]);
    if (stp == 1) iter1_residual = unshifted_residual;

    if (stp == 1 && have_iter1_diag == TRUE) {
      const int iter1_nonfinite =
        status[1] == BICG_STATUS_NONFINITE ||
        (has_local_residual && IsFiniteComplex(v12[1]) == FALSE);
      if (iter1_nonfinite) {
        if (status[0] >= 0) status[0] = -stp;
        if (status[1] == 0) status[1] = BICG_STATUS_NONFINITE;
      }
      if (iter1_nonfinite || force_iter1_diag) {
        PrintBiCGIteration1Diag(&iter1_v2_diag, &iter1_v12_diag,
          status[0], status[1], status[2], unshifted_residual);
        iter1_diag_printed = TRUE;
      }
    }

    if (status[1] < 2) {
      komega_bicg_getresidual(resz);
    } else {
      for (iomega = 0; iomega < Nomega; iomega++) resz[iomega] = NAN;
    }

    if (isfinite(unshifted_residual) == TRUE) {
      if (isfinite(max_unshifted_residual) == FALSE ||
          unshifted_residual > max_unshifted_residual) {
        max_unshifted_residual = unshifted_residual;
      }
      if (first_spike_iter == 0 &&
          BiCGResidualRatio(unshifted_residual, initial_residual) > BICG_SPIKE_RATIO_WARN) {
        first_spike_iter = stp;
      }
    }
    PrintBiCGStatusTrace(fp_status, stp, status, unshifted_residual, initial_residual,
                         max_unshifted_residual, first_spike_iter, Nomega, resz);
    fflush(fp_status);

    /**
    <li>Output residuals at each frequency for some analysis.  Keep the
    historical 10-step cadence, and add the first spike/final iteration so
    rare failures carry the decisive per-frequency values without making
    large production spectrum runs write Lanczos_max*Nomega lines.</li>
    */
    if (stp % 10 == 0 || status[0] < 0 || first_spike_iter == stp) {
      for (iomega = 0; iomega < Nomega; iomega++) {
        /* Report the first bra's spectrum as a representative trace; resz is per-frequency. */
        fprintf(fp, "%7i %20.10e %20.10e %20.10e %20.10e\n",
          stp, creal(dcomega[iomega]),
          creal(dcSpectrum[iomega*nBra]), cimag(dcSpectrum[iomega*nBra]),
          resz[iomega]);
      }
      fprintf(fp, "\n");
      fflush(fp);
    }

    fprintf(stdoutMPI, "  %9d  %9d %8d %25.15e\n", abs(status[0]), status[1], status[2], unshifted_residual);
    if (status[0] < 0) break;
  }/*for (stp = 0; stp <= X->Bind.Def.Lanczos_max; stp++)*/
  if (ran_bicg_loop == TRUE) {
    PrintBiCGResidualSummary(fp_status, "# ", abs(status[0]), status, initial_residual,
                             max_unshifted_residual, first_spike_iter);
  }
  fclose(fp);
  fclose(fp_status);
  if (ran_bicg_loop == TRUE) {
    PrintBiCGResidualSummary(stdoutMPI, "  ", abs(status[0]), status, initial_residual,
                             max_unshifted_residual, first_spike_iter);
    if (first_spike_iter > 0) {
      fprintf(stdoutMPI,
              "  WARNING: BiCG residual spike exceeded %.1e times the initial residual "
              "at iteration %d. See bicg_status.dat and residual.dat for diagnostics.\n",
              BICG_SPIKE_RATIO_WARN, first_spike_iter);
    }
  }
  if (ran_bicg_loop == TRUE && (status[0] >= 0 || status[1] != 0)) {
    bicg_failed = TRUE;
    if (status[1] >= 2) {
      final_shifted_max_residual = NAN;
    } else {
      final_shifted_max_residual = 0.0;
      komega_bicg_getresidual(resz);
      for (iomega = 0; iomega < Nomega; iomega++) {
        if (isfinite(resz[iomega]) == FALSE) {
          final_shifted_max_residual = resz[iomega];
          break;
        }
        if (resz[iomega] > final_shifted_max_residual) final_shifted_max_residual = resz[iomega];
      }
    }
  }
  /* A finite but incorrect first matvec can fail only on a later BiCG step.
     Preserve the iteration-1 per-rank fingerprints for every failed solve,
     not only for failures that are already non-finite at iteration 1. */
  if (bicg_failed == TRUE && have_iter1_diag == TRUE && iter1_diag_printed == FALSE) {
    PrintBiCGIteration1Diag(&iter1_v2_diag, &iter1_v12_diag,
      status[0], status[1], status[2], iter1_residual);
  }
  if (bicg_failed == TRUE && status[1] >= 2 && scalar_stage_diag_printed == FALSE) {
    PrintBiCGScalarStageDiag(status);
  }
  /**
  </ul>
  <li>@b END @b DO BiCG loop</li>
  */
  fprintf(stdoutMPI, "    End:   Calculate tridiagonal matrix components.\n\n");
  TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_GetTridiagonalEnd, "a");

  if (bicg_failed == TRUE && status[1] >= 2) {
    fprintf(stderr,
      "Error: BiCG spectrum did not finish successfully within Lanczos_max=%u "
      "(last iteration=%d, status=%d [%s], shift=%d, max residual=%25.15e).\n",
      X->Bind.Def.Lanczos_max, abs(status[0]), status[1],
      BiCGStatusReason(status[1]), status[2], final_shifted_max_residual);
    komega_bicg_finalize();
    free(resz);
    free(res_proj);
    free(v12);
    free(v14);
    return FALSE;
  }

  /**
  <li>Save @f$\alpha, \beta@f$, projected residual, and the vectors for recalculation</li>
  </ul>
  */
  /* The tridiagonal-component restart file stores ONE projected residual per step
     (komega_bicg_getcoef copies r_l_save(nl,step)); its writer is hard-coded to nl=1.
     Multi-bra (nBra>1) is Normal-only and does not support restart/recalc, so skip it
     rather than overrun the nl=1-sized buffer. */
  if (X->Bind.Def.iFlgCalcSpec != RECALC_FROM_TMComponents &&
      X->Bind.Def.iFlgCalcSpec != RECALC_FROM_TMComponents_VEC && nBra == 1) {
    const int with_vectors = X->Bind.Def.iFlgCalcSpec == RECALC_OUTPUT_TMComponents_VEC ||
                             X->Bind.Def.iFlgCalcSpec == RECALC_INOUT_TMComponents_VEC;
    if (with_vectors) {
      fprintf(stdoutMPI, "    Start: Output vectors for recalculation.\n");
      TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_OutputSpectrumRecalcvecStart, "a");
      komega_bicg_getvec(&v12[1], &v14[1]);
    }
    /* A failed save is an error also for a converged calculation: no spectrum is
       written for a run that did not leave the restart data it was asked for. */
    if (SaveBiCGRestart(X, status[0], v2, v12, v4, v14, with_vectors) != TRUE) {
      komega_bicg_finalize();
      free(resz);
      free(res_proj);
      free(v12);
      free(v14);
      return FALSE;
    }
    if (with_vectors) {
      fprintf(stdoutMPI, "    End:   Output vectors for recalculation.\n");
      TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_OutputSpectrumRecalcvecEnd, "a");
    }
  }

  if (bicg_failed == TRUE) {
    fprintf(stderr,
      "Error: BiCG spectrum did not finish successfully within Lanczos_max=%u "
      "(last iteration=%d, status=%d [%s], shift=%d, max residual=%25.15e).\n",
      X->Bind.Def.Lanczos_max, abs(status[0]), status[1],
      BiCGStatusReason(status[1]), status[2], final_shifted_max_residual);
    komega_bicg_finalize();
    free(resz);
    free(res_proj);
    free(v12);
    free(v14);
    return FALSE;
  }

  komega_bicg_finalize();

  free(resz);
  free(res_proj);
  free(v12);
  free(v14);
  return TRUE;
}/*int CalcSpectrumByBiCG*/
