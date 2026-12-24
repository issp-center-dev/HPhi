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
#include "Common.h"
#include "CalcSpectrumByKPM.h"
#include "FileIO.h"
#include "log.h"
#include "wrapperMPI.h"
#include "common/setmemory.h"
#include "komega/komega.h"
#include "mltply.h"
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <sys/stat.h>
#ifdef MPI
#include <mpi.h>
#endif
/**
 * @file   CalcSpectrumByKPM.c
 *
 * @brief  Dynamical Green's function by the kernel polynomial method (KPM):
 *         Chebyshev moments @f$\mu_n = \langle B\phi|T_n({\tilde H})|A\phi\rangle@f$
 *         with the routines komega_kpm_* of the bundled @f$K\omega@f$ library.
 */

/** Largest number of the Lanczos steps of the estimate of the spectral bounds. */
#define KPM_BOUND_MAXSTEP 300
/** Smallest number of the Lanczos steps before the estimate may be accepted. */
#define KPM_BOUND_MINSTEP 20
/** The extreme Ritz values are compared with those of this many steps before. */
#define KPM_BOUND_LAG 10
/** They are taken as converged when both moved by less than this fraction of their distance. */
#define KPM_BOUND_TOL 1.0e-3
/** The estimated interval is widened by this fraction of its width on each side. */
#define KPM_BOUND_PAD 0.05
/** The same when the estimate did not converge in KPM_BOUND_MAXSTEP steps. */
#define KPM_BOUND_PAD_UNCONVERGED 0.2

void dstev_(const char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);

/// \brief Scaling of the energy, a = (emax - emin) (1 + margin) / 2 and
///        b = (emax + emin) / 2, with the same expressions and the same
///        conditions as komega_kpm_scale() of the library.
///
/// The only place where an interval is accepted: the values of ModPara, those
/// of a file of moments and the automatic estimate all pass through it, so
/// that an interval which is stored or used is one the library accepts.
/// \retval TRUE emin < emax and margin >= 0 are finite, a > 0, and a, 2 / a and 2 b / a are finite
/// \retval FALSE otherwise (a and b are not set)
static int KPMScale(double emin, double emax, double margin, double *a, double *b)
{
  double a0, b0;
  if (!isfinite(emin) || !isfinite(emax) || !isfinite(margin)) return FALSE;
  if (!(emin < emax) || !(margin >= 0.0)) return FALSE;
  /* (halved first: emax - emin can overflow) */
  a0 = (0.5 * emax - 0.5 * emin) * (1.0 + margin);
  b0 = 0.5 * emax + 0.5 * emin;
  if (!(a0 > 0.0) || !isfinite(a0)) return FALSE;
  if (!isfinite(2.0 / a0) || !isfinite(2.0 * (b0 / a0))) return FALSE;
  if (a != NULL) *a = a0;
  if (b != NULL) *b = b0;
  return TRUE;
}/*static int KPMScale*/

/// \brief Make n doubles the same on all the processes: those of the first one.
///
/// The numbers on which the processes decide to stop or to go on come from
/// reductions and should already be equal; the decisions must not rely on it.
static void BcastRoot_d(double *val, int n)
{
#ifdef MPI
  if (MPI_Bcast(val, n, MPI_DOUBLE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#else
  (void)val; (void)n;
#endif
}/*static void BcastRoot_d*/

/// \brief KPM mode: validate the KPM* parameters of ModPara and the
///        combination with the other spectrum options.
///
/// Called on every process with the same input, so that all of them take the
/// same decision.
/// \param X [in] Parameters read from ModPara and CalcMod.
/// \retval TRUE the parameters are valid.
/// \retval FALSE an invalid parameter or an unsupported combination (already reported).
int SetupKPM(struct DefineList *X)
{
  if (X->iKPMNumMoment < 2) {
    fprintf(stderr, "Error: KPMNumMoment must be >= 2 (got %d).\n", X->iKPMNumMoment);
    return FALSE;
  }
  if (X->iKPMKernel < 0 || X->iKPMKernel > 2) {
    fprintf(stderr, "Error: KPMKernel must be 0 (none), 1 (Jackson) or 2 (Lorentz) (got %d).\n", X->iKPMKernel);
    return FALSE;
  }
  if (!(X->dKPMLambda > 0.0) || !isfinite(X->dKPMLambda)) {
    fprintf(stderr, "Error: KPMLambda must be a positive number (got %g).\n", X->dKPMLambda);
    return FALSE;
  }
  if (!(X->dKPMMargin >= 0.0) || !isfinite(X->dKPMMargin)) {
    fprintf(stderr, "Error: KPMMargin must be a non-negative number (got %g).\n", X->dKPMMargin);
    return FALSE;
  }
  if (X->iFlgKPMEmin != X->iFlgKPMEmax) {
    fprintf(stderr, "Error: KPMEmin and KPMEmax must be given together (or neither of them).\n");
    return FALSE;
  }
  if (X->iFlgKPMEmin == TRUE &&
      (!isfinite(X->dKPMEmin) || !isfinite(X->dKPMEmax) || !(X->dKPMEmin < X->dKPMEmax))) {
    fprintf(stderr, "Error: KPMEmin < KPMEmax is required (got %g and %g).\n", X->dKPMEmin, X->dKPMEmax);
    return FALSE;
  }
  /* The scaled interval must be usable: with the given bounds, or (when they
     are estimated later, or not needed) at least with the margin alone. */
  if (KPMScale(X->iFlgKPMEmin == TRUE ? X->dKPMEmin : -1.0,
               X->iFlgKPMEmin == TRUE ? X->dKPMEmax : 1.0, X->dKPMMargin, NULL, NULL) != TRUE) {
    fprintf(stderr, "Error: KPMEmin, KPMEmax and KPMMargin do not give a usable scale: the half-width "
                    "(KPMEmax - KPMEmin) (1 + KPMMargin) / 2 must be positive and finite, "
                    "and so must its inverse.\n");
    return FALSE;
  }
  if (X->iSSNumQuad != 0) {
    fprintf(stderr, "Error: the KPM mode (KPMNumMoment>0) and the Sakurai-Sugiura mode (SSNumQuad>0) "
                    "cannot be used together.\n");
    return FALSE;
  }
  if (X->iSpectrumLoopExct > 0 || X->iSpectrumNumOp > 1 || X->iSpectrumNumBra > 1) {
    fprintf(stderr, "Error: the KPM mode (KPMNumMoment>0) does not support "
                    "SpectrumLoopExct>0, SpectrumNumOp>1 or SpectrumNumBra>1.\n");
    return FALSE;
  }
  if (X->iCalcType != CG) {
    fprintf(stderr, "Error: the KPM mode (KPMNumMoment>0) requires method=\"CG\".\n");
    return FALSE;
  }
  if (X->iFlgCalcSpec != RECALC_NOT && X->iFlgCalcSpec != RECALC_FROM_TMComponents) {
    fprintf(stderr, "Error: the KPM mode (KPMNumMoment>0) supports only CalcSpec = 1 (the moments are computed "
                    "and saved) and CalcSpec = 2 (the spectrum is recomputed from the saved moments): "
                    "a calculation of the moments cannot be continued.\n");
    return FALSE;
  }
  if (X->iFlgCalcSpec == RECALC_FROM_TMComponents &&
      (X->NSingleExcitationOperatorBra > 0 || X->NPairExcitationOperatorBra > 0)) {
    /* (the generic check of CalcSpectrum() would refuse it with a message about BiCG) */
    fprintf(stderr, "Error: in the KPM mode, CalcSpec = 2 must not be combined with SingleExcitationBra / "
                    "PairExcitationBra: the saved moments already are those of the bra and the ket "
                    "of the first run. Remove the bra operators from the namelist.\n");
    return FALSE;
  }
  return TRUE;
}/*int SetupKPM*/

/// \brief Extreme eigenvalues of the tridiagonal matrix (alpha[0..n-1], beta[0..n-2]).
/// \retval 0 success; otherwise the info of LAPACK (or -1: out of memory).
static int RitzExtremes(int n, const double *alpha, const double *beta, double *work,
                        double *tmin, double *tmax)
{
  /* work: [n] diagonal, [n] off-diagonal, [2n] work of dstev */
  int info = 0, ldz = 1, nn = n;
  double zdummy = 0.0;
  memcpy(work, alpha, (size_t)n * sizeof(double));
  if (n > 1) memcpy(work + n, beta, (size_t)(n - 1) * sizeof(double));
  dstev_("N", &nn, work, work + n, &zdummy, &ldz, work + 2 * n, &info);
  if (info != 0) return info;
  *tmin = work[0];
  *tmax = work[n - 1];
  return 0;
}/*static int RitzExtremes*/

/// \brief Estimate of the smallest and the largest eigenvalue of the
///        Hamiltonian in the sector of the excited state, by the Lanczos
///        method started from a random vector.
///
/// The Chebyshev recursion diverges if an eigenvalue is outside the interval,
/// also one to which the excited state has no weight (rounding errors bring
/// it in), so that the bounds must hold for the whole sector: this is why the
/// start vector is random and not the excited state. The extreme Ritz values
/// lie inside the spectrum; they are taken when they have stopped moving and
/// the interval is then widened by ::KPM_BOUND_PAD of its width on each side.
/// This is an estimate, not a proof: komega_kpm_update() still stops the
/// calculation if the Chebyshev vectors grow.
///
/// Every decision (failure, convergence, exhausted Krylov space) is taken by
/// the first process and broadcast, and so are the Lanczos coefficients and
/// the resulting interval: no process can leave the loop while another one
/// enters the next product.
/// \param X [in,out]
/// \param q0,q1,w [out] work vectors [idim_max+1]
/// \param emin,emax [out] the widened interval
/// \retval TRUE success
/// \retval FALSE a product failed, or NaN / Inf appeared (already reported)
static int EstimateBounds(
  struct EDMainCalStruct *X,
  double complex *q0,
  double complex *q1,
  double complex *w,
  double *emin,
  double *emax)
{
  const unsigned long int i_max = X->Bind.Check.idim_max;
  unsigned long int idim;
  double alpha[KPM_BOUND_MAXSTEP], beta[KPM_BOUND_MAXSTEP];
  double tmin_hist[KPM_BOUND_MAXSTEP], tmax_hist[KPM_BOUND_MAXSTEP];
  double work[4 * KPM_BOUND_MAXSTEP];
  double dnorm, tmin = 0.0, tmax = 0.0, width, pad, scale = 0.0;
  double complex *qtmp;
  int step, nstep = 0, converged = FALSE, exhausted = FALSE, iret;
  dsfmt_t dsfmt;

  /* A random start vector. Its sequence depends on the number of the
     processes (each of them draws its own part). */
  dsfmt_init_gen_rand(&dsfmt, (uint32_t)(8191 + 127 * (unsigned long int)myrank
                                         + (unsigned long int)labs(X->Bind.Def.initial_iv)));
  q0[0] = 0.0; q1[0] = 0.0; w[0] = 0.0;
  for (idim = 1; idim <= i_max; idim++) {
    q1[idim] = 2.0 * (dsfmt_genrand_close_open(&dsfmt) - 0.5)
             + 2.0 * (dsfmt_genrand_close_open(&dsfmt) - 0.5) * I;
    q0[idim] = 0.0;
  }
  dnorm = NormMPI_dc(i_max, q1);
  BcastRoot_d(&dnorm, 1);
  if (BcastMPI_i(0, !(dnorm > 0.0) || !isfinite(dnorm)) != 0) {
    fprintf(stdoutMPI, "Error: KPM: cannot make a start vector for the estimate of the spectral bounds.\n");
    return FALSE;
  }
#pragma omp parallel for default(none) shared(q1) firstprivate(i_max, dnorm) private(idim)
  for (idim = 1; idim <= i_max; idim++) q1[idim] /= dnorm;

  for (step = 0; step < KPM_BOUND_MAXSTEP; step++) {
    double ab[2], a, b, bprev = (step > 0) ? beta[step - 1] : 0.0;
    int decision; /* 0 go on, 1 converged, 2 exhausted, -1 NaN / Inf, -2 LAPACK */
#pragma omp parallel for default(none) shared(w) firstprivate(i_max) private(idim)
    for (idim = 1; idim <= i_max; idim++) w[idim] = 0.0;
    iret = mltply(&X->Bind, w, q1);
    if (SumMPI_i(iret != 0) != 0) {
      fprintf(stdoutMPI, "Error: KPM: the product with the Hamiltonian failed.\n");
      return FALSE;
    }
    a = creal(VecProdMPI(i_max, q1, w));
    BcastRoot_d(&a, 1);
#pragma omp parallel for default(none) shared(w, q0, q1) firstprivate(i_max, a, bprev) private(idim)
    for (idim = 1; idim <= i_max; idim++) w[idim] -= a * q1[idim] + bprev * q0[idim];
    b = NormMPI_dc(i_max, w);
    ab[0] = a; ab[1] = b;
    BcastRoot_d(ab, 2);
    a = ab[0]; b = ab[1];
    alpha[step] = a;
    beta[step] = b;
    nstep = step + 1;
    decision = 0;
    if (!isfinite(a) || !isfinite(b)) {
      decision = -1;
    } else {
      if (fabs(a) > scale) scale = fabs(a);
      if (b > scale) scale = b;
      if (RitzExtremes(nstep, alpha, beta, work, &tmin, &tmax) != 0) {
        decision = -2;
      } else if (b <= 1.0e-10 * scale) {
        /* The Krylov space is exhausted (a small matrix): the Ritz values are the eigenvalues. */
        decision = 2;
      } else if (nstep >= KPM_BOUND_MINSTEP && step >= KPM_BOUND_LAG) {
        double tol = KPM_BOUND_TOL * (tmax - tmin);
        if (fabs(tmin - tmin_hist[step - KPM_BOUND_LAG]) <= tol &&
            fabs(tmax - tmax_hist[step - KPM_BOUND_LAG]) <= tol) decision = 1;
      }
    }
    tmin_hist[step] = tmin;
    tmax_hist[step] = tmax;
    decision = BcastMPI_i(0, decision);
    if (decision == -1) {
      fprintf(stdoutMPI, "Error: KPM: NaN or Inf appeared in the estimate of the spectral bounds.\n");
      return FALSE;
    }
    if (decision == -2) {
      fprintf(stdoutMPI, "Error: KPM: LAPACK dstev failed in the estimate of the spectral bounds.\n");
      return FALSE;
    }
    if (decision == 2) exhausted = TRUE;
    if (decision == 1) converged = TRUE;
    if (decision != 0) break;
#pragma omp parallel for default(none) shared(w) firstprivate(i_max, b) private(idim)
    for (idim = 1; idim <= i_max; idim++) w[idim] /= b;
    qtmp = q0; q0 = q1; q1 = w; w = qtmp;
  }/*for (step = 0; step < KPM_BOUND_MAXSTEP; step++)*/

  width = tmax - tmin;
  if (converged == TRUE || exhausted == TRUE) {
    pad = KPM_BOUND_PAD * width;
  } else {
    pad = KPM_BOUND_PAD_UNCONVERGED * width;
    fprintf(stdoutMPI, "  WARNING: the estimate of the spectral bounds did not converge in %d Lanczos steps.\n"
                       "           The interval is widened by %g of its width on each side;\n"
                       "           give KPMEmin and KPMEmax if the calculation stops with an eigenvalue outside.\n",
            KPM_BOUND_MAXSTEP, KPM_BOUND_PAD_UNCONVERGED);
  }
  /* One eigenvalue only (a one-dimensional sector), or a tiny width: the
     interval must still have a finite width on the scale of the energies. */
  {
    double floor_pad = 1.0e-3 * (fabs(tmin) > fabs(tmax) ? fabs(tmin) : fabs(tmax));
    if (floor_pad < 1.0e-6) floor_pad = 1.0e-6;
    if (pad < floor_pad) pad = floor_pad;
  }
  {
    /* (the Ritz values and the interval of the first process, on all of them) */
    double buf[4];
    buf[0] = tmin; buf[1] = tmax; buf[2] = tmin - pad; buf[3] = tmax + pad;
    BcastRoot_d(buf, 4);
    tmin = buf[0]; tmax = buf[1];
    *emin = buf[2];
    *emax = buf[3];
  }
  fprintf(stdoutMPI, "  Spectral bounds estimated by %d Lanczos steps from a random vector%s:\n"
                     "    Ritz values : %.10e ... %.10e\n"
                     "    KPMEmin     : %.10e\n"
                     "    KPMEmax     : %.10e\n",
          nstep, exhausted == TRUE ? " (Krylov space exhausted)" : "", tmin, tmax, *emin, *emax);
  return TRUE;
}/*static int EstimateBounds*/

/// \brief Write the Chebyshev moments and the parameters needed to reuse them.
/// \retval TRUE success (on all the processes)
/// \retval FALSE the file could not be written (on all the processes)
static int OutputKPMMoments(
  struct EDMainCalStruct *X,
  int nmom,
  const double complex *mu,
  double emin,
  double emax,
  double margin,
  int offdiag,
  const char *note)//!<[in] an additional comment line ("# ...\n"), or NULL
{
  FILE *fp;
  char sdt[D_FileNameMax];
  int ok, n;

  sprintf(sdt, cFileNameKPMMoments, X->Bind.Def.CDataFileHead);
  ok = (childfopenMPI(sdt, "w", &fp) == 0) ? TRUE : FALSE;
  /* (only the first process really opens the file) */
  if (BcastMPI_i(0, ok) != TRUE) {
    if (ok == TRUE) fclose(fp);
    return FALSE;
  }
  fprintf(fp, "# Kernel polynomial method: Chebyshev moments mu_n = <B phi| T_n((H - b) / a) |A phi>\n");
  fprintf(fp, "# a = (KPMEmax - KPMEmin) (1 + KPMMargin) / 2, b = (KPMEmax + KPMEmin) / 2\n");
  if (note != NULL) fputs(note, fp);
  fprintf(fp, "KPMNumMoment %d\n", nmom);
  fprintf(fp, "KPMEmin %.17e\n", emin);
  fprintf(fp, "KPMEmax %.17e\n", emax);
  fprintf(fp, "KPMMargin %.17e\n", margin);
  fprintf(fp, "OffDiagonal %d\n", offdiag);
  fprintf(fp, "# n Re[mu_n] Im[mu_n]\n");
  for (n = 0; n < nmom; n++) {
    fprintf(fp, "%d %.17e %.17e\n", n, creal(mu[n]), cimag(mu[n]));
  }
  /* A failed write (e.g. a full disk) must not pass for a result. */
  ok = (ferror(fp) == 0) ? TRUE : FALSE;
  if (fclose(fp) != 0) ok = FALSE;
  if (myrank == 0 && ok != TRUE) {
    fprintf(stderr, "Error: failed to write %s.\n", sdt);
  }
  return (BcastMPI_i(0, ok) == TRUE) ? TRUE : FALSE;
}/*static int OutputKPMMoments*/

/// \brief Skip the blanks of a line of the file of the moments (space, tab, CR, LF).
static const char *KPMSkipBlank(const char *p)
{
  while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') p++;
  return p;
}/*static const char *KPMSkipBlank*/

/// \brief TRUE when a token ends at p (a blank or the end of the line).
static int KPMTokenEnd(const char *p)
{
  return (*p == '\0' || *p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ? TRUE : FALSE;
}/*static int KPMTokenEnd*/

/// \brief Read a decimal integer token in [lo, hi]; *pp is moved behind it.
/// \retval TRUE success
/// \retval FALSE no number, something attached to it, or out of range
static int KPMParseInt(const char **pp, long lo, long hi, long *val)
{
  const char *p = KPMSkipBlank(*pp);
  char *end = NULL;
  long v;
  if (!(*p == '-' || *p == '+' || (*p >= '0' && *p <= '9'))) return FALSE;
  errno = 0;
  v = strtol(p, &end, 10);
  if (end == p || errno != 0 || KPMTokenEnd(end) != TRUE || v < lo || v > hi) return FALSE;
  *val = v;
  *pp = end;
  return TRUE;
}/*static int KPMParseInt*/

/// \brief Read a finite real number token; *pp is moved behind it.
///
/// A number too small to be represented is accepted as what strtod returns
/// (a subnormal number or zero); an overflow, Inf and NaN are refused.
/// \retval TRUE success
/// \retval FALSE no number, something attached to it, or not finite
static int KPMParseDouble(const char **pp, double *val)
{
  const char *p = KPMSkipBlank(*pp);
  char *end = NULL;
  double v;
  if (!(*p == '-' || *p == '+' || *p == '.' || (*p >= '0' && *p <= '9'))) return FALSE;
  errno = 0;
  v = strtod(p, &end);
  if (end == p || KPMTokenEnd(end) != TRUE || !isfinite(v)) return FALSE;
  if (errno == ERANGE && fabs(v) > 1.0) return FALSE; /* overflow */
  *val = v;
  *pp = end;
  return TRUE;
}/*static int KPMParseDouble*/

/** Largest file of moments which is read (bytes). A row of the writer has
    at most 62 bytes: this is room for more than 10^7 moments. */
#define KPM_FILE_MAXBYTES ((size_t)1 << 30)

/// \brief Read a whole file into memory, with a known number of bytes.
/// \param buf [out] [*len + 1] the bytes, followed by one '\0' (to be freed by the caller)
/// \retval 0 success
/// \retval 1 cannot open
/// \retval 2 read error
/// \retval 3 larger than ::KPM_FILE_MAXBYTES
/// \retval 4 out of memory
/// \retval 5 not a regular file (a directory, a FIFO, a device, ...)
static int KPMLoadFile(const char *path, char **buf, size_t *len)
{
  FILE *fp;
  char *data = NULL, *grown;
  size_t size = 0, cap = 0, nread;
  int code = 0;
  struct stat st;

  *buf = NULL;
  *len = 0;
  /* Only a regular file is read. The path is examined before it is opened,
     because opening a FIFO without a writer blocks (and the other processes
     would wait for this one for ever); the opened file is examined again, in
     case the path was replaced in between. */
  if (stat(path, &st) != 0) return 1;
  if (!S_ISREG(st.st_mode)) return 5;
  fp = fopen(path, "rb");
  if (fp == NULL) return 1;
  if (fstat(fileno(fp), &st) != 0 || !S_ISREG(st.st_mode)) {
    fclose(fp);
    return 5;
  }
  for (;;) {
    if (size + 1 >= cap) {
      /* room for at least one more byte and the final '\0' */
      size_t newcap = (cap == 0) ? 65536 : 2 * cap;
      if (newcap > KPM_FILE_MAXBYTES + 2) newcap = KPM_FILE_MAXBYTES + 2;
      if (newcap <= cap) { code = 3; break; }
      grown = (char *)realloc(data, newcap);
      if (grown == NULL) { code = 4; break; }
      data = grown;
      cap = newcap;
    }
    nread = fread(data + size, 1, cap - 1 - size, fp);
    size += nread;
    if (ferror(fp)) { code = 2; break; }
    if (size > KPM_FILE_MAXBYTES) { code = 3; break; }
    if (nread == 0 || feof(fp)) break;
  }
  if (fclose(fp) != 0 && code == 0) code = 2;
  if (code != 0) {
    free(data);
    return code;
  }
  data[size] = '\0';
  *buf = data;
  *len = size;
  return 0;
}/*static int KPMLoadFile*/

/// \brief Parse the text of a file of moments (no input / output here).
///
/// The text is split into lines at '\n' (the last line may lack it); each
/// line is then a C string, because a text with a NUL byte is refused first.
/// A line of blanks only (space, tab, CR: so CRLF line ends are read) and a
/// line whose first non-blank character is '#' are skipped anywhere. The
/// other lines must be, in this order: the five header lines "key value"
/// (KPMNumMoment an integer >= 2, KPMEmin, KPMEmax, KPMMargin, OffDiagonal 0
/// or 1), then exactly N rows "n Re Im" with n = 0, 1, ..., N-1 and finite
/// numbers. Nothing else may be on a line or in the file, and the interval
/// must give a usable scale (KPMScale()). Everything is checked, also the
/// moments beyond those requested.
/// \param text [in,out] [len + 1] the file; the line ends are overwritten
/// \param mu [out] [nmom_want]
/// \retval 0 success
/// \retval 1 not a valid file of moments
/// \retval 2 valid, but fewer moments than requested (*nmom_file is set)
static int KPMParseMoments(
  char *text,
  size_t len,
  int nmom_want,
  double complex *mu,
  double *emin,
  double *emax,
  double *margin,
  long *nmom_file)
{
  static const char *keys[5] = {"KPMNumMoment", "KPMEmin", "KPMEmax", "KPMMargin", "OffDiagonal"};
  int have = 0;
  long nfile = 0, n = 0, idx = 0, flag = 0;
  double val[5] = {0.0, 0.0, 0.0, 0.0, 0.0}, re = 0.0, im = 0.0;
  size_t pos = 0;

  if (memchr(text, '\0', len) != NULL) return 1;
  while (pos < len) {
    const char *p = text + pos;
    char *eol = (char *)memchr(p, '\n', len - pos);
    if (eol != NULL) {
      *eol = '\0';
      pos = (size_t)(eol - text) + 1;
    } else {
      pos = len; /* the last line, without '\n': text[len] is '\0' */
    }
    p = KPMSkipBlank(p);
    if (*p == '\0' || *p == '#') continue; /* a blank line or a comment */
    if (have < 5) {
      size_t klen = strlen(keys[have]);
      if (strncmp(p, keys[have], klen) != 0) return 1;
      p += klen;
      if (*p == '\0' || KPMTokenEnd(p) != TRUE) return 1;
      if (have == 0) {
        if (KPMParseInt(&p, 2, (long)INT_MAX - 1, &nfile) != TRUE) return 1;
      } else if (have == 4) {
        if (KPMParseInt(&p, 0, 1, &flag) != TRUE) return 1;
      } else {
        if (KPMParseDouble(&p, &val[have]) != TRUE) return 1;
      }
      if (*KPMSkipBlank(p) != '\0') return 1; /* something else on the line */
      have++;
      continue;
    }
    /* a row too many, a wrong index, a malformed number or an additional column */
    if (n >= nfile ||
        KPMParseInt(&p, n, n, &idx) != TRUE ||
        KPMParseDouble(&p, &re) != TRUE || KPMParseDouble(&p, &im) != TRUE ||
        *KPMSkipBlank(p) != '\0') return 1;
    if (n < nmom_want) mu[n] = re + im * I;
    n++;
  }
  if (have < 5 || n != nfile || KPMScale(val[1], val[2], val[3], NULL, NULL) != TRUE) return 1;
  *nmom_file = nfile;
  if (nfile < nmom_want) return 2;
  *emin = val[1];
  *emax = val[2];
  *margin = val[3];
  return 0;
}/*static int KPMParseMoments*/

/// \brief Read the Chebyshev moments saved by OutputKPMMoments() (first process only):
///        KPMLoadFile() and KPMParseMoments(), with the error messages.
/// \param nmom_want [in] number of the moments requested (KPMNumMoment)
/// \param mu [out] [nmom_want]
/// \param emin,emax,margin [out] the interval and the margin of the saved run
/// \retval TRUE success
/// \retval FALSE missing, unreadable, empty or malformed file, or fewer moments than requested (already reported)
static int ReadKPMMomentsRoot(
  struct EDMainCalStruct *X,
  int nmom_want,
  double complex *mu,
  double *emin,
  double *emax,
  double *margin)
{
  char path[D_FileNameMax], name[D_FileNameMax];
  char *text = NULL;
  size_t len = 0;
  long nmom_file = 0;
  int code;

  sprintf(name, cFileNameKPMMoments, X->Bind.Def.CDataFileHead);
  if (strlen(cParentOutputFolder) + strlen(name) >= sizeof(path)) {
    fprintf(stderr, "Error: the name of the file of the KPM moments is too long.\n");
    return FALSE;
  }
  strcpy(path, cParentOutputFolder);
  strcat(path, name);
  code = KPMLoadFile(path, &text, &len);
  if (code == 1) {
    fprintf(stderr, "Error: cannot open %s (CalcSpec = 2 in the KPM mode needs the moments saved by a run with CalcSpec = 1).\n", path);
  } else if (code == 2) {
    fprintf(stderr, "Error: failed to read %s.\n", path);
  } else if (code == 3) {
    fprintf(stderr, "Error: %s is larger than %lu bytes: not read.\n", path, (unsigned long)KPM_FILE_MAXBYTES);
  } else if (code == 4) {
    fprintf(stderr, "Error: out of memory while reading %s.\n", path);
  } else if (code == 5) {
    fprintf(stderr, "Error: %s is not a regular file.\n", path);
  }
  if (code != 0) return FALSE;
  if (len == 0) {
    fprintf(stderr, "Error: %s is empty.\n", path);
    free(text);
    return FALSE;
  }
  code = KPMParseMoments(text, len, nmom_want, mu, emin, emax, margin, &nmom_file);
  free(text);
  if (code == 1) {
    fprintf(stderr, "Error: %s is not a valid file of KPM moments.\n", path);
  } else if (code == 2) {
    fprintf(stderr, "Error: %s holds %ld moments, fewer than KPMNumMoment = %d.\n", path, nmom_file, nmom_want);
  }
  return (code == 0) ? TRUE : FALSE;
}/*static int ReadKPMMomentsRoot*/

/// \brief The excited state A|phi> vanishes: write a valid file of moments
///        which are all zero, so that a recalculation (CalcSpec = 2) gives
///        the zero spectrum of this run and not the spectrum of the file of
///        an earlier run.
///
/// The interval does not matter for zero moments: KPMEmin and KPMEmax when
/// they are given, [-1, 1] otherwise (no estimate is made for a vanishing state).
/// \retval TRUE success, or nothing to do (CalcSpec = 2)
/// \retval FALSE the file could not be written (on all the processes)
int OutputKPMZeroMoments(struct EDMainCalStruct *X)
{
  int ok;
  double emin = -1.0, emax = 1.0;
  double complex *mu;
  if (X->Bind.Def.iFlgCalcSpec != RECALC_NOT) return TRUE;
  if (X->Bind.Def.iFlgKPMEmin == TRUE) {
    emin = X->Bind.Def.dKPMEmin;
    emax = X->Bind.Def.dKPMEmax;
  }
  mu = (double complex *)calloc((size_t)X->Bind.Def.iKPMNumMoment, sizeof(double complex));
  if (SumMPI_i(mu == NULL) != 0) {
    fprintf(stdoutMPI, "Error: out of memory in the KPM mode (KPMNumMoment=%d).\n", X->Bind.Def.iKPMNumMoment);
    free(mu);
    return FALSE;
  }
  fprintf(stdoutMPI, "  KPM: the excited state vanishes; moments which are all zero are saved.\n");
  ok = OutputKPMMoments(X, X->Bind.Def.iKPMNumMoment, mu, emin, emax, X->Bind.Def.dKPMMargin,
                        (X->Bind.Def.NSingleExcitationOperatorBra > 0 || X->Bind.Def.NPairExcitationOperatorBra > 0),
                        "# The excited state vanishes: all the moments are zero (the interval is not significant).\n");
  free(mu);
  return ok;
}/*int OutputKPMZeroMoments*/

/**
 * @brief Dynamical Green's function
 * @f$G(z) = \langle B\phi|(z - {\hat H})^{-1}|A\phi\rangle@f$ by the kernel
 * polynomial method.
 *
 * CalcSpec = 1: the Chebyshev moments are computed (one product with the
 * Hamiltonian for two moments in the diagonal case B = A, for one moment
 * otherwise) and written to KPMMoments.dat. CalcSpec = 2: they are read from
 * that file and no product is done. The spectrum on the frequency grid is
 * then evaluated by komega_kpm_green() with the kernel KPMKernel.
 *
 * @retval TRUE normally finished
 * @retval FALSE error (already reported); all the processes return the same value
 */
int CalcSpectrumByKPM(
  struct EDMainCalStruct *X,//!<[inout]
  double complex *vrhs,//!<[in] [CheckList::idim_max+1] Excited (ket) state A|phi>. Not referenced with CalcSpec = 2.
  double complex *vlhs,//!<[in] [CheckList::idim_max+1] Bra state B|phi>, or NULL for the diagonal G_AA. Not referenced with CalcSpec = 2.
  int Nomega,//!<[in] Number of Frequencies
  double complex *dcSpectrum,//!<[out] [Nomega] Spectrum
  double complex *dcomega//!<[in] [Nomega] Frequency
)
{
  const unsigned long int i_max = X->Bind.Check.idim_max;
  unsigned long int idim;
  int nmom = X->Bind.Def.iKPMNumMoment;
  int kernel = X->Bind.Def.iKPMKernel;
  double kparam = X->Bind.Def.dKPMLambda;
  double margin = X->Bind.Def.dKPMMargin;
  double emin = X->Bind.Def.dKPMEmin, emax = X->Bind.Def.dKPMEmax;
  double a, b;
  double complex *mu = NULL, *vk = NULL, *vHk = NULL, *vtmp = NULL;
  int status[3] = {0, 0, 0};
  int gstatus = 0, nl = 1, ok = TRUE, iret, iomega;
  const int recalc = (X->Bind.Def.iFlgCalcSpec == RECALC_FROM_TMComponents);

  fprintf(stdoutMPI, "#####  Spectrum calculation with the kernel polynomial method  #####\n\n");

  /* (one more than requested: an odd number is rounded up in the diagonal case) */
  mu = (double complex *)calloc((size_t)nmom + 1, sizeof(double complex));
  if (SumMPI_i(mu == NULL) != 0) {
    fprintf(stdoutMPI, "Error: out of memory in the KPM mode (KPMNumMoment=%d).\n", nmom);
    free(mu);
    return FALSE;
  }

  if (recalc) {
    /**
    <ul>
    <li>CalcSpec = 2: the moments and the interval are read by the first
    process and sent to the others.</li>
    */
    double buf[3] = {0.0, 0.0, 0.0};
    fprintf(stdoutMPI, "  Start: Input the Chebyshev moments.\n");
    if (myrank == 0) {
      ok = ReadKPMMomentsRoot(X, nmom, mu, &buf[0], &buf[1], &buf[2]);
      if (ok == TRUE && X->Bind.Def.iFlgKPMEmin == TRUE &&
          (X->Bind.Def.dKPMEmin != buf[0] || X->Bind.Def.dKPMEmax != buf[1])) {
        fprintf(stdoutMPI, "  Note: KPMEmin and KPMEmax of ModPara are not used with CalcSpec = 2;\n"
                           "        those of the saved moments are taken.\n");
      }
      if (ok == TRUE && X->Bind.Def.dKPMMargin != buf[2]) {
        fprintf(stdoutMPI, "  Note: KPMMargin of ModPara (%g) is not used with CalcSpec = 2;\n"
                           "        that of the saved moments (%g) is taken.\n", X->Bind.Def.dKPMMargin, buf[2]);
      }
    }
    if (BcastMPI_i(0, ok) != TRUE) {
      free(mu);
      return FALSE;
    }
#ifdef MPI
    if (MPI_Bcast(buf, 3, MPI_DOUBLE, 0, MPI_COMM_WORLD) != MPI_SUCCESS ||
        MPI_Bcast(mu, nmom, MPI_C_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#endif
    emin = buf[0];
    emax = buf[1];
    margin = buf[2];
    fprintf(stdoutMPI, "  End:   Input the Chebyshev moments.\n\n");
  }/*if (recalc)*/
  else {
    int comm = 0, idouble, ndim, nmom_done = 0, nmom_run, stop;
    double complex v_l = 0.0;
#ifdef MPI
    comm = MPI_Comm_c2f(MPI_COMM_WORLD);
#endif
    /* Komega takes the local dimension as a C int (see CalcSpectrumByBiCG). */
    if (SumMPI_i(i_max > (unsigned long int)INT_MAX) != 0) {
      fprintf(stdoutMPI, "Error: the dimension per process (%lu on this process) exceeds INT_MAX=%d, "
                         "the limit of the KPM routines. Use more MPI processes.\n", i_max, INT_MAX);
      free(mu);
      return FALSE;
    }
    ndim = (int)i_max;
    vk = (double complex *)malloc((i_max + 1) * sizeof(double complex));
    vHk = (double complex *)malloc((i_max + 1) * sizeof(double complex));
    if (X->Bind.Def.iFlgKPMEmin != TRUE)
      vtmp = (double complex *)malloc((i_max + 1) * sizeof(double complex));
    if (SumMPI_i(vk == NULL || vHk == NULL || (X->Bind.Def.iFlgKPMEmin != TRUE && vtmp == NULL)) != 0) {
      fprintf(stdoutMPI, "Error: out of memory in the KPM mode.\n");
      free(mu); free(vk); free(vHk); free(vtmp);
      return FALSE;
    }
    /**
    <li>The interval which must contain all the eigenvalues: KPMEmin and
    KPMEmax, or an estimate by the Lanczos method.</li>
    */
    if (X->Bind.Def.iFlgKPMEmin != TRUE) {
      ok = EstimateBounds(X, vk, vHk, vtmp, &emin, &emax);
      free(vtmp);
      vtmp = NULL;
      /* (emin and emax were broadcast: the same decision on all the processes) */
      if (ok == TRUE && KPMScale(emin, emax, margin, NULL, NULL) != TRUE) {
        fprintf(stdoutMPI, "Error: KPM: the estimated spectral bounds do not give a usable scale. "
                           "Give KPMEmin and KPMEmax.\n");
        ok = FALSE;
      }
      if (ok != TRUE) {
        free(mu); free(vk); free(vHk);
        return FALSE;
      }
    }
    /**
    <li>Chebyshev recursion. In the diagonal case two moments are obtained
    from each product; an odd KPMNumMoment is rounded up to the next even
    number inside this block only (the additional moment is neither written
    nor used).</li>
    */
    vk[0] = 0.0;
    vHk[0] = 0.0;
#pragma omp parallel for default(none) shared(vk, vrhs) firstprivate(i_max) private(idim)
    for (idim = 1; idim <= i_max; idim++) vk[idim] = vrhs[idim];
    idouble = (vlhs == NULL) ? 1 : 0;
    nmom_run = (idouble == 1) ? nmom + nmom % 2 : nmom;
    if (vlhs == NULL) vlhs = vrhs;

    komega_kpm_init(&ndim, &nl, &nmom_run, &emin, &emax, &margin, &idouble, &vk[1], status, &comm);
    status[1] = BcastMPI_i(0, status[1]);
    if (status[1] != 0) {
      fprintf(stdoutMPI, "Error: komega_kpm_init failed with status %d (%s).\n", status[1],
              status[1] == 1 ? "invalid argument" :
              status[1] == 3 ? "NaN or Inf in the excited vector" :
              status[1] == 4 ? "already in use" : "unknown");
      free(mu); free(vk); free(vHk);
      return FALSE;
    }
    fprintf(stdoutMPI, "  Start: Calculate the Chebyshev moments.\n");
    fprintf(stdoutMPI, "    KPMNumMoment : %d (%s, %d products)\n", nmom,
            idouble == 1 ? "two moments from each product" : "one moment from each product",
            idouble == 1 ? nmom_run / 2 : nmom - 1);
    fprintf(stdoutMPI, "    KPMEmin      : %.10e\n", emin);
    fprintf(stdoutMPI, "    KPMEmax      : %.10e\n", emax);
    fprintf(stdoutMPI, "    KPMMargin    : %.10e\n\n", margin);
    TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_GetTridiagonalStart, "a");
    for (;;) {
      /* The last vector is not multiplied when it gives one moment only. */
      const int need_product = (idouble == 1) || (nmom_done + 1 < nmom_run);
      if (need_product) {
#pragma omp parallel for default(none) shared(vHk) firstprivate(i_max) private(idim)
        for (idim = 1; idim <= i_max; idim++) vHk[idim] = 0.0;
        iret = mltply(&X->Bind, vHk, vk);
        if (SumMPI_i(iret != 0) != 0) {
          fprintf(stdoutMPI, "Error: KPM: the product with the Hamiltonian failed.\n");
          komega_kpm_finalize();
          free(mu); free(vk); free(vHk);
          return FALSE;
        }
      }
      if (idouble == 0) v_l = VecProdMPI(i_max, vlhs, vk);
      komega_kpm_update(&vHk[1], &vk[1], &v_l, mu, status);
      /* The status comes from reduced numbers; the decision to leave the
         loop is nevertheless that of the first process, on all of them. */
      status[1] = BcastMPI_i(0, status[1]);
      nmom_done = BcastMPI_i(0, status[2]);
      stop = BcastMPI_i(0, status[0] < 0);
      if (status[1] != 0) break;
      if (abs(status[0]) % 100 == 0 || stop) {
        fprintf(stdoutMPI, "    %9d moments\n", nmom_done < nmom ? nmom_done : nmom);
      }
      if (stop) break;
    }
    komega_kpm_finalize();
    free(vk);
    free(vHk);
    TimeKeeper(&(X->Bind), cFileNameTimeKeep, c_GetTridiagonalEnd, "a");
    if (status[1] != 0) {
      if (status[1] == 2) {
        fprintf(stdoutMPI,
          "Error: KPM: the Chebyshev vectors grow (after %d moments): an eigenvalue of the Hamiltonian\n"
          "       is outside [KPMEmin, KPMEmax] = [%.10e, %.10e].\n"
          "       Give a wider interval with KPMEmin and KPMEmax in ModPara%s.\n"
          "       No spectrum is written.\n",
          nmom_done, emin, emax,
          X->Bind.Def.iFlgKPMEmin == TRUE ? "" : " (the automatic estimate was too narrow)");
      } else {
        fprintf(stdoutMPI, "Error: komega_kpm_update failed with status %d (%s) after %d moments.\n", status[1],
                status[1] == 3 ? "NaN or Inf" : status[1] == 4 ? "wrong order of the calls" : "unknown",
                nmom_done);
      }
      free(mu);
      return FALSE;
    }
    fprintf(stdoutMPI, "  End:   Calculate the Chebyshev moments.\n\n");
#ifdef MPI
    /* The moments are reduced numbers; make them identical on all the
       processes, so that the Green's function and its status are as well. */
    if (MPI_Bcast(mu, nmom, MPI_C_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD) != MPI_SUCCESS) exitMPI(-1);
#endif
    /**
    <li>Save the moments.</li>
    */
    if (OutputKPMMoments(X, nmom, mu, emin, emax, margin, vlhs != vrhs, NULL) != TRUE) {
      free(mu);
      return FALSE;
    }
  }/*if (!recalc)*/

  /**
  <li>Green's function on the frequency grid. The moments are the same on
  all the processes (they come from reductions or from a broadcast), and so
  is the result.</li>
  </ul>
  */
  if (KPMScale(emin, emax, margin, &a, &b) != TRUE) {
    /* (not reachable: every source of the interval was checked; all the processes have the same numbers) */
    fprintf(stdoutMPI, "Error: KPM: the interval does not give a usable scale.\n");
    free(mu);
    return FALSE;
  }
  komega_kpm_green(&nl, &nmom, mu, &emin, &emax, &margin, &kernel, &kparam,
                   &Nomega, dcomega, dcSpectrum, &gstatus);
  free(mu);
  gstatus = BcastMPI_i(0, gstatus);
  if (gstatus == 1 || gstatus == 3) {
    fprintf(stdoutMPI, "Error: komega_kpm_green failed with status %d (%s).\n", gstatus,
            gstatus == 1 ? "invalid argument" : "NaN or Inf in the moments, the frequencies or the result");
    return FALSE;
  }
  if (gstatus == 2) {
    fprintf(stdoutMPI, "  WARNING: a frequency is exactly at an end of the scaled interval, where the\n"
                       "           Chebyshev expansion is singular: 0 is written there.\n");
  }
  fprintf(stdoutMPI, "  Kernel polynomial method:\n");
  fprintf(stdoutMPI, "    Kernel            : %s", kernel == 0 ? "none" : kernel == 1 ? "Jackson" : "Lorentz");
  if (kernel == 2) fprintf(stdoutMPI, " (lambda = %g)", kparam);
  fprintf(stdoutMPI, "\n");
  fprintf(stdoutMPI, "    Scaled interval   : [%.10e, %.10e]\n", b - a, b + a);
  if (kernel == 1) {
    fprintf(stdoutMPI, "    Energy resolution : about %.3e at the center of the interval (pi a / KPMNumMoment),\n"
                       "                        in addition to Im[omega]\n", M_PI * a / nmom);
  } else if (kernel == 2) {
    fprintf(stdoutMPI, "    Energy resolution : about %.3e (lambda a / KPMNumMoment), in addition to Im[omega]\n",
            kparam * a / nmom);
  }
  /* Frequencies outside the interval are legitimate (G is analytic there),
     but nothing of the spectrum can be there: say so once. */
  {
    int nout = 0, nreal = 0;
    for (iomega = 0; iomega < Nomega; iomega++) {
      if (creal(dcomega[iomega]) < b - a || creal(dcomega[iomega]) > b + a) nout++;
      else if (cimag(dcomega[iomega]) == 0.0) nreal++;
    }
    if (kernel == 0 && nreal > 0) {
      fprintf(stdoutMPI, "  WARNING: without a kernel the Chebyshev series does not converge at the real frequencies\n"
                         "           inside the interval (%d of them): use OmegaIm > 0 or a kernel.\n", nreal);
    }
    if (nout > 0) {
      fprintf(stdoutMPI, "    Note: %d of the %d frequencies are outside the scaled interval (no eigenvalue is there).\n",
              nout, Nomega);
    }
  }
  fprintf(stdoutMPI, "\n");
  return TRUE;
}/*int CalcSpectrumByKPM*/
