/*
ISSP Math Library - A library for solving linear systems in materials science
Copyright (C) 2016 Mitsuaki Kawamura

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

For more details, See ‘COPYING.LESSER’ in the root directory of this library.
*/

#include <complex.h>
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

/* status[3] of *_update and *_restart:
 *   status[0]: number of iterations; negative when the iteration must stop.
 *   status[1]: 0 converged (or to be continued), 1 itermax reached,
 *              2 alpha diverged, 3 pi_seed became zero,
 *              4 residual orthogonal to the shadow residual (cocg, bicg),
 *              5 NaN or Inf appeared.
 *   status[2]: index of the seed shift; when the iteration stops because of
 *              a breakdown or NaN/Inf found for one shift, index of that shift.
 * *_restart with 0 < itermax < iter_old regards iter_old as the limit. */

void komega_bicg_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double _Complex *z, int *itermax, double *threshold, int *comm);
void komega_cocg_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double _Complex *z, int *itermax, double *threshold, int *comm);
void komega_cg_c_init(int *ndim, int *nl, int *nz, double _Complex *x,
                      double *z, int *itermax, double *threshold, int *comm);
void komega_cg_r_init(int *ndim, int *nl, int *nz, double *x,
                      double *z, int *itermax, double *threshold, int *comm);

/* Restart uses saved residuals v2/v4 and previous residuals
 * v12/v14 returned by getvec, NOT the matrix-vector products.
 * The work vectors may be overwritten. */
void komega_bicg_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double _Complex *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, double _Complex *v4, double _Complex *v14,
                         double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save, int *comm);
void komega_cocg_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double _Complex *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, 
                         double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save, int *comm);
void komega_cg_c_restart(int *ndim, int *nl, int *nz, double _Complex *x,
                         double *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double _Complex *v2,
                         double _Complex *v12, 
                         double *alpha_save, double *beta_save,
                         double *z_seed, double _Complex *r_l_save, int *comm);
void komega_cg_r_restart(int *ndim, int *nl, int *nz, double *x,
                         double *z, int *itermax, double *threshold,
                         int *status, int *iter_old, double *v2,
                         double *v12, 
                         double *alpha_save, double *beta_save,
                         double *z_seed, double *r_l_save, int *comm);

/* On entry: v12 = H*v2, v14 = H^dagger*v4 (unshifted products).
 * Only for Hermitian H can the same operator be used for both.
 * v2/v4 are updated; v12/v14 are overwritten work arrays.
 * r_l is the projection of v2 before the update. */
void komega_bicg_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *v14, double _Complex *v4,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cocg_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cg_c_update(double _Complex *v12, double _Complex *v2,
                        double _Complex *x, double _Complex *r_l, int *status);
void komega_cg_r_update(double *v12, double *v2,
                        double *x, double *r_l, int *status);


void komega_bicg_getcoef(double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save);
void komega_cocg_getcoef(double _Complex *alpha_save, double _Complex *beta_save,
                         double _Complex *z_seed, double _Complex *r_l_save);
void komega_cg_c_getcoef(double *alpha_save, double *beta_save,
                         double *z_seed, double _Complex *r_l_save);
void komega_cg_r_getcoef(double *alpha_save, double *beta_save,
                         double *z_seed, double *r_l_save);

void komega_bicg_getvec(double _Complex *r_old, double _Complex *r_tilde_old);
void komega_cocg_getvec(double _Complex *r_old);
void komega_cg_c_getvec(double _Complex *r_old);
void komega_cg_r_getvec(double *r_old);

/*
 * *_getresidual: res[nz], the 2-norm of the residual vector at each shift
 * (of the three other solvers below as well). DBL_MAX (<float.h>) for every
 * shift as long as no residual vector has been computed since *_init, e.g.
 * after a first *_update that ended with an error.
 */
void komega_bicg_getresidual(double *res);
/*
 * Scalars of the last komega_bicg_update call, for diagnosing a breakdown
 * or a non-finite status. No communication is done: this can be called on
 * any process at any time between init and finalize.
 *   stage : how far the update went (1 ... 15; 15 = completed, 0 = no update yet)
 *   iter  : iteration of that update
 *   seed  : index of the seed frequency (1-based)
 *   values[ 0], [ 1] : <shadow r|r> on this process / reduced over the processes (rho)
 *   values[ 2]       : beta
 *   values[ 3], [ 4] : <shadow r|(z_seed - H) r> on this process / reduced
 *   values[ 5]       : denominator of alpha
 *   values[ 6], [ 7] : previous alpha / alpha
 *   values[ 8], [ 9] : first local element of the new residual / shadow residual
 *   values[10], [11] : <r|r> on this process / reduced
 *   values[12], [13] : z_seed / pi of the seed
 */
#define KOMEGA_BICG_DIAG_VALUE_COUNT 14
void komega_bicg_getdiag(int *stage, int *iter, int *seed,
                         double _Complex values[KOMEGA_BICG_DIAG_VALUE_COUNT]);
void komega_cocg_getresidual(double *res);
void komega_cg_c_getresidual(double *res);
void komega_cg_r_getresidual(double *res);

void komega_bicg_finalize();
void komega_cocg_finalize();
void komega_cg_r_finalize();
void komega_cg_c_finalize();

/* Sakurai-Sugiura method: eigenvalues inside a circle and their weights.
 * These two routines are in libkomega_ss (link it in addition to libkomega;
 * it needs LAPACK). They keep no state and do not communicate.
 *
 * komega_ss_points: quadrature points z[j] = center + radius exp(i theta_j),
 *   theta_j = 2 pi (j + 1/2) / nq (j = 0, ..., nq-1), to be used as the
 *   shifts of komega_bicg / komega_cocg.
 * komega_ss_eig:
 *   g[a + nl*(b + nl*j)] = u_a^dagger (z[j] - H)^{-1} v_b : for the
 *     right-hand side v_b, the projected solution x[a + nl*j] of the solver.
 *   nmom : number of block moments; the Hankel matrices have the size
 *     nl*nmom, which must exceed the number of eigenvalues in and around the
 *     circle. 2*nmom <= nq.
 *   tol : singular values of the Hankel matrix <= tol * (the largest) are
 *     dropped (e.g. 1e-12). The Hankel matrix is that of g(a,b,:) times
 *     2^(p_a + q_b), with integers p, q chosen (least squares on the
 *     logarithms) so that the non-zero elements are of the order one: the
 *     result does not depend on the lengths of u_a and v_b. Singular values
 *     <= nl*nmom * (2*nmom+2) * DBL_EPSILON * (largest element of the scaled
 *     g) are dropped whatever tol is: tol = 0 means this rounding-error
 *     level. If all the moments are below it (e.g. g is a constant), the
 *     rank is 0.
 *   neig : number of eigenvalues found inside the circle.
 *   eig[nl*nmom] : the eigenvalues (the first neig elements), sorted by the
 *     real part.
 *   weight[a + nl*(b + nl*i)] : residue of g at eig[i]
 *     (<u_a|phi_i><phi_i|v_b> for a Hermitian H). The copies of a degenerate
 *     eigenvalue share its residue: only their sum is meaningful.
 *   Accuracy: it can fall quickly with the number of eigenvalues inside the
 *     circle per channel, while status[0] is 0 and the rank is below
 *     nl*nmom; in the experiments listed in the manual (remarks of
 *     komega_ss_eig) other nq, nmom and tol did not recover it. Use small
 *     circles or more channels with independent vectors, and compare with
 *     the eigenvalues from a second circle of another center and radius (an
 *     indication, not a bound).
 *   status[0] : 0 success, 1 invalid argument, 2 LAPACK failed or a result
 *     overflowed,
 *     3 NaN or Inf in the input.
 *   status[1] : numerical rank of the Hankel matrix; if it equals nl*nmom,
 *     increase nmom (or nl).
 */
void komega_ss_points(int *nq, double _Complex *center, double *radius, double _Complex *z);
void komega_ss_eig(int *nq, int *nl, double _Complex *center, double *radius,
                   double _Complex *g, int *nmom, double *tol, int *neig,
                   double _Complex *eig, double _Complex *weight, int *status);

/* Kernel polynomial method (in libkomega; only BLAS is needed).
 *
 * Chebyshev moments mu[a + nl*n] = <l_a| T_n(H~) |r> of a Hermitian H,
 * H~ = (H - b) / a with a = (emax - emin) (1 + margin) / 2 and
 * b = (emax + emin) / 2: all the eigenvalues of H must be in [emin, emax]
 * (margin >= 0, e.g. 0.01, keeps them away from the ends). The bounds are
 * the caller's responsibility: status 2 below only catches a divergence, and
 * an eigenvalue outside with a small weight in r can spoil the higher
 * moments without it.
 *
 * komega_kpm_init / _update / _finalize have a state of their own: they can
 * be used while one of the shifted solvers is active, but only one set of
 * moments at a time.
 *
 *   v2 = r;
 *   komega_kpm_init(&ndim, &nl, &nmom, &emin, &emax, &margin, &idouble,
 *                   v2, status, comm);        comm: as for the solvers
 *   for (;;) {
 *     v_l[a] = <l_a|v2>;                      (not with idouble = 1)
 *     v12 = H v2;                             (not needed at the last call
 *                                              with idouble = 0)
 *     komega_kpm_update(v12, v2, v_l, mu, status);
 *     if (status[0] < 0) break;
 *   }
 *   komega_kpm_finalize();
 *
 * idouble = 0: one moment per call (nmom calls, nmom - 1 products).
 * idouble = 1: l = r (nl must be 1 and nmom even): two moments per call
 *   from <v|v> (nmom / 2 calls and products); v_l is not referenced.
 * komega_kpm_init divides v2 by a power of two (the exponent of the largest
 * element of r), so that the inner products of the library neither overflow
 * nor underflow because of the scale of r; v_l is that of the vector in v2
 * as it is, and the moments stored in mu are those of r itself. The
 * division is exact: a smaller exponent is taken if an element of r would
 * become subnormal (elements spanning more than about 290 decades), and if
 * the squared norm then overflows komega_kpm_update returns status 3.
 * Nothing is guaranteed about the caller's products H v2 and v_l.
 * In an MPI program the three routines are collective: all the processes
 * must call them in the same order. Only ndim and the local part of the
 * vectors may differ between the processes: nl, nmom, emin, emax, margin and
 * idouble must be the same on all of them (status 1 on all otherwise).
 *
 * status[3] of komega_kpm_init and komega_kpm_update:
 *   status[0]: number of the calls of komega_kpm_update; negative when the
 *              caller must stop (the end, or a failure). -1 if init failed.
 *   status[1]: 0 success, 1 invalid argument (init; on any process, or
 *                nl, nmom, emin, emax, margin, idouble which differ between
 *                the processes),
 *              2 the norm of the Chebyshev vector exceeds that of r: an
 *                eigenvalue of H is outside [emin, emax] (or H is not
 *                Hermitian),
 *              3 NaN or Inf appeared (in r at init, on any process; later
 *                in the vectors, in v_l or in a moment, also its overflow),
 *              4 wrong order of the calls (init twice, on any process;
 *                update without init or after the end, decided by each
 *                process for itself).
 *   status[2]: number of the moments stored in mu so far. Also after a
 *              failure these have been written and are finite; but after
 *              status[1] = 2 they must not be trusted (the eigenvalue outside
 *              the interval can have spoiled them before it was noticed).
 *
 * komega_kpm_dos and komega_kpm_green keep no state and do not communicate;
 * emin, emax and margin must be those of komega_kpm_init.
 *   kernel: 0 none, 1 Jackson, 2 Lorentz with lambda = kparam (> 0; e.g. 4;
 *     g_n = sinh[lambda (1 - n / nmom)] / sinh(lambda), 1 - n / nmom in the
 *     limit of a small lambda).
 *   komega_kpm_dos:   dos[a + nl*i] = <l_a| delta(e[i] - H) |r>
 *     (0 outside the scaled interval (b - a, b + a)).
 *   komega_kpm_green: g[a + nl*i] = <l_a| (z[i] - H)^-1 |r> for complex z;
 *     for a real z inside the interval it is the retarded one (z + i0);
 *     otherwise the branch follows the sign of Im z, however small.
 *   Both do their arithmetic on numbers with a binary exponent of their own
 *   (each moment and kernel factor separately) and return a result which is
 *   in the range of double as such, whatever the sizes of the moments, of
 *   emin, emax, kparam and z (above the range: status 3; below it: a
 *   subnormal number or zero). Accuracy: relative to the modulus of the
 *   complex result.
 *   status: 0 success, 1 invalid argument (also NaN or Inf in emin, emax
 *     or margin, and in kparam with kernel = 2; the other kernels do not
 *     look at kparam), 2 (green only) a point is at an end b - a or b + a
 *     of the scaled interval, where the formula is singular (0 is stored
 *     there), 3 NaN or Inf in mu, in e / z, or in the result (overflow).
 */
void komega_kpm_init(int *ndim, int *nl, int *nmom, double *emin, double *emax,
                     double *margin, int *idouble, double _Complex *v2,
                     int *status, int *comm);
void komega_kpm_update(double _Complex *v12, double _Complex *v2,
                       double _Complex *v_l, double _Complex *mu, int *status);
void komega_kpm_finalize();
void komega_kpm_dos(int *nl, int *nmom, double _Complex *mu, double *emin,
                    double *emax, double *margin, int *kernel, double *kparam,
                    int *ne, double *e, double _Complex *dos, int *status);
void komega_kpm_green(int *nl, int *nmom, double _Complex *mu, double *emin,
                      double *emax, double *margin, int *kernel, double *kparam,
                      int *nz, double _Complex *z, double _Complex *g, int *status);

/* Krylov-subspace time evolution: psi <- exp(coef * H) psi for a Hermitian H
 * (coef = -i dt: real time; coef = -tau: imaginary time).
 * These two routines are in libkomega_expm (link it in addition to libkomega,
 * -lkomega_expm -lkomega; it needs LAPACK). Their state is in the arrays of
 * the caller, so that several evolutions and one of the solvers above can be
 * active at the same time.
 *
 *   komega_expm_init(...);
 *   while (status[0] > 0) {
 *     hv = H * v;
 *     komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est);
 *   }
 *
 *   ndim    : (local) dimension of the vectors.
 *   mmax    : largest dimension of the Krylov subspace (>= 2; e.g. 20 - 30).
 *   itermax : largest number of products H * v (>= 1).
 *   tol     : tolerance for the estimated error of the result relative to
 *             its 2-norm (> 0; rounding errors are not estimated).
 *   psi[ndim] : init: the initial vector (not modified). update: output
 *             only (not read; the state is in basis and rwork); written at
 *             the end of a sub-step, and when the evolution stops: the
 *             result (see status).
 *   v[ndim] : output only: the vector to be multiplied by H. Compute hv
 *             from it as it was returned; update does not read it and
 *             overwrites it.
 *   hv[ndim] : H * v; overwritten.
 *   basis[ndim*mmax], rwork[2*mmax+16], iwork[16] : state. The same arrays
 *             must be given, unmodified, to every call of one evolution.
 *   comm    : pointer to the Fortran handle of the communicator (MPI builds;
 *             ndim, the vectors and basis are then the local parts), or NULL.
 *             All the processes must call the routines together, with the
 *             same communicator, mmax, itermax, coef and tol (only ndim is
 *             local); they get the same status and est.
 *   status[0] : > 0: compute hv = H * v and call komega_expm_update.
 *               <= 0: stopped; -status[0] products H * v were used.
 *   status[1] : 0 finished: psi = exp(coef H) psi_0.
 *               1 itermax products were used: psi = exp(est[0] coef H) psi_0;
 *                 a new evolution with (1 - est[0]) * coef continues it
 *                 (with the tolerance tol - est[1], which is at least
 *                 (1 - est[0]) * tol, the sum of the estimates of the two
 *                 parts stays within tol). est[0] can be 0 (itermax too
 *                 small for the first sub-step): increase itermax then, the
 *                 same call would stop in the same way.
 *               2 invalid argument (also mmax, itermax, coef or tol which
 *                 differ between the processes), or work arrays which are not
 *                 those of a running evolution; nothing was done. rwork and
 *                 iwork are checked for values which cannot belong to a
 *                 running evolution (to catch wrong or stale arrays). Such a
 *                 value on one process, or stored dimensions, counters, coef
 *                 or tol which differ between the processes, stop all of them,
 *                 provided that the mark, the running flag and the
 *                 communicator in iwork are intact on all of them. Other
 *                 changes which leave every value admissible are not detected
 *                 (wrong result; with MPI the processes can wait for each
 *                 other): the arrays must not be modified during an evolution.
 *               3 no part of the interval can be covered within tol in mmax
 *                 dimensions (|coef| times the norm of H is too large).
 *               4 H is not Hermitian (seen in the Krylov subspace).
 *               5 NaN or Inf in psi (init) or hv, or the result overflows.
 *               6 LAPACK failed.
 *               With 3 - 6, psi = exp(est[0] coef H) psi_0 as well (the state
 *               at the last completed sub-step), unless its norm overflows.
 *   status[2] : number of completed sub-steps.
 *   est[0]  : part of the interval which has been done (1 when finished).
 *   est[1]  : sum of the error estimates of the completed sub-steps. In
 *             exact arithmetic it is a bound only for a purely imaginary
 *             coef, and there apart from the error of the numerical
 *             integration in the estimate, which is resolved and allowed for
 *             but not bounded rigorously.
 */
void komega_expm_init(int *ndim, int *mmax, int *itermax, double _Complex *coef,
                      double *tol, double _Complex *psi, double _Complex *v,
                      double _Complex *basis, double *rwork, int *iwork,
                      int *status, double *est, int *comm);
void komega_expm_update(double _Complex *hv, double _Complex *v, double _Complex *psi,
                        double _Complex *basis, double *rwork, int *iwork,
                        int *status, double *est);

/* Shifted block BiCG method: (z[k] - H) X_k = B for a block B of nrhs
 * right-hand sides at all the shifts, with one block Krylov subspace.
 * These routines are in libkomega_block (link it in addition to libkomega;
 * it needs LAPACK). Only one solve of the shifted solvers (komega_cg_r,
 * komega_cg_c, komega_cocg, komega_bicg and this one) can be active at a
 * time: komega_bbicg_init returns status 7 while one of them is active, and
 * the *_init of the other four stops the program during a block solve.
 * komega_kpm_*, komega_expm_* and komega_ss_* are independent of this and
 * can be used during a block solve.
 *
 * The arrays are stored column by column: v[i + ndim*b] is the component i
 * of the vector b of a block, x[a + nl*(b + nrhs*k)] =
 * u_a^dagger (z[k] - H)^{-1} B_b is the projected solution, which is the
 * input g of komega_ss_eig when nl = nrhs and z are the points of
 * komega_ss_points.
 *
 * komega_bbicg_init:
 *   v2 : the right-hand sides B on input; an orthonormal basis V_1 of their
 *     span on output. v4 : the shadow block on input (any block of full
 *     rank, usually a copy of B); W_1 on output.
 *   itermax : maximum number of iterations (0: no limit).
 *   threshold : the iteration stops when the Frobenius norm of the residual
 *     block divided by that of B is not larger than it at all the shifts
 *     (relative, unlike the threshold of the other solvers).
 *   comm : communicator (Fortran handle) or NULL.
 *   status[0] : 0, or -1 if the solver could not be initialized;
 *   status[1] : 0 success, 5 NaN or Inf in v2 or v4, 6 the columns of v2 or
 *     of v4 are linearly dependent (or zero), 7 invalid argument, a solve
 *     is already active, or no memory; with MPI also when this holds on
 *     another process, or when nrhs, nl, nz, itermax, threshold or z differ
 *     between the processes. Nothing stays allocated when it is not 0, and
 *     with 7 x, v2 and v4 are not touched.
 *   status[2] : 0.
 *   ndim (the local dimension with MPI) can be 0; v2, v4, v12 and v14 are
 *   then not referenced.
 * komega_bbicg_update: one iteration. On input v2 = V_k and v4 = W_k (as
 *   left by init or by the previous call), v12 = H V_k, v14 = H^dagger W_k,
 *   r_l[a + nl*b] = u_a^dagger V_k(:,b). On output v2 = V_{k+1},
 *   v4 = W_{k+1}; v12 and v14 are work space.
 *   status[0] : iteration count, negative if the iteration should stop;
 *   status[1] : 0 converged (when status[0] < 0) or going on, 1 itermax
 *     reached, 2 the Galerkin solution does not exist at this step for the
 *     shift status[2] (exactly singular block), 4 W_k^dagger V_k is exactly
 *     singular, 5 NaN or Inf, 6 a block became linearly dependent, at the
 *     level of the rounding errors, before convergence (there is no
 *     deflation), 7 not initialized;
 *   status[2] : with status[1] = 0, 1 or 6 the shift with the largest
 *     residual; with 2 the shift whose block is singular; with 5 the shift
 *     whose block is not finite, if that is the reason; 0 otherwise (4, 7,
 *     the other cases of 5, further calls after a failure). It counts from
 *     1: the shift z[status[2] - 1].
 *   With the codes 2, 4 and 7, and with 5 when it is found before the
 *   solution is updated, x, v2 and v4 are not changed. After a code >= 2
 *   every further call returns the same code.
 *   status[1] = 0 is decided from the residual of the recurrences; the true
 *   residual can be larger because of rounding errors.
 * komega_bbicg_getresidual: res[k] = Frobenius norm of B - (z[k] - H) X_k
 *   divided by that of B, as given by the recurrences after the last
 *   iteration (the quantity compared with threshold; not a computed true
 *   residual). Not to be used after status[1] >= 2.
 * komega_bbicg_finalize: releases the solver (can be called in any state).
 */
void komega_bbicg_init(int *ndim, int *nrhs, int *nl, int *nz, double _Complex *x,
                       double _Complex *z, int *itermax, double *threshold,
                       double _Complex *v2, double _Complex *v4, int *status, int *comm);
void komega_bbicg_update(double _Complex *v12, double _Complex *v2, double _Complex *v14,
                         double _Complex *v4, double _Complex *x, double _Complex *r_l,
                         int *status);
void komega_bbicg_getresidual(double *res);
void komega_bbicg_finalize();

#ifdef __cplusplus
} // extern "C"
#endif

