!
! ISSP Math Library - A library for solving linear systems in materials science
! Copyright (C) 2016 Mitsuaki Kawamura
!
! This library is free software; you can redistribute it and/or
! modify it under the terms of the GNU Lesser General Public
! License as published by the Free Software Foundation; either
! version 2.1 of the License, or (at your option) any later version.
!
! This library is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public
! License along with this library; if not, write to the Free Software
! Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
!
! For more details, See `COPYING.LESSER' in the root directory of this library.
!
!
!> Krylov-subspace time evolution: psi <- exp(coef * H) psi for a Hermitian H
!! (coef = -i dt for the real-time evolution, coef = -tau for the imaginary
!! time), by the Lanczos projection with reverse communication.
!!
!! The interval is covered by sub-steps. In each of them an orthonormal basis
!! V_j of the Krylov subspace of the current vector is built, one product
!! H v per dimension, and exp(s coef H) psi is approximated by
!! |psi| V_j exp(s coef T_j) e_1 with the tridiagonal T_j = V_j^dagger H V_j.
!! After each product the error of covering the whole remaining interval is
!! estimated; the sub-step ends as soon as that estimate is within the
!! tolerance, or, at the largest dimension mmax, with the largest part s of
!! the remaining interval whose estimate is.
!!
!! This module has no module variables: its state is in the arrays of the
!! caller (basis, rwork, iwork), so that several evolutions, and one of the
!! shifted solvers, can be active at the same time. It needs LAPACK (dstev)
!! and is built into a library of its own (libkomega_expm), which uses
!! libkomega (komega_math) for the inner products.
!!
!! Layout of the work arrays (for information; they must not be modified
!! between komega_expm_init and the last komega_expm_update: only values
!! which cannot belong to a running evolution, and differences between the
!! processes in iwork(3:7), coef and tol, are recognized):
!!   iwork(1)  mark of an initialized workspace
!!   iwork(2)  ndim       iwork(3)  mmax       iwork(4)  itermax
!!   iwork(5)  current dimension j (the product H basis(:,j) is pending)
!!   iwork(6)  number of products done
!!   iwork(7)  number of completed sub-steps
!!   iwork(8)  1 with a communicator    iwork(9)  communicator
!!   iwork(10) 1 while running, 0 after a stop
!!   iwork(11:14) copies of iwork(2:4) and iwork(9) (to recognize damage)
!!   rwork(1)  part of the interval done    rwork(2)  accumulated estimate
!!   rwork(3:4) coef    rwork(5) tol
!!   rwork(6)  logarithm of the norm of the current vector
!!   rwork(17:16+mmax)          diagonal of T
!!   rwork(17+mmax:16+2*mmax)   off-diagonal of T (the last one used is the
!!                              norm of the residual vector)
!!
MODULE komega_expm
  !
  IMPLICIT NONE
  !
  PRIVATE
  !
  PUBLIC komega_expm_init, komega_expm_update
  !
  INTEGER,PARAMETER :: expm_magic = 715517
  !> H is taken as not Hermitian if its matrix in the Krylov basis deviates
  !! from a real symmetric tridiagonal one by more than this, relative to the
  !! largest element. (With the full orthogonalization used here the
  !! deviation of a Hermitian H is of the order of the machine epsilon.)
  REAL(8),PARAMETER :: herm_tol = 1d-8
  !> Largest |cs| * (width of the spectrum of T) for which the integral of
  !! the error estimate is computed by quadrature (2 * expm_wmax intervals).
  REAL(8),PARAMETER :: expm_wmax = 2000d0
  !
  INTERFACE
     SUBROUTINE dstev(jobz, n, d, e, z, ldz, work, info)
       CHARACTER(1) :: jobz
       INTEGER :: n, ldz, info
       REAL(8) :: d(*), e(*), z(ldz,*), work(*)
     END SUBROUTINE dstev
  END INTERFACE
  !
CONTAINS
!>
!! Scale a vector to the unit norm, without overflow or underflow of the
!! squares. nrm = norm before (it can overflow: test it), lognrm = LOG(nrm).
!! info = 0: done, 1: the vector is zero (untouched), 2: NaN or Inf in it.
!! All the results are the same on every process.
!!
SUBROUTINE expm_normalize(n, x, lmpi, comm, nrm, lognrm, info)
  !
  USE komega_math, ONLY : komega_zdotc_comm, komega_zabsmax_comm, zdscal
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm
  LOGICAL,INTENT(IN) :: lmpi
  COMPLEX(8),INTENT(INOUT) :: x(*)
  REAL(8),INTENT(OUT) :: nrm, lognrm
  INTEGER,INTENT(OUT) :: info
  !
  INTEGER :: ii
  REAL(8) :: d, s, n2
  !
  info = 0
  nrm = 0d0
  lognrm = 0d0
  !
  d = DBLE(komega_zdotc_comm(n, x, x, lmpi, comm))
  IF(d > 1d-200 .AND. d < 1d200) THEN
     nrm = SQRT(d)
     lognrm = LOG(nrm)
     CALL zdscal(n, 1d0 / nrm, x, 1)
     RETURN
  END IF
  !
  ! Zero, very small, very large, or not a number: look at the elements.
  !
  s = komega_zabsmax_comm(n, x, lmpi, comm)
  IF(.NOT. (s <= HUGE(0d0))) THEN
     info = 2
     RETURN
  ELSE IF(s == 0d0) THEN
     info = 1
     RETURN
  END IF
  DO ii = 1, n
     x(ii) = x(ii) / s
  END DO
  d = DBLE(komega_zdotc_comm(n, x, x, lmpi, comm))
  IF(.NOT. (d > 0d0 .AND. d <= HUGE(0d0))) THEN
     info = 2
     RETURN
  END IF
  n2 = SQRT(d)
  CALL zdscal(n, 1d0 / n2, x, 1)
  nrm = s * n2
  lognrm = LOG(s) + LOG(n2)
  !
END SUBROUTINE expm_normalize
!>
!! Estimate of the relative error of the sub-step exp(cs H) in the Krylov
!! subspace of dimension j, and what is needed to take it.
!!
!! With the eigenvalues theta and eigenvectors q of T_j, and
!! mu = max_k Re(cs theta_k),
!!   y(s')  = sum_k q(:,k) q(1,k) exp(s' cs theta_k)      (s' in [0,1])
!! is the projected solution on the way, and beta * y_j(s') v_{j+1} is its
!! residual in d psi / d s' = cs H psi. The error at s' = 1 is the integral
!! of the propagated residual, which is bounded by
!!   |cs| beta int_0^1 |y_j(s')| exp((1 - s') mu_H) ds'
!! (mu_H: the largest eigenvalue of Re(cs H), for which mu is taken).
!! erel is this bound divided by |y(1)|; the common factor exp(mu) is
!! removed from both. ycoef = y(1) exp(-mu) / ynorm, ynorm = |y(1)| exp(-mu).
!! erel is larger than HUGE(0d0) if anything is not finite.
!!
SUBROUTINE expm_estimate(j, theta, q, ldq, cs, beta, erel, mu, ynorm, ycoef)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: j, ldq
  REAL(8),INTENT(IN) :: theta(j), q(ldq,j), beta
  COMPLEX(8),INTENT(IN) :: cs
  REAL(8),INTENT(OUT) :: erel, mu, ynorm
  COMPLEX(8),INTENT(OUT) :: ycoef(j)
  !
  INTEGER :: kk, is, ns
  REAL(8) :: sigma, quad, quad2, wgt, big, width, a, af
  COMPLEX(8) :: zk(j), ek(j), wk(j), f
  !
  big = HUGE(0d0)
  erel = big
  erel = erel * 2d0
  mu = 0d0
  ynorm = 0d0
  ycoef(1:j) = CMPLX(0d0, 0d0, KIND(0d0))
  !
  DO kk = 1, j
     zk(kk) = cs * theta(kk)
     IF(.NOT. (ABS(DBLE(zk(kk))) <= big .AND. ABS(AIMAG(zk(kk))) <= big)) RETURN
  END DO
  mu = MAXVAL(DBLE(zk(1:j)))
  zk(1:j) = zk(1:j) - mu
  !
  ! y(1) exp(-mu) and its norm
  !
  DO kk = 1, j
     ek(kk) = EXP(zk(kk)) * q(1,kk)
  END DO
  DO kk = 1, j
     ycoef(kk) = SUM(q(kk,1:j) * ek(1:j))
  END DO
  ynorm = SQRT(SUM(DBLE(ek(1:j))**2 + AIMAG(ek(1:j))**2))
  IF(.NOT. (ynorm > 0d0 .AND. ynorm <= big)) RETURN
  ycoef(1:j) = ycoef(1:j) / ynorm
  !
  ! int_0^1 |f(s')| ds',  f(s') = y_j(s') exp(- s' mu)
  !                             = sum_k q(j,k) q(1,k) exp(s' zk(k)).
  ! The exponents differ by at most "width" in modulus over the interval,
  ! which is the range of the phases and of the decay rates of the terms.
  !
  wk(1:j) = q(j,1:j) * q(1,1:j)
  width = ABS(cs) * (MAXVAL(theta(1:j)) - MINVAL(theta(1:j)))
  !
  IF(width <= MIN(expm_wmax, 40d0 + DBLE(j)**2)) THEN
     !
     ! Simpson rule which resolves f: the exponents advance by at most 1/2
     ! per interval (a fixed number of points would miss the oscillation of
     ! f for a large width, and could even sample only its zeros). The same
     ! points with twice the step give a second value; the difference is
     ! added as the allowance for the error of the quadrature.
     !
     ns = 4 * (8 + j + CEILING(0.5d0 * width))
     quad = 0d0
     quad2 = 0d0
     DO is = 0, ns
        sigma = DBLE(is) / DBLE(ns)
        f = SUM(wk(1:j) * EXP(sigma * zk(1:j)))
        af = ABS(f)
        IF(is == 0 .OR. is == ns) THEN
           wgt = 1d0
        ELSE IF(MOD(is, 2) == 1) THEN
           wgt = 4d0
        ELSE
           wgt = 2d0
        END IF
        quad = quad + wgt * af
        IF(MOD(is, 2) == 0) THEN
           IF(is == 0 .OR. is == ns) THEN
              wgt = 1d0
           ELSE IF(MOD(is, 4) == 2) THEN
              wgt = 4d0
           ELSE
              wgt = 2d0
           END IF
           quad2 = quad2 + wgt * af
        END IF
     END DO
     quad = quad / (3d0 * DBLE(ns))
     quad2 = quad2 / (1.5d0 * DBLE(ns))
     quad = quad + ABS(quad - quad2)
  ELSE
     !
     ! The width is beyond what a subspace of this dimension can represent
     ! (the projection converges only for a width of the order of j in real
     ! time and j**2 in imaginary time) unless beta is tiny, and the
     ! quadrature would need many points: the bound
     ! |f(s')| <= sum_k |q(j,k) q(1,k)| exp(s' Re zk(k)), integrated exactly
     ! (int_0^1 exp(a s') ds' = (1 - exp(a)) / (- a) <= 1 for a <= 0).
     !
     quad = 0d0
     DO kk = 1, j
        a = DBLE(zk(kk))
        IF(a < -1d-3) THEN
           wgt = (1d0 - EXP(a)) / (- a)
        ELSE
           wgt = 1d0
        END IF
        quad = quad + ABS(wk(kk)) * wgt
     END DO
  END IF
  !
  erel = ((ABS(cs) * beta) * quad) / ynorm
  IF(.NOT. (erel <= big)) THEN
     erel = big
     erel = erel * 2d0
  END IF
  !
END SUBROUTINE expm_estimate
!>
!! psi = EXP(lognrm) * basis(:,1): the state at the last completed sub-step.
!! Returns .FALSE. in lfinite if the norm overflows.
!!
SUBROUTINE expm_current_state(ndim, psi, u, lognrm, lfinite)
  !
  USE komega_math, ONLY : zcopy, zdscal
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: ndim
  COMPLEX(8),INTENT(OUT) :: psi(*)
  COMPLEX(8),INTENT(IN) :: u(*)
  REAL(8),INTENT(IN) :: lognrm
  LOGICAL,INTENT(OUT) :: lfinite
  !
  REAL(8) :: nrm
  !
  nrm = EXP(lognrm)
  lfinite = nrm <= HUGE(0d0)
  CALL zcopy(ndim, u, 1, psi, 1)
  CALL zdscal(ndim, nrm, psi, 1)
  !
END SUBROUTINE expm_current_state
!>
!! Start the evolution psi <- exp(coef * H) psi.
!!
!! On return status(1) > 0 means: compute hv = H * v and call
!! komega_expm_update; status(1) <= 0 means that there is nothing (more) to
!! do, and status(2) tells why (see komega_expm_update).
!!
SUBROUTINE komega_expm_init(ndim, mmax, itermax, coef, tol, psi, v, basis, &
&                           rwork, iwork, status, est, comm0) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_dmax_comm, zcopy
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: ndim, mmax, itermax
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: coef
  REAL(C_DOUBLE),INTENT(IN) :: tol
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: psi(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: v(*), basis(*)
  REAL(C_DOUBLE),INTENT(OUT) :: rwork(*), est(2)
  INTEGER(C_INT),INTENT(OUT) :: iwork(16), status(3)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  INTEGER :: comm, info
  LOGICAL :: lmpi, lvalid
  REAL(8) :: nrm, lognrm, agree(11)
  !
  status(1:3) = 0
  est(1:2) = 0d0
  iwork(1:16) = 0
  !
  comm = 0
  lmpi = .FALSE.
#if defined(__MPI)
  IF(PRESENT(comm0)) THEN
     comm = comm0
     lmpi = .TRUE.
  END IF
#else
  IF(PRESENT(comm0)) comm = comm0
#endif
  !
  ! Arguments. ndim is the local size and can differ between the processes;
  ! the others must be the same on all of them, because the decisions below
  ! depend on them. One reduction (maximum) tells whether any process has an
  ! invalid argument, and gives the largest and (as the maximum of the
  ! negative) the smallest value of each of the others.
  ! (2 * mmax + 16 must fit.)
  !
  lvalid = ndim >= 0 .AND. mmax >= 2 .AND. itermax >= 1
  IF(lvalid) lvalid = mmax <= (HUGE(1) - 16) / 2
  IF(lvalid) lvalid = tol > 0d0 .AND. tol <= HUGE(0d0) &
  &           .AND. ABS(DBLE(coef)) <= HUGE(0d0) .AND. ABS(AIMAG(coef)) <= HUGE(0d0)
  agree(1:11) = 0d0
  IF(lvalid) THEN
     agree(2) = DBLE(mmax)
     agree(3) = DBLE(itermax)
     agree(4) = tol
     agree(5) = DBLE(coef)
     agree(6) = AIMAG(coef)
     agree(7:11) = - agree(2:6)
  ELSE
     agree(1) = 1d0
  END IF
  CALL komega_dmax_comm(11, agree, lmpi, comm)
  IF(agree(1) /= 0d0 .OR. ANY(agree(2:6) /= - agree(7:11))) THEN
     status(2) = 2
     RETURN
  END IF
  !
  iwork(2) = ndim
  iwork(3) = mmax
  iwork(4) = itermax
  IF(lmpi) iwork(8) = 1
  iwork(9) = comm
  iwork(11:13) = iwork(2:4)
  iwork(14) = comm
  rwork(1:16+2*mmax) = 0d0
  rwork(3) = DBLE(coef)
  rwork(4) = AIMAG(coef)
  rwork(5) = tol
  iwork(1) = expm_magic
  !
  ! The first Krylov vector
  !
  CALL zcopy(ndim, psi, 1, basis, 1)
  CALL expm_normalize(ndim, basis, lmpi, comm, nrm, lognrm, info)
  IF(info == 2) THEN
     status(2) = 5
     RETURN
  ELSE IF(info == 1 .OR. (DBLE(coef) == 0d0 .AND. AIMAG(coef) == 0d0)) THEN
     ! exp(coef H) psi = psi
     est(1) = 1d0
     rwork(1) = 1d0
     RETURN
  END IF
  rwork(6) = lognrm
  !
  CALL zcopy(ndim, basis, 1, v, 1)
  iwork(5) = 1
  iwork(10) = 1
  status(1) = 1
  !
END SUBROUTINE komega_expm_init
!>
!! One step of the evolution: hv = H * v (v as returned by the previous
!! call) is taken in, and either the next vector to be multiplied is
!! returned in v (status(1) > 0), or the evolution has stopped
!! (status(1) <= 0, - status(1) = number of products used).
!!
!! status(2): 0 = finished, psi = exp(coef H) psi_0;
!!            1 = itermax products were used: psi = exp(est(1) coef H) psi_0;
!!            2 = invalid argument, or the work arrays are not those of a
!!                running evolution (nothing is done);
!!            3 = no part of the interval can be covered within the
!!                tolerance in mmax dimensions;
!!            4 = H is not Hermitian;
!!            5 = NaN or Inf (in psi or hv, or the result overflows);
!!            6 = LAPACK failed.
!! status(3): number of completed sub-steps.
!! est(1): part of the interval done (1 when finished);
!! est(2): sum of the error estimates of the sub-steps.
!! With status(2) = 3, ..., 6, psi is the state at est(1) as well, unless
!! its norm overflows.
!!
SUBROUTINE komega_expm_update(hv, v, psi, basis, rwork, iwork, status, est) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_dmax_comm
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: hv(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: v(*), psi(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: basis(*)
  REAL(C_DOUBLE),INTENT(INOUT) :: rwork(*)
  INTEGER(C_INT),INTENT(INOUT) :: iwork(16)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  REAL(C_DOUBLE),INTENT(OUT) :: est(2)
  !
  INTEGER :: mmax
  LOGICAL :: lvalid
  REAL(8) :: agree(17)
  !
  ! Is this the workspace of a running evolution? The decision is made by
  ! all the processes together if the entries needed for that (the mark, the
  ! flags and the communicator) are intact here; otherwise this process can
  ! only return by itself.
  ! The same reduction (maximum; with the negative values also the minimum)
  ! compares what must be the same on all the processes and is exact in
  ! REAL(8): the dimensions, the counters, and coef and tol as given to
  ! komega_expm_init. A value which could not belong to a running evolution
  ! on one process, or a difference in these between the processes, stops
  ! all of them. What is not seen: values of the other entries which are
  ! changed to admissible ones.
  !
  lvalid = iwork(1) == expm_magic .AND. iwork(10) == 1 &
  &  .AND. (iwork(8) == 0 .OR. iwork(8) == 1) .AND. iwork(9) == iwork(14)
#if !defined(__MPI)
  IF(iwork(8) /= 0) lvalid = .FALSE.
#endif
  IF(lvalid) THEN
     agree(1:17) = 0d0
     IF(expm_workspace_ok(rwork, iwork)) THEN
        agree(2:6) = DBLE(iwork(3:7))
        agree(7) = rwork(5)
        agree(8:9) = rwork(3:4)
        agree(10:17) = - agree(2:9)
     ELSE
        agree(1) = 1d0
     END IF
     CALL komega_dmax_comm(17, agree, iwork(8) == 1, iwork(9))
     lvalid = agree(1) == 0d0 .AND. ALL(agree(2:9) == - agree(10:17))
  END IF
  IF(.NOT. lvalid) THEN
     status(1) = 0
     status(2) = 2
     status(3) = 0
     est(1:2) = 0d0
     RETURN
  END IF
  mmax = iwork(3)
  CALL expm_update_core(iwork(2), mmax, hv, v, psi, basis, rwork, &
  &                     rwork(17), rwork(17+mmax), iwork, status, est)
  !
END SUBROUTINE komega_expm_update
!>
!! Can the contents of the work arrays be those which komega_expm_init and
!! komega_expm_update leave for a running evolution? Everything which is
!! used as an index, a size or a loop bound, and every stored scalar, is
!! checked for its range before it is used. This catches wrong or stale
!! arrays; a value changed to another admissible one passes.
!!
FUNCTION expm_workspace_ok(rwork, iwork) RESULT(lok)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: rwork(*)
  INTEGER,INTENT(IN) :: iwork(16)
  LOGICAL :: lok
  !
  INTEGER :: mmax, j, kk
  REAL(8) :: big
  !
  big = HUGE(0d0)
  lok = .FALSE.
  !
  ! sizes
  IF(iwork(2) < 0 .OR. iwork(2) /= iwork(11)) RETURN
  mmax = iwork(3)
  IF(mmax < 2 .OR. mmax > (HUGE(1) - 16) / 2 .OR. mmax /= iwork(12)) RETURN
  IF(iwork(4) < 1 .OR. iwork(4) /= iwork(13)) RETURN
  ! counters: products 0 ... itermax - 1, sub-steps, dimension 1 ... mmax
  IF(iwork(6) < 0 .OR. iwork(6) >= iwork(4)) RETURN
  IF(iwork(7) < 0 .OR. iwork(7) > iwork(6)) RETURN
  j = iwork(5)
  IF(j < 1 .OR. j > mmax .OR. j - 1 > iwork(6)) RETURN
  ! scalars (a NaN fails every comparison)
  IF(.NOT. (rwork(1) >= 0d0 .AND. rwork(1) < 1d0)) RETURN
  IF(.NOT. (rwork(2) >= 0d0 .AND. rwork(2) <= big)) RETURN
  IF(.NOT. (ABS(rwork(3)) <= big .AND. ABS(rwork(4)) <= big)) RETURN
  IF(rwork(3) == 0d0 .AND. rwork(4) == 0d0) RETURN
  IF(.NOT. (rwork(5) > 0d0 .AND. rwork(5) <= big)) RETURN
  IF(.NOT. (ABS(rwork(6)) <= big)) RETURN
  ! the part of T built so far (a zero off-diagonal element ends a sub-step)
  DO kk = 1, j - 1
     IF(.NOT. (ABS(rwork(16+kk)) <= big)) RETURN
     IF(.NOT. (rwork(16+mmax+kk) > 0d0 .AND. rwork(16+mmax+kk) <= big)) RETURN
  END DO
  !
  lok = .TRUE.
  !
END FUNCTION expm_workspace_ok
!>
!! The body of komega_expm_update, with the shapes of the arrays.
!!
SUBROUTINE expm_update_core(ndim, mmax, hv, v, psi, basis, rw, alpha, beta, &
&                           iwork, status, est)
  !
  USE komega_math, ONLY : komega_zdotc_comm, zaxpy, zcopy, zdscal
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: ndim, mmax
  COMPLEX(8),INTENT(INOUT) :: hv(*)
  COMPLEX(8),INTENT(OUT) :: v(*), psi(*)
  COMPLEX(8),INTENT(INOUT) :: basis(MAX(ndim,1),mmax)
  REAL(8),INTENT(INOUT) :: rw(16), alpha(mmax), beta(mmax)
  INTEGER,INTENT(INOUT) :: iwork(16)
  INTEGER,INTENT(OUT) :: status(3)
  REAL(8),INTENT(OUT) :: est(2)
  !
  INTEGER :: j, ii, kk, it, comm, info, nprod, itermax, code
  LOGICAL :: lmpi, lfound, lfinite, lforced
  REAL(8) :: dev, hscale, hnorm, nrm, nrm2, lognrm, tol, rem, s, erel, mu, ynorm, &
  &          ratio, fac, tau_new, big
  COMPLEX(8) :: coef, cstep, hij
  REAL(8),ALLOCATABLE :: theta(:), q(:,:), work(:), offd(:)
  COMPLEX(8),ALLOCATABLE :: ycoef(:)
  !
  big = HUGE(0d0)
  j = iwork(5)
  itermax = iwork(4)
  lmpi = iwork(8) == 1
  comm = iwork(9)
  coef = CMPLX(rw(3), rw(4), KIND(0d0))
  tol = rw(5)
  code = 0
  !
  iwork(6) = iwork(6) + 1
  nprod = iwork(6)
  !
  ! Orthogonalization of H v_j to all the vectors (modified Gram-Schmidt).
  ! For a Hermitian H only <v_j|H v_j> (real) and <v_{j-1}|H v_j> = beta_{j-1}
  ! do not vanish: the rest measures the deviation from that.
  !
  dev = 0d0
  lfinite = .TRUE.
  DO ii = j, 1, -1
     hij = komega_zdotc_comm(ndim, basis(1,ii), hv, lmpi, comm)
     IF(.NOT. (ABS(DBLE(hij)) <= big .AND. ABS(AIMAG(hij)) <= big)) THEN
        lfinite = .FALSE.
        EXIT
     END IF
     CALL zaxpy(ndim, - hij, basis(1,ii), 1, hv, 1)
     IF(ii == j) THEN
        alpha(j) = DBLE(hij)
        dev = MAX(dev, ABS(AIMAG(hij)))
     ELSE IF(ii == j - 1) THEN
        dev = MAX(dev, ABS(hij - beta(j-1)))
     ELSE
        dev = MAX(dev, ABS(hij))
     END IF
  END DO
  IF(lfinite) THEN
     CALL expm_normalize(ndim, hv, lmpi, comm, nrm, lognrm, info)
     IF(info == 2 .OR. .NOT. (nrm <= big)) lfinite = .FALSE.
  END IF
  !
  ! If most of H v_j was removed, what is left is not orthogonal to the
  ! basis within the rounding errors any more: it is orthogonalized again
  ! (hv is a unit vector here), until that removes less than half of it.
  ! A vector which keeps shrinking is a rounding error and is taken as zero.
  !
  IF(lfinite .AND. info == 0) THEN
     hnorm = nrm
     DO ii = 1, j
        hnorm = MAX(hnorm, ABS(alpha(ii)))
     END DO
     IF(j > 1) hnorm = MAX(hnorm, beta(j-1))
     IF(nrm < 0.1d0 * hnorm) THEN
        DO it = 1, 3
           DO ii = j, 1, -1
              hij = komega_zdotc_comm(ndim, basis(1,ii), hv, lmpi, comm)
              IF(.NOT. (ABS(DBLE(hij)) <= big .AND. ABS(AIMAG(hij)) <= big)) THEN
                 lfinite = .FALSE.
                 EXIT
              END IF
              CALL zaxpy(ndim, - hij, basis(1,ii), 1, hv, 1)
           END DO
           IF(.NOT. lfinite) EXIT
           CALL expm_normalize(ndim, hv, lmpi, comm, nrm2, lognrm, info)
           IF(info == 2) THEN
              lfinite = .FALSE.
              EXIT
           ELSE IF(info == 1) THEN
              nrm = 0d0
              EXIT
           END IF
           nrm = nrm * nrm2
           IF(nrm2 >= 0.5d0) EXIT
           IF(it == 3) THEN
              nrm = 0d0
              info = 1
           END IF
        END DO
     END IF
  END IF
  IF(.NOT. lfinite) THEN
     code = 5
  ELSE
     ! info = 1: H v_j is in the subspace, which is then invariant (nrm = 0)
     beta(j) = nrm
     hscale = MAX(MAXVAL(ABS(alpha(1:j))), MAXVAL(beta(1:j)))
     IF(dev > herm_tol * hscale) code = 4
  END IF
  !
  IF(code /= 0) THEN
     CALL expm_stop(code)
     RETURN
  END IF
  !
  ! Eigenvalues and eigenvectors of T_j
  !
  ALLOCATE(theta(j), q(j,j), work(MAX(1,2*j-2)), offd(j), ycoef(j))
  theta(1:j) = alpha(1:j)
  offd(1:j) = beta(1:j)
  CALL dstev('V', j, theta, offd, q, j, work, info)
  IF(info /= 0) THEN
     CALL expm_stop(6)
     RETURN
  END IF
  !
  ! Can the whole remaining interval be covered with this subspace?
  !
  rem = 1d0 - rw(1)
  cstep = coef * rem
  s = 1d0
  !
  ! beta(j) = 0: the subspace is invariant, the projection is exact (the
  ! estimate vanishes), and there is no further vector.
  !
  lforced = j >= mmax .OR. nprod >= itermax .OR. beta(j) == 0d0
  CALL expm_estimate(j, theta, q, j, cstep, beta(j), erel, mu, ynorm, ycoef)
  lfound = erel <= tol * rem
  IF(.NOT. lfound .AND. lforced .AND. (j >= 2 .OR. beta(j) == 0d0)) THEN
     !
     ! No: the largest part s of it which can. The estimate behaves as
     ! s**j and the allowance as s.
     !
     DO it = 1, 400
        ratio = 0d0
        IF(erel <= big .AND. erel > 0d0) ratio = (tol * rem * s) / erel
        fac = 0.1d0
        IF(ratio > 0d0 .AND. j >= 2) &
        &  fac = MIN(0.9d0, MAX(0.1d0, 0.9d0 * ratio**(1d0 / DBLE(j - 1))))
        s = s * fac
        IF(.NOT. (rw(1) + s * rem > rw(1))) EXIT
        CALL expm_estimate(j, theta, q, j, s * cstep, beta(j), erel, mu, ynorm, ycoef)
        IF(erel <= tol * rem * s) THEN
           lfound = .TRUE.
           EXIT
        END IF
     END DO
  END IF
  !
  IF(.NOT. lfound) THEN
     IF(.NOT. lforced) THEN
        !
        ! One more dimension
        !
        j = j + 1
        iwork(5) = j
        CALL zcopy(ndim, hv, 1, basis(1,j), 1)
        CALL zcopy(ndim, hv, 1, v, 1)
        status(1) = nprod + 1
        status(2) = 0
        status(3) = iwork(7)
        est(1) = rw(1)
        est(2) = rw(2)
     ELSE IF(nprod >= itermax) THEN
        CALL expm_stop(1)
     ELSE
        CALL expm_stop(3)
     END IF
     RETURN
  END IF
  !
  ! The sub-step: psi = V_j y / |y|, a unit vector up to the rounding errors
  ! of the combination, which are removed; its norm goes to rw(6).
  !
  DO ii = 1, ndim
     psi(ii) = CMPLX(0d0, 0d0, KIND(0d0))
  END DO
  DO kk = 1, j
     CALL zaxpy(ndim, ycoef(kk), basis(1,kk), 1, psi, 1)
  END DO
  CALL expm_normalize(ndim, psi, lmpi, comm, nrm, lognrm, info)
  IF(rw(3) == 0d0) THEN
     ! Purely imaginary coef: the evolution is unitary and the norm is kept
     ! as it is (the computed |y| differs from one by rounding errors, which
     ! would add up over the sub-steps).
     lognrm = rw(6)
  ELSE
     lognrm = rw(6) + mu + LOG(ynorm)
  END IF
  IF(info /= 0 .OR. .NOT. (ABS(lognrm) <= big)) THEN
     ! (the state before this sub-step is still in basis(:,1))
     CALL expm_stop(5)
     RETURN
  END IF
  rw(6) = lognrm
  rw(2) = rw(2) + erel
  iwork(7) = iwork(7) + 1
  IF(s == 1d0) THEN
     tau_new = 1d0
  ELSE
     tau_new = rw(1) + s * rem
  END IF
  rw(1) = tau_new
  CALL zcopy(ndim, psi, 1, basis(1,1), 1)
  iwork(5) = 1
  !
  IF(tau_new == 1d0) THEN
     CALL expm_stop(0)
  ELSE IF(nprod >= itermax) THEN
     CALL expm_stop(1)
  ELSE
     CALL zcopy(ndim, psi, 1, v, 1)
     status(1) = nprod + 1
     status(2) = 0
     status(3) = iwork(7)
     est(1) = rw(1)
     est(2) = rw(2)
  END IF
  !
CONTAINS
  !>
  !! Stop with the code code0: psi = the state at the last completed
  !! sub-step, which is EXP(rw(6)) * basis(:,1).
  !!
  SUBROUTINE expm_stop(code0)
    !
    INTEGER,INTENT(IN) :: code0
    LOGICAL :: lfin
    !
    CALL expm_current_state(ndim, psi, basis(1,1), rw(6), lfin)
    status(1) = - nprod
    status(2) = code0
    IF(.NOT. lfin .AND. code0 <= 1) status(2) = 5
    status(3) = iwork(7)
    est(1) = rw(1)
    est(2) = rw(2)
    iwork(10) = 0
    !
  END SUBROUTINE expm_stop
  !
END SUBROUTINE expm_update_core
!
END MODULE komega_expm
