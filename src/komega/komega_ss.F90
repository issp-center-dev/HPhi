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
!> Sakurai-Sugiura method (Hankel type): eigenvalues inside a circle and
!! their weights, from the projected resolvent at the quadrature points.
!!
!! The resolvent is not computed here. The quadrature points given by
!! komega_ss_points are used as the shifts of one of the shifted solvers
!! (komega_bicg, komega_cocg), whose projected solutions x are the input of
!! komega_ss_eig. This module has no state and does not communicate.
!! It needs LAPACK (zgesvd, zgeev, zgesv, dgelss) and is built into a library of
!! its own (libkomega_ss).
!!
MODULE komega_ss
  !
  IMPLICIT NONE
  !
  PRIVATE
  !
  PUBLIC komega_ss_points, komega_ss_eig
  !
  REAL(8),PARAMETER :: pi = 3.14159265358979323846d0
  !
  INTERFACE
     SUBROUTINE zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, &
     &                 work, lwork, rwork, info)
       CHARACTER(1) :: jobu, jobvt
       INTEGER :: m, n, lda, ldu, ldvt, lwork, info
       COMPLEX(8) :: a(lda,*), u(ldu,*), vt(ldvt,*), work(*)
       REAL(8) :: s(*), rwork(*)
     END SUBROUTINE zgesvd
     !
     SUBROUTINE zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, &
     &                work, lwork, rwork, info)
       CHARACTER(1) :: jobvl, jobvr
       INTEGER :: n, lda, ldvl, ldvr, lwork, info
       COMPLEX(8) :: a(lda,*), w(*), vl(ldvl,*), vr(ldvr,*), work(*)
       REAL(8) :: rwork(*)
     END SUBROUTINE zgeev
     !
     SUBROUTINE zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
       INTEGER :: n, nrhs, lda, ldb, info
       INTEGER :: ipiv(*)
       COMPLEX(8) :: a(lda,*), b(ldb,*)
     END SUBROUTINE zgesv
     !
     SUBROUTINE dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, &
     &                 lwork, info)
       INTEGER :: m, n, nrhs, lda, ldb, rank, lwork, info
       REAL(8) :: a(lda,*), b(ldb,*), s(*), rcond, work(*)
     END SUBROUTINE dgelss
  END INTERFACE
  !
CONTAINS
!>
!! Quadrature points on the circle: z_j = center + radius * exp(i theta_j),
!! theta_j = 2 pi (j - 1/2) / nq (j = 1, ..., nq).
!! Nothing is done if nq < 1.
!!
SUBROUTINE komega_ss_points(nq, center, radius, z) BIND(C)
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nq
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: center
  REAL(C_DOUBLE),INTENT(IN) :: radius
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: z(*)
  !
  INTEGER :: iq
  REAL(8) :: theta
  !
  DO iq = 1, nq
     theta = 2d0 * pi * (DBLE(iq) - 0.5d0) / DBLE(nq)
     z(iq) = center + radius * CMPLX(COS(theta), SIN(theta), KIND(0d0))
  END DO
  !
END SUBROUTINE komega_ss_points
!>
!! Eigenvalues of H inside the circle and their weights.
!!
!! Input: g(a,b,j) = u_a^dagger (z_j - H)^{-1} v_b at the quadrature points
!! z_j of komega_ss_points; for the right-hand side v_b, g(:,b,:) is the
!! projected solution x(1:nl,1:nq) of the shifted solver with r_l = u^dagger r.
!!
!! With zeta_j = exp(i theta_j) and xi = (lambda - center) / radius, the
!! moments M_k = (1/nq) sum_j zeta_j^(k+1) g(:,:,j)  (k = 0, ..., 2 nmom - 1)
!! are sum_i [R_i / radius / (1 + xi_i^nq)] xi_i^k, where R_i is the residue
!! of g at the eigenvalue lambda_i (for a Hermitian H,
!! R_i(a,b) = <u_a|phi_i><phi_i|v_b>). The factor 1 / (1 + xi^nq) is the
!! quadrature: about 1 inside the circle and small outside. xi_i are the
!! eigenvalues of the pencil of the block Hankel matrices
!! T0 = (M_{i+j-2}), T1 = (M_{i+j-1}) (size nl*nmom), which is reduced with
!! the singular value decomposition of T0 (singular values <= tol * largest
!! are dropped).
!!
!! status(1): 0 success; 1 invalid argument; 2 LAPACK failed;
!!            3 NaN or Inf in the input.
!! status(2): numerical rank of T0. If it equals nl*nmom, the Hankel
!!            matrices may be too small for the eigenvalues in and around
!!            the circle: increase nmom (or nl).
!!
SUBROUTINE komega_ss_eig(nq, nl, center, radius, g, nmom, tol, neig, eig, weight, status) BIND(C)
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nq, nl, nmom
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: center
  REAL(C_DOUBLE),INTENT(IN) :: radius, tol
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: g(nl,nl,nq)
  INTEGER(C_INT),INTENT(OUT) :: neig
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: eig(nl*nmom), weight(nl,nl,nl*nmom)
  INTEGER(C_INT),INTENT(OUT) :: status(2)
  !
  INTEGER :: n, n2, nrank, iq, imom, jmom, ii, jj, kk, ll, info, lwork
  INTEGER,ALLOCATABLE :: ipiv(:), idx(:)
  REAL(8) :: theta, gmax, svmin, dmax, rquery(1)
  REAL(8),ALLOCATABLE :: sv(:), rwork(:), amp(:,:), lamp(:,:), xrow(:), ycol(:), &
  &                      nmat(:,:), nrhs(:,:), nsv(:), rwork2(:)
  INTEGER,ALLOCATABLE :: irow(:), icol(:)
  COMPLEX(8) :: zeta, zpow, wtmp, wquery(1), vl(1,1)
  COMPLEX(8),ALLOCATABLE :: mom(:,:,:), t0(:,:), t1(:,:), u(:,:), vt(:,:), &
  &                         b(:,:), q(:,:), qlu(:,:), xi(:), xmat(:,:), &
  &                         lf(:,:), work(:)
  !
  neig = 0
  status(1:2) = 0
  !
  ! Arguments
  !
  IF(nq < 2 .OR. nl < 1 .OR. nmom < 1) THEN
     status(1) = 1
     RETURN
  END IF
  !
  ! (written so that NaN in radius or tol is not taken for a valid value)
  !
  IF(.NOT. (ABS(DBLE(center)) <= HUGE(0d0) .AND. ABS(AIMAG(center)) <= HUGE(0d0) &
  &         .AND. ABS(radius) <= HUGE(0d0) .AND. ABS(tol) <= HUGE(0d0))) THEN
     status(1) = 3
     RETURN
  END IF
  ! (nmom > nq / 2 instead of 2 * nmom > nq, and the bound on nl * nmom:
  ! the products below must not overflow the default integer)
  IF(nmom > nq / 2 .OR. radius <= 0d0 .OR. tol < 0d0 .OR. tol >= 1d0) THEN
     status(1) = 1
     RETURN
  END IF
  IF(nl > (HUGE(1) / 8) / nmom) THEN
     status(1) = 1
     RETURN
  END IF
  !
  n = nl * nmom
  eig(1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  weight(1:nl,1:nl,1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  !
  DO iq = 1, nq
     DO jj = 1, nl
        DO ii = 1, nl
           IF(.NOT. (ABS(DBLE(g(ii,jj,iq))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(g(ii,jj,iq))) <= HUGE(0d0))) status(1) = 3
        END DO
     END DO
  END DO
  IF(status(1) /= 0) RETURN
  !
  ! Moments
  !
  ALLOCATE(mom(nl,nl,0:2*nmom-1), t0(n,n), t1(n,n), u(n,n), vt(n,n), sv(n), &
  &        rwork(5*n), amp(nl,nl), lamp(nl,nl), xrow(nl), ycol(nl), irow(nl), icol(nl))
  !
  ! Equilibration: g(a,b,:) is multiplied by 2**(irow(a) + icol(b)), which
  ! amounts to other lengths of the vectors u_a and v_b. The eigenvalues do
  ! not depend on them and the weights are scaled back at the end, but the
  ! numerical rank is then decided for elements of the order one, whatever
  ! the lengths are. The exponents are those of the least-squares scaling
  ! (Curtis and Reid, J. Inst. Math. Appl. 10, 118 (1972)): x and y minimize
  ! the sum of (log2|g(a,b)| + x(a) + y(b))**2 over the non-zero elements,
  ! |g(a,b)| being the largest element along the quadrature points. Scaling
  ! the rows and the columns of g shifts x and y only, so that the scaled g
  ! is the same (up to the rounding of x and y to integers). Powers of two
  ! with one combined exponent neither round nor overflow on the way.
  !
  amp(1:nl,1:nl) = 0d0
  DO iq = 1, nq
     DO jj = 1, nl
        DO ii = 1, nl
           amp(ii,jj) = MAX(amp(ii,jj), ABS(DBLE(g(ii,jj,iq))), ABS(AIMAG(g(ii,jj,iq))))
        END DO
     END DO
  END DO
  DO jj = 1, nl
     DO ii = 1, nl
        IF(amp(ii,jj) > 0d0) THEN
           lamp(ii,jj) = LOG(amp(ii,jj)) / LOG(2d0)
        ELSE
           lamp(ii,jj) = 0d0
        END IF
     END DO
  END DO
  !
  ! Normal equations of the least squares, N (x, y) = rhs with
  ! N = ((row counts, P), (P^T, column counts)), P being the pattern of the
  ! non-zero elements. N is singular (x + c, y - c on each connected part
  ! of the pattern, and the zero rows and columns): the solution of the
  ! smallest norm is taken. It is computed directly, because a relaxation
  ! converges too slowly for sparse patterns.
  !
  n2 = 2 * nl
  ALLOCATE(nmat(n2,n2), nrhs(n2,1), nsv(n2))
  nmat(1:n2,1:n2) = 0d0
  nrhs(1:n2,1) = 0d0
  DO jj = 1, nl
     DO ii = 1, nl
        IF(amp(ii,jj) > 0d0) THEN
           nmat(ii,ii) = nmat(ii,ii) + 1d0
           nmat(nl+jj,nl+jj) = nmat(nl+jj,nl+jj) + 1d0
           nmat(ii,nl+jj) = 1d0
           nmat(nl+jj,ii) = 1d0
           nrhs(ii,1) = nrhs(ii,1) - lamp(ii,jj)
           nrhs(nl+jj,1) = nrhs(nl+jj,1) - lamp(ii,jj)
        END IF
     END DO
  END DO
  !
  CALL dgelss(n2, n2, 1, nmat, n2, nrhs, n2, nsv, 1d-12, ii, rquery, -1, info)
  IF(info /= 0 .OR. .NOT. (rquery(1) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(rquery(1)))
  ALLOCATE(rwork2(lwork))
  CALL dgelss(n2, n2, 1, nmat, n2, nrhs, n2, nsv, 1d-12, ii, rwork2, lwork, info)
  DEALLOCATE(rwork2)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  xrow(1:nl) = nrhs(1:nl,1)
  ycol(1:nl) = nrhs(nl+1:n2,1)
  !
  ! The solution is verified with the equations themselves (the average of
  ! log2|g| + x + y over each row and over each column must vanish).
  !
  dmax = 0d0
  DO ii = 1, nl
     kk = COUNT(amp(ii,1:nl) > 0d0)
     IF(kk > 0) dmax = MAX(dmax, ABS(SUM(lamp(ii,1:nl) + xrow(ii) + ycol(1:nl), &
     &                                   MASK = amp(ii,1:nl) > 0d0)) / DBLE(kk))
  END DO
  DO jj = 1, nl
     kk = COUNT(amp(1:nl,jj) > 0d0)
     IF(kk > 0) dmax = MAX(dmax, ABS(SUM(lamp(1:nl,jj) + xrow(1:nl) + ycol(jj), &
     &                                   MASK = amp(1:nl,jj) > 0d0)) / DBLE(kk))
  END DO
  IF(.NOT. (dmax <= 1d-3 .AND. MAXVAL(ABS(xrow(1:nl))) < 1d9 .AND. &
  &         MAXVAL(ABS(ycol(1:nl))) < 1d9)) THEN
     status(1) = 2
     RETURN
  END IF
  irow(1:nl) = NINT(xrow(1:nl))
  icol(1:nl) = NINT(ycol(1:nl))
  !
  gmax = 0d0
  mom(1:nl,1:nl,0:2*nmom-1) = CMPLX(0d0, 0d0, KIND(0d0))
  DO iq = 1, nq
     theta = 2d0 * pi * (DBLE(iq) - 0.5d0) / DBLE(nq)
     zeta = CMPLX(COS(theta), SIN(theta), KIND(0d0))
     zpow = zeta
     DO jj = 1, nl
        DO ii = 1, nl
           t0(ii,jj) = CMPLX(SCALE(DBLE(g(ii,jj,iq)), irow(ii) + icol(jj)), &
           &                 SCALE(AIMAG(g(ii,jj,iq)), irow(ii) + icol(jj)), KIND(0d0))
           gmax = MAX(gmax, ABS(DBLE(t0(ii,jj))), ABS(AIMAG(t0(ii,jj))))
        END DO
     END DO
     DO imom = 0, 2 * nmom - 1
        ! (divided by nq before the summation)
        mom(1:nl,1:nl,imom) = mom(1:nl,1:nl,imom) + zpow * (t0(1:nl,1:nl) / DBLE(nq))
        zpow = zpow * zeta
     END DO
  END DO
  DO imom = 0, 2 * nmom - 1
     DO jj = 1, nl
        DO ii = 1, nl
           IF(.NOT. (ABS(DBLE(mom(ii,jj,imom))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(mom(ii,jj,imom))) <= HUGE(0d0))) status(1) = 2
        END DO
     END DO
  END DO
  IF(status(1) /= 0) RETURN
  !
  ! Block Hankel matrices
  !
  DO jmom = 1, nmom
     DO imom = 1, nmom
        t0((imom-1)*nl+1:imom*nl, (jmom-1)*nl+1:jmom*nl) = mom(1:nl,1:nl,imom+jmom-2)
        t1((imom-1)*nl+1:imom*nl, (jmom-1)*nl+1:jmom*nl) = mom(1:nl,1:nl,imom+jmom-1)
     END DO
  END DO
  !
  ! T0 = U S W^dagger (T0 is overwritten)
  !
  CALL zgesvd('S', 'S', n, n, t0, n, sv, u, n, vt, n, wquery, -1, rwork, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  IF(.NOT. (DBLE(wquery(1)) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(DBLE(wquery(1))))
  ALLOCATE(work(lwork))
  CALL zgesvd('S', 'S', n, n, t0, n, sv, u, n, vt, n, work, lwork, rwork, info)
  DEALLOCATE(work)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  !
  nrank = 0
  !
  ! Whatever tol is, what is below the rounding error is noise: each moment
  ! has an error of about (its order + 1) * epsilon * gmax (gmax: the largest
  ! element of the equilibrated g, of the order one unless g = 0), and
  ! the norm of the Hankel matrix is at most n times that. (A resolvent
  ! without a pole near the circle gives moments which are only this error.)
  !
  svmin = MAX(tol * sv(1), DBLE(n) * DBLE(2 * nmom + 2) * EPSILON(1d0) * gmax)
  IF(sv(1) > 0d0) nrank = COUNT(sv(1:n) > svmin)
  status(2) = nrank
  IF(nrank == 0) RETURN
  !
  ! B = S^{-1/2} U^dagger T1 W S^{-1/2}
  !
  ALLOCATE(b(nrank,nrank), q(nrank,nrank), qlu(nrank,nrank), xi(nrank), &
  &        xmat(nrank,nl), lf(nl,nrank), ipiv(nrank), idx(nrank))
  b(1:nrank,1:nrank) = MATMUL(MATMUL(CONJG(TRANSPOSE(u(1:n,1:nrank))), t1(1:n,1:n)), &
  &                           CONJG(TRANSPOSE(vt(1:nrank,1:n))))
  DO jj = 1, nrank
     DO ii = 1, nrank
        ! (not SQRT(sv(ii) * sv(jj)): the product can overflow or underflow)
        b(ii,jj) = b(ii,jj) / SQRT(sv(ii)) / SQRT(sv(jj))
     END DO
  END DO
  !
  ! Eigenvalues xi and right eigenvectors Q of B
  !
  CALL zgeev('N', 'V', nrank, b, nrank, xi, vl, 1, q, nrank, wquery, -1, rwork, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  IF(.NOT. (DBLE(wquery(1)) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(DBLE(wquery(1))))
  ALLOCATE(work(lwork))
  CALL zgeev('N', 'V', nrank, b, nrank, xi, vl, 1, q, nrank, work, lwork, rwork, info)
  DEALLOCATE(work)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  !
  ! Residues: with the rows of Q^{-1} as the left eigenvectors,
  ! R_i / radius / (1 + xi_i^nq) = [U S^{1/2} Q](1:nl,i) [Q^{-1} S^{1/2} W^dagger](i,1:nl)
  ! (a degenerate eigenvalue needs no special treatment in this form).
  !
  DO ii = 1, nrank
     xmat(ii,1:nl) = SQRT(sv(ii)) * vt(ii,1:nl)
  END DO
  qlu(1:nrank,1:nrank) = q(1:nrank,1:nrank)
  CALL zgesv(nrank, nl, qlu, nrank, ipiv, xmat, nrank, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  DO ii = 1, nrank
     u(1:nl,ii) = SQRT(sv(ii)) * u(1:nl,ii)
  END DO
  lf(1:nl,1:nrank) = MATMUL(u(1:nl,1:nrank), q(1:nrank,1:nrank))
  !
  ! Eigenvalues inside the circle, sorted by the real part (then by the
  ! imaginary part)
  !
  DO ii = 1, nrank
     IF(.NOT. (ABS(DBLE(xi(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(xi(ii))) <= HUGE(0d0))) THEN
        status(1) = 2
        RETURN
     END IF
  END DO
  DO ii = 1, nrank
     IF(ABS(xi(ii)) < 1d0) THEN
        neig = neig + 1
        idx(neig) = ii
     END IF
  END DO
  DO ii = 2, neig
     kk = idx(ii)
     jj = ii - 1
     DO WHILE(jj >= 1)
        IF(.NOT. komega_ss_before(xi(kk), xi(idx(jj)))) EXIT
        idx(jj+1) = idx(jj)
        jj = jj - 1
     END DO
     idx(jj+1) = kk
  END DO
  !
  DO ii = 1, neig
     kk = idx(ii)
     eig(ii) = center + radius * xi(kk)
     DO jj = 1, nl
        ! (scaled back; the exponents of radius and of the equilibration are
        !  combined, because each alone can overflow or underflow)
        DO ll = 1, nl
           wtmp = ((lf(ll,kk) * xmat(kk,jj)) * (1d0 + xi(kk)**nq)) * FRACTION(radius)
           weight(ll,jj,ii) = CMPLX( &
           &  SCALE(DBLE(wtmp),  EXPONENT(radius) - irow(ll) - icol(jj)), &
           &  SCALE(AIMAG(wtmp), EXPONENT(radius) - irow(ll) - icol(jj)), KIND(0d0))
        END DO
     END DO
  END DO
  !
  ! Overflow in the results
  !
  DO ii = 1, neig
     IF(.NOT. (ABS(DBLE(eig(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(eig(ii))) <= HUGE(0d0))) &
     &  status(1) = 2
     DO jj = 1, nl
        DO kk = 1, nl
           IF(.NOT. (ABS(DBLE(weight(kk,jj,ii))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(weight(kk,jj,ii))) <= HUGE(0d0))) status(1) = 2
        END DO
     END DO
  END DO
  IF(status(1) /= 0) THEN
     neig = 0
     eig(1:n) = CMPLX(0d0, 0d0, KIND(0d0))
     weight(1:nl,1:nl,1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  END IF
  !
END SUBROUTINE komega_ss_eig
!>
!! Order of the output: smaller real part first, then smaller imaginary part
!!
LOGICAL FUNCTION komega_ss_before(a, b)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: a, b
  !
  IF(DBLE(a) /= DBLE(b)) THEN
     komega_ss_before = DBLE(a) < DBLE(b)
  ELSE
     komega_ss_before = AIMAG(a) < AIMAG(b)
  END IF
  !
END FUNCTION komega_ss_before
!
END MODULE komega_ss
