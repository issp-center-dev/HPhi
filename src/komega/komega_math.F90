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
MODULE komega_math
  !
  IMPLICIT NONE
  !
  INTERFACE
     !
     REAL(8) FUNCTION ddot(n,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*)
       INTEGER          incx,incy,n
     END FUNCTION ddot
     !
     COMPLEX(8) FUNCTION zdotc(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END FUNCTION zdotc
     !
     COMPLEX(8) FUNCTION zdotu(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END FUNCTION zdotu
     !
     SUBROUTINE  dscal(n,da,dx,incx)
       REAL(8) da,dx(*)
       INTEGER          incx,n
     END SUBROUTINE dscal
     !
     SUBROUTINE  zscal(n,za,zx,incx)
       COMPLEX(8) za,zx(*)
       INTEGER        incx,n
     END SUBROUTINE zscal
     !
     SUBROUTINE  zdscal(n,da,zx,incx)
       REAL(8) da
       COMPLEX(8) zx(*)
       INTEGER incx,n
     END SUBROUTINE zdscal
     !
     SUBROUTINE  dcopy(n,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*)
       INTEGER          incx,incy,n
     END SUBROUTINE dcopy
     !
     SUBROUTINE  zcopy(n,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*)
       INTEGER        incx,incy,n
     END SUBROUTINE zcopy
     !
     SUBROUTINE daxpy(n,da,dx,incx,dy,incy)
       REAL(8) dx(*),dy(*),da
       INTEGER          incx,incy,n
     END SUBROUTINE daxpy
     !
     SUBROUTINE zaxpy(n,za,zx,incx,zy,incy)
       COMPLEX(8) zx(*),zy(*),za
       INTEGER        incx,incy,n
     END SUBROUTINE zaxpy
     !
     SUBROUTINE zgemm(transa,transb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
       CHARACTER(1) transa,transb
       INTEGER        m,n,k,lda,ldb,ldc
       COMPLEX(8) alpha,beta,a(lda,*),b(ldb,*),c(ldc,*)
     END SUBROUTINE zgemm
     !
  END INTERFACE
  !
  !> .TRUE. if a scalar is finite
  INTERFACE komega_isfinite
     MODULE PROCEDURE komega_isfinite_r, komega_isfinite_c
  END INTERFACE komega_isfinite
  !
CONTAINS
!
! ddot with MPI allreduce
!
FUNCTION ddotMPI(n,dx,dy) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: dx(n), dy(n)
  REAL(8) prod
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_prod
#endif
  !
  prod = ddot(n,dx,1,dy,1)
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION ddotMPI
!
! zdotc with MPI allreduce
!
!
! local_prod_out (optional): the contribution of this process, before the
! reduction (for diagnostics).
!
FUNCTION zdotcMPI(n,zx,zy,local_prod_out) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  COMPLEX(8),INTENT(OUT),OPTIONAL :: local_prod_out
  COMPLEX(8) prod
  COMPLEX(8) :: local_prod
  !
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
#if defined(__NO_ZDOT)
  local_prod = DOT_PRODUCT(zx,zy)
#else
  local_prod = zdotc(n,zx,1,zy,1)
#endif
  IF(PRESENT(local_prod_out)) local_prod_out = local_prod
  prod = local_prod
  !
#if defined(__MPI)
  IF(lmpi) THEN
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION zdotcMPI
!
! zdotu with MPI allreduce
!
FUNCTION zdotuMPI(n,zx,zy) RESULT(prod)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  COMPLEX(8) prod
  !
#if defined(__MPI)
  INTEGER :: ierr
  COMPLEX(8) :: local_prod
#endif
  !
#if defined(__NO_ZDOT)
  prod = SUM(zx(1:n) * zy(1:n))
#else
  prod = zdotu(n,zx,1,zy,1)
#endif
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END FUNCTION zdotuMPI
!>
!! All the inner products between two sets of vectors with one MPI allreduce:
!! prod(i,j) = zx(:,i)^* . zy(:,j) (i = 1, ..., m; j = 1, ..., k).
!! Used by the block solver (libkomega_block).
!! work (m x k) is the buffer of the reduction, given by the caller so that
!! nothing is allocated here (it is not referenced without MPI).
!!
SUBROUTINE zgramMPI(n,m,k,zx,zy,prod,work)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, m, k
  COMPLEX(8),INTENT(IN) :: zx(MAX(1,n),*), zy(MAX(1,n),*)
  COMPLEX(8),INTENT(OUT) :: prod(m,k)
  COMPLEX(8) :: work(m,*)
  !
#if defined(__MPI)
  INTEGER :: ierr
#endif
  !
  IF(m < 1 .OR. k < 1) RETURN
  !
  CALL zgemm('C', 'N', m, k, n, CMPLX(1d0, 0d0, KIND(0d0)), zx, MAX(1,n), &
  &          zy, MAX(1,n), CMPLX(0d0, 0d0, KIND(0d0)), prod, m)
  !
#if defined(__MPI)
  IF(lmpi) THEN
     work(1:m,1:k) = prod(1:m,1:k)
     CALL MPI_Allreduce(work, prod, m*k, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm, ierr)
  END IF
#endif
  !
END SUBROUTINE zgramMPI
!
! MAXVAL with MPI allreduce (for real(8))
!
FUNCTION dabsmax(array, n) RESULT(maxarray)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: array(n)
  REAL(8) maxarray
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_maxarray
#endif
  !
  maxarray = MAXVAL(ABS(array))
  !
#if defined(__MPI)
  IF(lmpi) THEN
     local_maxarray = maxarray
     CALL MPI_Allreduce(local_maxarray, maxarray, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
  END IF
#endif
  !
END FUNCTION dabsmax
!>
!! Logical AND of a flag over all processes (the flag itself without MPI).
!! A decision to stop the iteration must be the same on every process;
!! otherwise the remaining processes wait forever in the next reduction.
!! Use this for a test on data which may differ between processes
!! (e.g. the projected vectors r_l and x when they are distributed).
!!
FUNCTION komega_finite_all(lfinite0) RESULT(lfinite)
  !
#if defined(__MPI)
  USE mpi
  USE komega_parameter, ONLY : comm, lmpi
#endif
  !
  IMPLICIT NONE
  !
  LOGICAL,INTENT(IN) :: lfinite0
  LOGICAL :: lfinite
  !
#if defined(__MPI)
  INTEGER :: iflag, iflag_all, ierr
  !
  iflag = 0
  IF(lfinite0) iflag = 1
  iflag_all = iflag
  IF(lmpi) &
  &  CALL MPI_Allreduce(iflag, iflag_all, 1, &
  &                     MPI_INTEGER, MPI_MIN, comm, ierr)
  lfinite = (iflag_all == 1)
#else
  lfinite = lfinite0
#endif
  !
END FUNCTION komega_finite_all
!>
!! .TRUE. if all the elements are finite (neither NaN nor Inf).
!! This is a local test: on data which may differ between processes,
!! combine it with komega_finite_all.
!!
FUNCTION komega_finite_r(n, array) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  REAL(8),INTENT(IN) :: array(n)
  LOGICAL :: lfinite
  !
  INTEGER :: ii
  !
  lfinite = .TRUE.
  DO ii = 1, n
     ! A comparison with NaN is false
     IF(.NOT. (ABS(array(ii)) <= HUGE(0d0))) lfinite = .FALSE.
  END DO
  !
END FUNCTION komega_finite_r
!>
!! Complex version of komega_finite_r
!!
FUNCTION komega_finite_c(n, array) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n
  COMPLEX(8),INTENT(IN) :: array(n)
  LOGICAL :: lfinite
  !
  INTEGER :: ii
  !
  lfinite = .TRUE.
  DO ii = 1, n
     IF(.NOT. (ABS(DBLE(array(ii))) <= HUGE(0d0) .AND. &
     &         ABS(AIMAG(array(ii))) <= HUGE(0d0))) lfinite = .FALSE.
  END DO
  !
END FUNCTION komega_finite_c
!>
!! .TRUE. if a scalar is finite (neither NaN nor Inf). A comparison is used
!! instead of the IEEE modules, whose support depends on the compiler.
!!
FUNCTION komega_isfinite_r(val) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: val
  LOGICAL :: lfinite
  !
  lfinite = ABS(val) <= HUGE(0d0)
  !
END FUNCTION komega_isfinite_r
!>
!! Complex version of komega_isfinite_r
!!
FUNCTION komega_isfinite_c(val) RESULT(lfinite)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: val
  LOGICAL :: lfinite
  !
  lfinite = ABS(DBLE(val)) <= HUGE(0d0) .AND. ABS(AIMAG(val)) <= HUGE(0d0)
  !
END FUNCTION komega_isfinite_c
!
!
! Reductions over a communicator given by the caller, for the modules which
! do not use the state of komega_parameter (komega_kpm, komega_expm).
! lmpi0 = .FALSE.: no communication.
!
!>
!! zdotc with MPI allreduce over comm0
!!
FUNCTION komega_zdotc_comm(n, zx, zy, lmpi0, comm0) RESULT(prod)
#if defined(__MPI)
  USE mpi
#endif
  IMPLICIT NONE
  INTEGER,INTENT(IN) :: n, comm0
  COMPLEX(8),INTENT(IN) :: zx(n), zy(n)
  LOGICAL,INTENT(IN) :: lmpi0
  COMPLEX(8) prod
#if defined(__MPI)
  INTEGER :: ierr
  COMPLEX(8) :: local_prod
#endif
#if defined(__NO_ZDOT)
  prod = DOT_PRODUCT(zx(1:n), zy(1:n))
#else
  prod = zdotc(n,zx,1,zy,1)
#endif
#if defined(__MPI)
  IF(lmpi0) THEN
     local_prod = prod
     CALL MPI_Allreduce(local_prod, prod, 1, &
     &                  MPI_DOUBLE_COMPLEX, MPI_SUM, comm0, ierr)
  END IF
#endif
END FUNCTION komega_zdotc_comm
!>
!! The largest absolute value of the real and imaginary parts of the
!! elements, with MPI allreduce over comm0. NaN or Inf in an element gives a
!! result which is not finite (Inf) on every process.
!!
FUNCTION komega_zabsmax_comm(n, zx, lmpi0, comm0) RESULT(maxarray)
#if defined(__MPI)
  USE mpi
#endif
  IMPLICIT NONE
  INTEGER,INTENT(IN) :: n, comm0
  COMPLEX(8),INTENT(IN) :: zx(n)
  LOGICAL,INTENT(IN) :: lmpi0
  REAL(8) maxarray
  INTEGER :: ii
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_maxarray
#endif
  maxarray = 0d0
  DO ii = 1, n
     ! A comparison with NaN is false: NaN is turned into Inf here,
     ! because MAX and MPI_MAX may drop it.
     IF(ABS(DBLE(zx(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(zx(ii))) <= HUGE(0d0)) THEN
        maxarray = MAX(maxarray, ABS(DBLE(zx(ii))), ABS(AIMAG(zx(ii))))
     ELSE
        maxarray = HUGE(0d0)
        maxarray = maxarray * 2d0
     END IF
  END DO
#if defined(__MPI)
  IF(lmpi0) THEN
     local_maxarray = maxarray
     CALL MPI_Allreduce(local_maxarray, maxarray, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm0, ierr)
  END IF
#endif
END FUNCTION komega_zabsmax_comm
!
! The smallest nonzero absolute value of the real and imaginary parts of
! the elements, over the processes of comm0 (if lmpi0); HUGE if there is
! none. NaN and Inf are skipped (see komega_zabsmax_comm for them).
!
FUNCTION komega_zabsmin_comm(n, zx, lmpi0, comm0) RESULT(minarray)
#if defined(__MPI)
  USE mpi
#endif
  IMPLICIT NONE
  INTEGER,INTENT(IN) :: n, comm0
  COMPLEX(8),INTENT(IN) :: zx(n)
  LOGICAL,INTENT(IN) :: lmpi0
  REAL(8) minarray
  INTEGER :: ii
  REAL(8) :: x
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: local_minarray
#endif
  minarray = HUGE(0d0)
  DO ii = 1, n
     x = ABS(DBLE(zx(ii)))
     IF(x > 0d0 .AND. x < minarray) minarray = x
     x = ABS(AIMAG(zx(ii)))
     IF(x > 0d0 .AND. x < minarray) minarray = x
  END DO
#if defined(__MPI)
  IF(lmpi0) THEN
     local_minarray = minarray
     CALL MPI_Allreduce(local_minarray, minarray, 1, &
     &                  MPI_DOUBLE_PRECISION, MPI_MIN, comm0, ierr)
  END IF
#endif
END FUNCTION komega_zabsmin_comm
!>
!! Logical AND of a flag over the processes of comm0 (see komega_finite_all)
!!
FUNCTION komega_all_comm(lflag0, lmpi0, comm0) RESULT(lflag)
#if defined(__MPI)
  USE mpi
#endif
  IMPLICIT NONE
  LOGICAL,INTENT(IN) :: lflag0, lmpi0
  INTEGER,INTENT(IN) :: comm0
  LOGICAL :: lflag
#if defined(__MPI)
  INTEGER :: iflag, iflag_all, ierr
  iflag = 0
  IF(lflag0) iflag = 1
  iflag_all = iflag
  IF(lmpi0) &
  &  CALL MPI_Allreduce(iflag, iflag_all, 1, &
  &                     MPI_INTEGER, MPI_MIN, comm0, ierr)
  lflag = (iflag_all == 1)
#else
  lflag = lflag0
#endif
END FUNCTION komega_all_comm
!>
!! Element-wise maximum of a real array over all the processes, in place.
!! (With x and - x in the array this gives the largest and the smallest
!! value, i.e. whether a parameter is the same on all the processes.)
!! The elements must not be NaN.
!!
SUBROUTINE komega_dmax_comm(n, x, lmpi0, comm0)
  !
#if defined(__MPI)
  USE mpi
#endif
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: n, comm0
  REAL(8),INTENT(INOUT) :: x(n)
  LOGICAL,INTENT(IN) :: lmpi0
  !
#if defined(__MPI)
  INTEGER :: ierr
  REAL(8) :: xloc(n)
  !
  IF(lmpi0) THEN
     xloc(1:n) = x(1:n)
     CALL MPI_Allreduce(xloc, x, n, &
     &                  MPI_DOUBLE_PRECISION, MPI_MAX, comm0, ierr)
  END IF
#endif
  !
END SUBROUTINE komega_dmax_comm
end MODULE komega_math
