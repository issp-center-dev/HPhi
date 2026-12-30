! A public update normally catches a bad pi_new before it can become pi.
! Inject a non-finite *stored* value after init to exercise the v3.0.0 guard.
program check_bicg_shift
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use komega_bicg, only: komega_bicg_init, komega_bicg_update, komega_bicg_getdiag, komega_bicg_finalize
  use komega_vals_c, only: pi, pi_old
  implicit none
  integer :: which, status(3), stage, iter, seed
  complex(8) :: z(2), x(1,2), r(1), s(1), hr(1), hs(1), projection(1), diag(14)

  z = [1d0, 2d0]
  do which = 1, 2
    ! H = 0. Omit the optional communicator for a local solve even in MPI builds.
    call komega_bicg_init(1, 1, 2, x, z, 2, 1d-12)
    if (which == 1) then
      pi(2) = ieee_value(0d0, ieee_quiet_nan)
    else
      pi_old(2) = ieee_value(0d0, ieee_positive_inf)
    end if
    r = 1; s = 1; hr = 0; hs = 0; projection = 1
    status = 0
    call komega_bicg_update(hr, r, hs, s, x, projection, status)
    call komega_bicg_getdiag(stage, iter, seed, diag)
    call komega_bicg_finalize()
    if (any(status /= [-1, 5, 2]) .or. stage /= 7 .or. iter /= 1 .or. seed /= 1) then
      print *, 'case, status, stage, iter, seed:', which, status, stage, iter, seed
      stop 1
    end if
  end do
end program
