!-----------------------------------------------------------------------
! Polynomial-specific callback implementations for POLSYS1H.
!
! Only RHO and RHOJAC are used by POLSYS1H.  They access the
! polynomial data via HOMPACK90_GLOBAL arrays (IPAR, PAR) which
! are set up internally by POLSYS1H before calling FIXPNF.
! All other subroutines are stubs.
!-----------------------------------------------------------------------

subroutine f(x, v)
  use hompack90  ! Force build ordering (Meson tracks this module)
  use real_precision, only: r8
  implicit none
  real(kind=r8), intent(in)  :: x(:)
  real(kind=r8), intent(out) :: v(:)
  v(1) = x(1)
end subroutine f

subroutine fjac(x, v, k)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  implicit none
  real(kind=r8), intent(in)  :: x(:)
  real(kind=r8), intent(out) :: v(:)
  integer(int64), intent(in) :: k
  v(1) = x(1) + dble(k)
end subroutine fjac

subroutine rho(a, lambda, x, v)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  use hompack90_global, only: ipar, par
  implicit none
  real(kind=r8), intent(in)      :: a(:), x(:)
  real(kind=r8), intent(in out)  :: lambda
  real(kind=r8), intent(out)     :: v(:)
  interface
    subroutine hfunp(n, a, lambda, x)
      use real_precision
      use iso_fortran_env, only: int64
      integer(int64), intent(in) :: n
      real(kind=r8), intent(in) :: a(2*n), lambda, x(2*n)
    end subroutine hfunp
  end interface
  integer(int64) :: j, npol
  if (lambda < 0.0) lambda = 0.0
  npol = ipar(1)
  call hfunp(npol, a, lambda, x)
  do j = 1, 2*npol
    v(j) = par(ipar(3 + (4-1)) + (j-1))
  end do
end subroutine rho

subroutine rhoa(a, lambda, x)
  use real_precision, only: r8
  implicit none
  real(kind=r8), intent(out) :: a(:)
  real(kind=r8), intent(in)  :: lambda, x(:)
  a(1) = lambda + x(1)
end subroutine rhoa

subroutine rhojac(a, lambda, x, v, k)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  use hompack90_global, only: ipar, par
  implicit none
  real(kind=r8), intent(in)      :: a(:), x(:)
  real(kind=r8), intent(in out)  :: lambda
  real(kind=r8), intent(out)     :: v(:)
  integer(int64), intent(in) :: k
  interface
    subroutine hfunp(n, a, lambda, x)
      use real_precision
      use iso_fortran_env, only: int64
      integer(int64), intent(in) :: n
      real(kind=r8), intent(in) :: a(2*n), lambda, x(2*n)
    end subroutine hfunp
  end interface
  integer(int64) :: j, npol, n2
  npol = ipar(1)
  n2 = 2*npol
  if (k == 1) then
    if (lambda < 0.0) lambda = 0.0
    call hfunp(npol, a, lambda, x)
    do j = 1, n2
      v(j) = par(ipar(3 + (6-1)) + (j-1))
    end do
  else
    do j = 1, n2
      v(j) = par(ipar(3 + (5-1)) + (j-1) + n2*(k-2))
    end do
  end if
end subroutine rhojac

subroutine fjacs(x)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  implicit none
  real(kind=r8), intent(in) :: x(:)
  integer(int64) :: n_dummy
  n_dummy = size(x, kind=int64)
end subroutine fjacs

subroutine rhojs(a, lambda, x)
  use real_precision, only: r8
  implicit none
  real(kind=r8), intent(in) :: a(:), lambda, x(:)
  real(kind=r8) :: dummy
  dummy = a(1) + lambda + x(1)
end subroutine rhojs
