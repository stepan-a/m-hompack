!-----------------------------------------------------------------------
! Module CALLBACK_STATE
!
! Stores MATLAB function handle pointers and Jacobian cache for the
! MEX callback mechanism. The gateway sets the handles before calling
! a HOMPACK90 driver; the user subroutines (F, FJAC, etc.) read them
! to call back into MATLAB via mexCallMATLAB / feval.
!-----------------------------------------------------------------------
module callback_state
  use hompack90  ! Force build ordering (Meson tracks this module)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_null_ptr
  use iso_fortran_env, only: int64
  implicit none

  ! MATLAB function handle pointers (set by gateway before driver call)
  type(c_ptr) :: cb_f_handle = c_null_ptr    ! @f  or @rho
  type(c_ptr) :: cb_jac_handle = c_null_ptr  ! @fjac or @rhojac
  type(c_ptr) :: cb_rhoa_handle = c_null_ptr ! @rhoa  (only FIXPDF homotopy)

  ! Problem configuration (set by gateway)
  integer(int64) :: cb_n = 0             ! problem dimension N
  integer(int64) :: cb_problem_type = 0  ! IFLAG: 0=fixpt,-1=zero,-2=hom

  ! Jacobian cache  --  HOMPACK calls FJAC(X,V,K) for K=1..N with the
  ! same X.  We call MATLAB once to get the full Jacobian and cache it.
  real(kind=r8), allocatable :: jac_cache(:,:)
  real(kind=r8), allocatable :: x_cache(:)
  real(kind=r8) :: lambda_cache = -999.0_r8
  logical :: jac_cache_valid = .false.

contains

  subroutine cb_invalidate_cache()
    jac_cache_valid = .false.
  end subroutine cb_invalidate_cache

  subroutine cb_cleanup()
    if (allocated(jac_cache)) deallocate(jac_cache)
    if (allocated(x_cache))   deallocate(x_cache)
    jac_cache_valid = .false.
    cb_f_handle = c_null_ptr
    cb_jac_handle = c_null_ptr
    cb_rhoa_handle = c_null_ptr
    cb_n = 0
  end subroutine cb_cleanup

end module callback_state
