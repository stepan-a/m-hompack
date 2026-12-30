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
  use iso_c_binding, only: c_ptr, c_null_ptr, c_int
  use mex_api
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

  ! The functions of the user can return anything: the two procedures below stop
  ! with an error, or convert the value, where reading it as the expected array
  ! would read or write outside of it. NAME is the HOMPACK90 name of the function.

  ! Vector of N real doubles, stored in full.
  subroutine cb_vector(p, n, name)
    type(c_ptr), intent(inout) :: p
    integer(int64), intent(in) :: n
    character(len=*), intent(in) :: name
    call cb_real_double(p, name)
    if (int(mxGetNumberOfElements(p), int64) /= n) &
         call mexErrMsgTxt('HOMPACK:' // name // ': the function must return a vector with N elements')
    call cb_storage(p, .false., name)
  end subroutine cb_vector

  ! M x N matrix of real doubles. It is converted if its storage, sparse or full, is
  ! not the expected one.
  subroutine cb_matrix(p, m, n, sparse, name)
    type(c_ptr), intent(inout) :: p
    integer(int64), intent(in) :: m, n
    logical, intent(in) :: sparse
    character(len=*), intent(in) :: name
    call cb_real_double(p, name)
    if (int(mxGetM(p), int64) /= m .or. int(mxGetN(p), int64) /= n) then
      if (m == n) then
        call mexErrMsgTxt('HOMPACK:' // name // ': the function must return an N x N matrix')
      else
        call mexErrMsgTxt('HOMPACK:' // name // ': the function must return an N x (N+1) matrix')
      end if
    end if
    call cb_storage(p, sparse, name)
  end subroutine cb_matrix

  subroutine cb_real_double(p, name)
    type(c_ptr), intent(in) :: p
    character(len=*), intent(in) :: name
    if (.not. mxIsDouble(p) .or. mxIsComplex(p)) &
         call mexErrMsgTxt('HOMPACK:' // name // ': the function must return real doubles')
  end subroutine cb_real_double

  subroutine cb_storage(p, sparse, name)
    type(c_ptr), intent(inout) :: p
    logical, intent(in) :: sparse
    character(len=*), intent(in) :: name
    type(c_ptr) :: prhs_call(1), plhs_call(1)
    integer(c_int) :: status
    if (mxIsSparse(p) .eqv. sparse) return
    prhs_call(1) = p
    if (sparse) then
      status = mexCallMATLAB(1_c_int, plhs_call, 1_c_int, prhs_call, 'sparse')
    else
      status = mexCallMATLAB(1_c_int, plhs_call, 1_c_int, prhs_call, 'full')
    end if
    if (status /= 0) call mexErrMsgTxt('HOMPACK:' // name // ': conversion of the returned value failed')
    call mxDestroyArray(p)
    p = plhs_call(1)
  end subroutine cb_storage

end module callback_state
