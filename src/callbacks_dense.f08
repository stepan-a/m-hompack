!-----------------------------------------------------------------------
! Dense callback implementations for HOMPACK90 MEX interface.
!
! These external subroutines match the interfaces declared in the
! HOMOTOPY module.  For fixed-point / zero-finding (IFLAG = 0, -1),
! F and FJAC call back into MATLAB.  For general homotopy (IFLAG=-2),
! RHO, RHOA, RHOJAC call back.  Unused callbacks are stubs.
! FJACS and RHOJS (sparse) are always stubs here.
!-----------------------------------------------------------------------

!=====================================================================
! F(X, V)  --  evaluate F(X), return in V
!=====================================================================
subroutine f(x, v)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int
  use iso_fortran_env, only: real64, int64
  use mex_api
  use callback_state
  implicit none
  real(kind=r8), dimension(:), intent(in)  :: x
  real(kind=r8), dimension(:), intent(out) :: v

  type(c_ptr) :: prhs_call(2), plhs_call(1), mx_x
  real(real64), pointer, contiguous :: x_data(:), v_data(:)
  integer(c_int) :: status
  integer(int64) :: n

  n = cb_n

  ! Create MATLAB column vector for X
  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x)
  x_data(1:n) = x(1:n)

  ! Call:  v = feval(f_handle, x)
  prhs_call(1) = mxDuplicateArray(cb_f_handle)
  prhs_call(2) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 2_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:F: MATLAB callback failed')

  ! Copy result back to V
  call cb_vector(plhs_call(1), n, 'F')
  v_data => mxGetDoubles(plhs_call(1))
  v(1:n) = v_data(1:n)

  ! Clean up
  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine f


!=====================================================================
! FJAC(X, V, K)  --  return K-th column of Jacobian of F at X
!
! Uses caching: on first call (or when X changes), calls MATLAB to
! get the full N x N Jacobian; subsequent calls extract column K.
!=====================================================================
subroutine fjac(x, v, k)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int
  use iso_fortran_env, only: real64, int64
  use mex_api
  use callback_state
  implicit none
  real(kind=r8), dimension(:), intent(in)  :: x
  real(kind=r8), dimension(:), intent(out) :: v
  integer(int64), intent(in) :: k

  type(c_ptr) :: prhs_call(2), plhs_call(1), mx_x
  real(real64), pointer, contiguous :: x_data(:), jac_data(:,:)
  integer(c_int) :: status
  integer(int64) :: n, i
  logical :: need_update

  n = cb_n

  ! Check whether cache is still valid for this X
  need_update = .not. jac_cache_valid
  if (.not. need_update) then
    if (.not. allocated(x_cache)) then
      need_update = .true.
    else if (size(x_cache) /= n) then
      need_update = .true.
    else
      do i = 1, n
        if (x_cache(i) /= x(i)) then
          need_update = .true.
          exit
        end if
      end do
    end if
  end if

  if (need_update) then
    ! Call MATLAB:  J = fjac_handle(x)   returns N x N matrix
    mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
    x_data => mxGetDoubles(mx_x)
    x_data(1:n) = x(1:n)

    prhs_call(1) = mxDuplicateArray(cb_jac_handle)
    prhs_call(2) = mx_x
    status = mexCallMATLAB(1_c_int, plhs_call, 2_c_int, prhs_call, 'feval')
    if (status /= 0) call mexErrMsgTxt('HOMPACK:FJAC: MATLAB callback failed')

    ! (Re)allocate cache
    if (allocated(jac_cache)) deallocate(jac_cache)
    if (allocated(x_cache))   deallocate(x_cache)
    allocate(jac_cache(n, n), x_cache(n))

    ! Copy full Jacobian (column-major) into cache
    call cb_matrix(plhs_call(1), n, n, .false., 'FJAC')
    jac_data(1:n, 1:n) => mxGetDoubles(plhs_call(1))
    jac_cache = jac_data
    x_cache(1:n) = x(1:n)
    jac_cache_valid = .true.

    call mxDestroyArray(prhs_call(1))
    call mxDestroyArray(mx_x)
    call mxDestroyArray(plhs_call(1))
  end if

  ! Extract column K from cache
  v(1:n) = jac_cache(1:n, k)
end subroutine fjac


!=====================================================================
! RHO(A, LAMBDA, X, V)  --  evaluate homotopy map
!=====================================================================
subroutine rho(a, lambda, x, v)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int, c_double
  use iso_fortran_env, only: real64, int64
  use mex_api
  use callback_state
  implicit none
  real(kind=r8), intent(in)       :: a(:), x(:)
  real(kind=r8), intent(in out)   :: lambda
  real(kind=r8), intent(out)      :: v(:)

  type(c_ptr) :: prhs_call(4), plhs_call(1), mx_a, mx_lam, mx_x
  real(real64), pointer, contiguous :: a_data(:), x_data(:), v_data(:)
  integer(c_int) :: status
  integer(int64) :: n

  n = cb_n

  ! Clamp lambda >= 0 (standard HOMPACK convention)
  if (lambda < 0.0_r8) lambda = 0.0_r8

  mx_a = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  a_data => mxGetDoubles(mx_a)
  a_data(1:n) = a(1:n)

  mx_lam = mxCreateDoubleScalar(real(lambda, c_double))

  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x)
  x_data(1:n) = x(1:n)

  ! Call:  v = feval(rho_handle, a, lambda, x)
  prhs_call(1) = mxDuplicateArray(cb_f_handle)
  prhs_call(2) = mx_a
  prhs_call(3) = mx_lam
  prhs_call(4) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 4_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:RHO: MATLAB callback failed')

  call cb_vector(plhs_call(1), n, 'RHO')
  v_data => mxGetDoubles(plhs_call(1))
  v(1:n) = v_data(1:n)

  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_a)
  call mxDestroyArray(mx_lam)
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine rho


!=====================================================================
! RHOA(A, LAMBDA, X)  --  compute A such that RHO(A,LAMBDA,X)=0
!=====================================================================
subroutine rhoa(a, lambda, x)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int, c_double
  use iso_fortran_env, only: real64, int64
  use mex_api
  use callback_state
  implicit none
  real(kind=r8), intent(out)  :: a(:)
  real(kind=r8), intent(in)   :: lambda, x(:)

  type(c_ptr) :: prhs_call(3), plhs_call(1), mx_lam, mx_x
  real(real64), pointer, contiguous :: x_data(:), a_data(:)
  integer(c_int) :: status
  integer(int64) :: n

  n = cb_n

  mx_lam = mxCreateDoubleScalar(real(lambda, c_double))

  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x)
  x_data(1:n) = x(1:n)

  ! Call:  a = feval(rhoa_handle, lambda, x)
  prhs_call(1) = mxDuplicateArray(cb_rhoa_handle)
  prhs_call(2) = mx_lam
  prhs_call(3) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 3_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:RHOA: MATLAB callback failed')

  call cb_vector(plhs_call(1), n, 'RHOA')
  a_data => mxGetDoubles(plhs_call(1))
  a(1:n) = a_data(1:n)

  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_lam)
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine rhoa


!=====================================================================
! RHOJAC(A, LAMBDA, X, V, K)  --  K-th column of [dRHO/dlam, dRHO/dX]
!
! Caches the full N x (N+1) Jacobian, same strategy as FJAC.
!=====================================================================
subroutine rhojac(a, lambda, x, v, k)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int, c_double
  use iso_fortran_env, only: real64, int64
  use mex_api
  use callback_state
  implicit none
  real(kind=r8), intent(in)       :: a(:), x(:)
  real(kind=r8), intent(in out)   :: lambda
  real(kind=r8), intent(out)      :: v(:)
  integer(int64), intent(in)      :: k

  type(c_ptr) :: prhs_call(4), plhs_call(1), mx_a, mx_lam, mx_x
  real(real64), pointer, contiguous :: a_data(:), x_data(:), jac_data(:,:)
  integer(c_int) :: status
  integer(int64) :: n, i
  logical :: need_update

  n = cb_n

  ! Clamp lambda >= 0
  if (lambda < 0.0_r8) lambda = 0.0_r8

  ! Check cache validity (compare X and LAMBDA)
  need_update = .not. jac_cache_valid
  if (.not. need_update) then
    if (.not. allocated(x_cache)) then
      need_update = .true.
    else if (size(x_cache) /= n) then
      need_update = .true.
    else if (lambda_cache /= lambda) then
      need_update = .true.
    else
      do i = 1, n
        if (x_cache(i) /= x(i)) then
          need_update = .true.
          exit
        end if
      end do
    end if
  end if

  if (need_update) then
    ! Call MATLAB:  J = rhojac_handle(a, lambda, x)
    ! Returns N x (N+1) matrix
    mx_a = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
    a_data => mxGetDoubles(mx_a)
    a_data(1:n) = a(1:n)

    mx_lam = mxCreateDoubleScalar(real(lambda, c_double))

    mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
    x_data => mxGetDoubles(mx_x)
    x_data(1:n) = x(1:n)

    prhs_call(1) = mxDuplicateArray(cb_jac_handle)
    prhs_call(2) = mx_a
    prhs_call(3) = mx_lam
    prhs_call(4) = mx_x
    status = mexCallMATLAB(1_c_int, plhs_call, 4_c_int, prhs_call, 'feval')
    if (status /= 0) call mexErrMsgTxt('HOMPACK:RHOJAC: MATLAB callback failed')

    ! (Re)allocate cache for N x (N+1)
    if (allocated(jac_cache)) deallocate(jac_cache)
    if (allocated(x_cache))   deallocate(x_cache)
    allocate(jac_cache(n, n+1), x_cache(n))

    call cb_matrix(plhs_call(1), n, n + 1, .false., 'RHOJAC')
    jac_data(1:n, 1:n+1) => mxGetDoubles(plhs_call(1))
    jac_cache = jac_data
    x_cache(1:n) = x(1:n)
    lambda_cache = lambda
    jac_cache_valid = .true.

    call mxDestroyArray(prhs_call(1))
    call mxDestroyArray(mx_a)
    call mxDestroyArray(mx_lam)
    call mxDestroyArray(mx_x)
    call mxDestroyArray(plhs_call(1))
  end if

  ! Extract column K
  v(1:n) = jac_cache(1:n, k)
end subroutine rhojac


!=====================================================================
! FJACS  --  stub (not used by dense drivers)
!=====================================================================
subroutine fjacs(x)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  use mex_api
  implicit none
  real(kind=r8), dimension(:), intent(in) :: x
  integer(int64) :: n_dummy
  n_dummy = size(x)
  call mexErrMsgTxt('HOMPACK:FJACS: not implemented for dense drivers')
end subroutine fjacs


!=====================================================================
! RHOJS  --  stub (not used by dense drivers)
!=====================================================================
subroutine rhojs(a, lambda, x)
  use real_precision, only: r8
  use mex_api
  implicit none
  real(kind=r8), intent(in) :: a(:), lambda, x(:)
  real(kind=r8) :: dummy
  dummy = a(1) + lambda + x(1)
  call mexErrMsgTxt('HOMPACK:RHOJS: not implemented for dense drivers')
end subroutine rhojs
