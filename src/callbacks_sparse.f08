!-----------------------------------------------------------------------
! Sparse callback implementations for HOMPACK90 MEX interface.
!
! FJACS and RHOJS call MATLAB to get a sparse Jacobian, then convert
! from MATLAB's CSC format to HOMPACK's CSR format (MODE=2).
! F, RHO, RHOA call MATLAB the same way as callbacks_dense.
! FJAC, RHOJAC are stubs (not used by sparse drivers).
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
  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x)
  x_data(1:n) = x(1:n)

  prhs_call(1) = mxDuplicateArray(cb_f_handle)
  prhs_call(2) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 2_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:F: MATLAB callback failed')

  call cb_vector(plhs_call(1), n, 'F')
  v_data => mxGetDoubles(plhs_call(1))
  v(1:n) = v_data(1:n)

  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine f


!=====================================================================
! FJAC(X, V, K)  --  stub (not used by sparse drivers)
!=====================================================================
subroutine fjac(x, v, k)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  use mex_api
  implicit none
  real(kind=r8), dimension(:), intent(in)  :: x
  real(kind=r8), dimension(:), intent(out) :: v
  integer(int64), intent(in) :: k
  v(1) = x(1) + dble(k)
  call mexErrMsgTxt('HOMPACK:FJAC: not implemented for sparse drivers')
end subroutine fjac


!=====================================================================
! FJACS(X)  --  evaluate sparse Jacobian of F, store in CSR format
!
! Calls MATLAB: J = feval(cb_jac_handle, x)  -> sparse N x N matrix
! Converts MATLAB CSC to HOMPACK CSR and stores in QRSPARSE,
! ROWPOS, COLPOS (from HOMPACK90_GLOBAL).
!=====================================================================
subroutine fjacs(x)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int
  use iso_fortran_env, only: real64, int64
  use mex_api
  use hompack90_global, only: qrsparse, rowpos, colpos
  use callback_state
  implicit none
  real(kind=r8), dimension(:), intent(in) :: x

  type(c_ptr) :: prhs_call(2), plhs_call(1), mx_x
  real(real64), pointer, contiguous :: x_data(:), vals(:)
  integer(mwIndex), pointer, contiguous :: ir(:), jc(:)
  integer(c_int) :: status
  integer(int64) :: n, nnz, i, col, row, pos
  integer(int64), allocatable :: row_count(:)

  n = cb_n

  ! Call MATLAB:  J = feval(fjacs_handle, x)
  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x)
  x_data(1:n) = x(1:n)

  prhs_call(1) = mxDuplicateArray(cb_jac_handle)
  prhs_call(2) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 2_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:FJACS: MATLAB callback failed')

  ! Get sparse data directly via typed pointers (no TRANSFER hack)
  call cb_matrix(plhs_call(1), n, n, .true., 'FJACS')
  jc => mxGetJc(plhs_call(1))      ! N+1 entries, 0-based
  ir => mxGetIr(plhs_call(1))      ! nnz entries, 0-based row indices
  vals => mxGetDoubles(plhs_call(1))
  nnz = int(jc(n+1))
  if (nnz > size(colpos, kind=int64)) &
       call mexErrMsgTxt('HOMPACK:FJACS: the matrix has more nonzero elements than LENQR')

  ! Convert CSC -> CSR
  ! Step 1: Count entries per row
  allocate(row_count(n))
  row_count = 0
  do i = 1, nnz
    row_count(int(ir(i)) + 1) = row_count(int(ir(i)) + 1) + 1
  end do

  ! Step 2: Build ROWPOS (1-based cumulative)
  rowpos(1) = 1
  do i = 1, n
    rowpos(i+1) = rowpos(i) + row_count(i)
  end do

  ! Step 3: Fill QRSPARSE and COLPOS row by row
  row_count = 0
  do col = 1, n
    do i = int(jc(col)) + 1, int(jc(col+1))
      row = int(ir(i)) + 1
      pos = rowpos(row) + row_count(row)
      qrsparse(pos) = vals(i)
      colpos(pos) = col
      row_count(row) = row_count(row) + 1
    end do
  end do

  deallocate(row_count)
  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine fjacs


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
  if (lambda < 0.0_r8) lambda = 0.0_r8

  mx_a = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  a_data => mxGetDoubles(mx_a);  a_data(1:n) = a(1:n)
  mx_lam = mxCreateDoubleScalar(real(lambda, c_double))
  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x);  x_data(1:n) = x(1:n)

  prhs_call(1) = mxDuplicateArray(cb_f_handle)
  prhs_call(2) = mx_a
  prhs_call(3) = mx_lam
  prhs_call(4) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 4_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:RHO: MATLAB callback failed')

  call cb_vector(plhs_call(1), n, 'RHO')
  v_data => mxGetDoubles(plhs_call(1));  v(1:n) = v_data(1:n)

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
  x_data => mxGetDoubles(mx_x);  x_data(1:n) = x(1:n)

  prhs_call(1) = mxDuplicateArray(cb_rhoa_handle)
  prhs_call(2) = mx_lam
  prhs_call(3) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 3_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:RHOA: MATLAB callback failed')

  call cb_vector(plhs_call(1), n, 'RHOA')
  a_data => mxGetDoubles(plhs_call(1));  a(1:n) = a_data(1:n)

  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_lam)
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine rhoa


!=====================================================================
! RHOJAC(A, LAMBDA, X, V, K)  --  stub (not used by sparse drivers)
!=====================================================================
subroutine rhojac(a, lambda, x, v, k)
  use real_precision, only: r8
  use iso_fortran_env, only: int64
  use mex_api
  implicit none
  real(kind=r8), intent(in)       :: a(:), x(:)
  real(kind=r8), intent(in out)   :: lambda
  real(kind=r8), intent(out)      :: v(:)
  integer(int64), intent(in)      :: k
  v(1) = a(1) + lambda + x(1) + dble(k)
  call mexErrMsgTxt('HOMPACK:RHOJAC: not implemented for sparse drivers')
end subroutine rhojac


!=====================================================================
! RHOJS(A, LAMBDA, X)  --  evaluate sparse Jacobian of homotopy map
!
! Calls MATLAB: J = feval(cb_jac_handle, a, lambda, x)
!   -> sparse N x (N+1) matrix
! Converts CSC -> CSR and stores in QRSPARSE, ROWPOS, COLPOS.
!=====================================================================
subroutine rhojs(a, lambda, x)
  use real_precision, only: r8
  use iso_c_binding, only: c_ptr, c_int, c_double
  use iso_fortran_env, only: real64, int64
  use mex_api
  use hompack90_global, only: qrsparse, rowpos, colpos
  use callback_state
  implicit none
  real(kind=r8), intent(in) :: a(:), lambda, x(:)

  type(c_ptr) :: prhs_call(4), plhs_call(1), mx_a, mx_lam, mx_x
  real(real64), pointer, contiguous :: a_data(:), x_data(:), vals(:)
  integer(mwIndex), pointer, contiguous :: ir(:), jc(:)
  integer(c_int) :: status
  integer(int64) :: n, ncols, nnz, i, col, row, pos
  integer(int64), allocatable :: row_count(:)

  n = cb_n
  ncols = n + 1

  ! Call MATLAB: J = feval(rhojs_handle, a, lambda, x)
  mx_a = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  a_data => mxGetDoubles(mx_a);  a_data(1:n) = a(1:n)
  mx_lam = mxCreateDoubleScalar(real(lambda, c_double))
  mx_x = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
  x_data => mxGetDoubles(mx_x);  x_data(1:n) = x(1:n)

  prhs_call(1) = mxDuplicateArray(cb_jac_handle)
  prhs_call(2) = mx_a
  prhs_call(3) = mx_lam
  prhs_call(4) = mx_x
  status = mexCallMATLAB(1_c_int, plhs_call, 4_c_int, prhs_call, 'feval')
  if (status /= 0) call mexErrMsgTxt('HOMPACK:RHOJS: MATLAB callback failed')

  ! Get sparse data directly via typed pointers
  call cb_matrix(plhs_call(1), n, ncols, .true., 'RHOJS')
  jc => mxGetJc(plhs_call(1))
  ir => mxGetIr(plhs_call(1))
  vals => mxGetDoubles(plhs_call(1))
  nnz = int(jc(ncols + 1))
  if (nnz > size(colpos, kind=int64)) &
       call mexErrMsgTxt('HOMPACK:RHOJS: the matrix has more nonzero elements than LENQR')

  ! Convert CSC -> CSR
  allocate(row_count(n))
  row_count = 0
  do i = 1, nnz
    row_count(int(ir(i)) + 1) = row_count(int(ir(i)) + 1) + 1
  end do

  rowpos(1) = 1
  do i = 1, n
    rowpos(i+1) = rowpos(i) + row_count(i)
  end do

  row_count = 0
  do col = 1, ncols
    do i = int(jc(col)) + 1, int(jc(col+1))
      row = int(ir(i)) + 1
      pos = rowpos(row) + row_count(row)
      qrsparse(pos) = vals(i)
      colpos(pos) = col
      row_count(row) = row_count(row) + 1
    end do
  end do

  deallocate(row_count)
  call mxDestroyArray(prhs_call(1))
  call mxDestroyArray(mx_a)
  call mxDestroyArray(mx_lam)
  call mxDestroyArray(mx_x)
  call mxDestroyArray(plhs_call(1))
end subroutine rhojs
