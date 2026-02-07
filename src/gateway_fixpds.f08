!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine FIXPDS (ODE-based, sparse).
!-----------------------------------------------------------------------
subroutine mexFunction(nlhs, plhs, nrhs, prhs) bind(c, name='mexFunction')
  use iso_c_binding
  use iso_fortran_env, only: real64, int64
  use real_precision, only: r8
  use hompack90, only: fixpds
  use matlab_mex
  use callback_state
  implicit none

  integer(c_int), intent(in), value :: nlhs, nrhs
  type(c_ptr), dimension(*), intent(in), target :: prhs
  type(c_ptr), dimension(*), intent(out) :: plhs

  integer(int64) :: n, iflag, nfe, trace, ndima, mode, lenqr
  real(kind=r8)  :: arctol, eps, arclen
  real(kind=r8), allocatable :: y(:), a(:)
  real(real64), pointer, contiguous :: ptr(:)

  if (nrhs < 12) call mexErrMsgTxt('fixpds_mex requires at least 12 input arguments')

  n      = int(mxGetScalar(prhs(1)), int64)
  iflag  = int(mxGetScalar(prhs(3)), int64)
  arctol = mxGetScalar(prhs(4))
  eps    = mxGetScalar(prhs(5))
  trace  = int(mxGetScalar(prhs(6)), int64)
  ndima  = int(mxGetScalar(prhs(8)), int64)
  mode   = int(mxGetScalar(prhs(9)), int64)
  lenqr  = int(mxGetScalar(prhs(10)), int64)

  allocate(y(n+1), a(ndima))
  ptr => mxGetDoubles(prhs(2));  y = ptr(1:n+1)
  ptr => mxGetDoubles(prhs(7));  a = ptr(1:ndima)

  cb_n            = n
  cb_problem_type = iflag
  cb_f_handle     = prhs(11)
  cb_jac_handle   = prhs(12)
  if (nrhs >= 13) then
    cb_rhoa_handle = prhs(13)
  else
    cb_rhoa_handle = c_null_ptr
  end if
  call cb_invalidate_cache()

  call fixpds(n, y, iflag, arctol, eps, trace, a, ndima, &
              nfe, arclen, mode, lenqr)

  plhs(1) = mxCreateDoubleMatrix(int(n+1, mwSize), 1_mwSize, mxREAL)
  ptr => mxGetDoubles(plhs(1));  ptr = y
  if (nlhs >= 2) plhs(2) = mxCreateDoubleScalar(real(iflag, real64))
  if (nlhs >= 3) plhs(3) = mxCreateDoubleScalar(arctol)
  if (nlhs >= 4) plhs(4) = mxCreateDoubleScalar(eps)
  if (nlhs >= 5) plhs(5) = mxCreateDoubleScalar(real(nfe, real64))
  if (nlhs >= 6) plhs(6) = mxCreateDoubleScalar(arclen)
  if (nlhs >= 7) then
    plhs(7) = mxCreateDoubleMatrix(int(ndima, mwSize), 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(7));  ptr = a
  end if

  deallocate(y, a)
  call cb_invalidate_cache()
end subroutine mexFunction
