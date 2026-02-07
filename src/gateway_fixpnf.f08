!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine FIXPNF  (normal flow, dense).
!
! MATLAB call:
!   [Y,IFLAG,ARCRE,ARCAE,ANSRE,ANSAE,NFE,ARCLEN,A,SSPAR] = ...
!     fixpnf_mex(N, Y, IFLAG, ARCRE, ARCAE, ANSRE, ANSAE, ...
!                TRACE, A, SSPAR, f_handle, jac_handle)
!
! Inputs  (prhs):
!   1  N       - integer (as double)
!   2  Y       - double(N+1)  [lambda; x0]
!   3  IFLAG   - integer (as double):  0=fixpt, -1=zero, -2=homotopy
!   4  ARCRE   - double
!   5  ARCAE   - double
!   6  ANSRE   - double
!   7  ANSAE   - double
!   8  TRACE   - integer (as double)
!   9  A       - double(N)
!  10  SSPAR   - double(8)
!  11  f_handle   - function_handle  (@f or @rho)
!  12  jac_handle - function_handle  (@fjac or @rhojac)
!
! Outputs (plhs):
!   1  Y       - double(N+1)
!   2  IFLAG   - double
!   3  ARCRE   - double
!   4  ARCAE   - double
!   5  ANSRE   - double
!   6  ANSAE   - double
!   7  NFE     - double
!   8  ARCLEN  - double
!   9  A       - double(N)
!  10  SSPAR   - double(8)
!-----------------------------------------------------------------------
subroutine mexFunction(nlhs, plhs, nrhs, prhs) bind(c, name='mexFunction')
  use iso_c_binding
  use iso_fortran_env, only: real64, int64
  use real_precision, only: r8
  use hompack90, only: fixpnf
  use matlab_mex
  use callback_state
  implicit none

  integer(c_int), intent(in), value :: nlhs, nrhs
  type(c_ptr), dimension(*), intent(in), target :: prhs
  type(c_ptr), dimension(*), intent(out) :: plhs

  ! Local variables
  integer(int64) :: n, iflag, nfe, trace
  real(kind=r8) :: arcre, arcae, ansre, ansae, arclen
  real(kind=r8), allocatable :: y(:), a(:)
  real(kind=r8) :: sspar(8)
  real(real64), pointer, contiguous :: ptr(:)

  ! =====================  input validation  ============================
  if (nrhs < 12) call mexErrMsgTxt('fixpnf_mex requires 12 input arguments')
  if (nlhs < 1)  call mexErrMsgTxt('fixpnf_mex requires at least 1 output argument')

  ! =====================  extract inputs  ==============================
  n     = int(mxGetScalar(prhs(1)), int64)
  iflag = int(mxGetScalar(prhs(3)), int64)
  arcre = mxGetScalar(prhs(4))
  arcae = mxGetScalar(prhs(5))
  ansre = mxGetScalar(prhs(6))
  ansae = mxGetScalar(prhs(7))
  trace = int(mxGetScalar(prhs(8)), int64)

  allocate(y(n+1), a(n))

  ptr => mxGetDoubles(prhs(2));   y = ptr(1:n+1)
  ptr => mxGetDoubles(prhs(9));   a = ptr(1:n)
  ptr => mxGetDoubles(prhs(10));  sspar = ptr(1:8)

  ! =====================  set up callbacks  ============================
  cb_n            = n
  cb_problem_type = iflag
  cb_f_handle     = prhs(11)
  cb_jac_handle   = prhs(12)
  call cb_invalidate_cache()

  ! =====================  call HOMPACK90 driver  =======================
  call fixpnf(n, y, iflag, arcre, arcae, ansre, ansae, &
              trace, a, sspar, nfe, arclen)

  ! =====================  create outputs  ==============================
  ! plhs(1) = Y
  plhs(1) = mxCreateDoubleMatrix(int(n+1, mwSize), 1_mwSize, mxREAL)
  ptr => mxGetDoubles(plhs(1));  ptr = y

  if (nlhs >= 2)  plhs(2)  = mxCreateDoubleScalar(real(iflag, real64))
  if (nlhs >= 3)  plhs(3)  = mxCreateDoubleScalar(arcre)
  if (nlhs >= 4)  plhs(4)  = mxCreateDoubleScalar(arcae)
  if (nlhs >= 5)  plhs(5)  = mxCreateDoubleScalar(ansre)
  if (nlhs >= 6)  plhs(6)  = mxCreateDoubleScalar(ansae)
  if (nlhs >= 7)  plhs(7)  = mxCreateDoubleScalar(real(nfe, real64))
  if (nlhs >= 8)  plhs(8)  = mxCreateDoubleScalar(arclen)

  if (nlhs >= 9) then
    plhs(9) = mxCreateDoubleMatrix(int(n, mwSize), 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(9));  ptr = a
  end if

  if (nlhs >= 10) then
    plhs(10) = mxCreateDoubleMatrix(8_mwSize, 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(10));  ptr = sspar
  end if

  ! =====================  clean up  ====================================
  deallocate(y, a)
  call cb_invalidate_cache()

end subroutine mexFunction
