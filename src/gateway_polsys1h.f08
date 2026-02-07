!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine POLSYS1H (polynomial systems).
!
! MATLAB call:
!   [LAMBDA, ROOTS_flat, ARCLEN, NFE, IFLG1, IFLG2] = ...
!     polsys1h_mex(N, MAXT, TOTDG, NUMT, COEF, KDEG, ...
!                   IFLG1, IFLG2, EPSBIG, EPSSML, SSPAR, NUMRR)
!-----------------------------------------------------------------------
subroutine mexFunction(nlhs, plhs, nrhs, prhs) bind(c, name='mexFunction')
  use iso_c_binding
  use iso_fortran_env, only: real64, int64
  use real_precision, only: r8
  use hompack90, only: polsys1h
  use matlab_mex
  implicit none

  integer(c_int), intent(in), value :: nlhs, nrhs
  type(c_ptr), dimension(*), intent(in), target :: prhs
  type(c_ptr), dimension(*), intent(out) :: plhs

  integer(int64) :: n, maxt, totdg, iflg1, numrr
  real(kind=r8) :: epsbig, epssml
  real(kind=r8) :: sspar(8)

  integer(int64), allocatable :: numt(:), kdeg(:,:,:), iflg2(:), nfe_arr(:)
  real(kind=r8), allocatable :: coef(:,:), lambda(:)
  real(kind=r8), allocatable :: roots(:,:,:), arclen(:)

  real(real64), pointer, contiguous :: ptr(:)
  integer(mwSize) :: total_elems
  integer(int64) :: i, j, k, l, idx

  if (nrhs < 12) call mexErrMsgTxt('polsys1h_mex requires 12 input arguments')

  ! Extract scalar inputs
  n     = int(mxGetScalar(prhs(1)), int64)
  maxt  = int(mxGetScalar(prhs(2)), int64)
  totdg = int(mxGetScalar(prhs(3)), int64)
  iflg1 = int(mxGetScalar(prhs(7)), int64)
  epsbig = mxGetScalar(prhs(9))
  epssml = mxGetScalar(prhs(10))
  numrr = int(mxGetScalar(prhs(12)), int64)

  ptr => mxGetDoubles(prhs(11));  sspar = ptr(1:8)

  ! Allocate arrays
  allocate(numt(n), coef(n, maxt), kdeg(n, n+1, maxt))
  allocate(iflg2(totdg), lambda(totdg), roots(2, n+1, totdg))
  allocate(arclen(totdg), nfe_arr(totdg))

  ! Extract NUMT (double -> integer)
  ptr => mxGetDoubles(prhs(4))
  do i = 1, n
    numt(i) = int(ptr(i), int64)
  end do

  ! Extract COEF (N x MAXT, column-major)
  ptr => mxGetDoubles(prhs(5))
  coef = reshape(ptr(1:n*maxt), [n, maxt])

  ! Extract KDEG (double -> integer, 3D)
  ! MATLAB passes N*(N+1)*MAXT doubles in column-major order
  ! matching Fortran's KDEG(N, N+1, MAXT) layout.
  ptr => mxGetDoubles(prhs(6))
  idx = 1
  do k = 1, maxt
    do l = 1, n+1
      do j = 1, n
        kdeg(j, l, k) = int(ptr(idx), int64)
        idx = idx + 1
      end do
    end do
  end do

  ! Extract IFLG2 (double -> integer)
  ptr => mxGetDoubles(prhs(8))
  do i = 1, totdg
    iflg2(i) = int(ptr(i), int64)
  end do

  ! Call POLSYS1H
  call polsys1h(n, numt, coef, kdeg, iflg1, iflg2, &
                epsbig, epssml, sspar, numrr, &
                lambda, roots, arclen, nfe_arr)

  ! Create outputs
  ! 1: LAMBDA (TOTDG x 1)
  plhs(1) = mxCreateDoubleMatrix(int(totdg, mwSize), 1_mwSize, mxREAL)
  ptr => mxGetDoubles(plhs(1));  ptr = lambda

  ! 2: ROOTS flat (2*(N+1)*TOTDG x 1), reshape in MATLAB
  if (nlhs >= 2) then
    total_elems = int(2 * (n+1) * totdg, mwSize)
    plhs(2) = mxCreateDoubleMatrix(total_elems, 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(2))
    ptr(1:total_elems) = reshape(roots, [int(total_elems)])
  end if

  ! 3: ARCLEN (TOTDG x 1)
  if (nlhs >= 3) then
    plhs(3) = mxCreateDoubleMatrix(int(totdg, mwSize), 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(3));  ptr = arclen
  end if

  ! 4: NFE (TOTDG x 1, integer -> double)
  if (nlhs >= 4) then
    plhs(4) = mxCreateDoubleMatrix(int(totdg, mwSize), 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(4))
    do i = 1, totdg
      ptr(i) = real(nfe_arr(i), real64)
    end do
  end if

  ! 5: IFLG1 (scalar)
  if (nlhs >= 5) plhs(5) = mxCreateDoubleScalar(real(iflg1, real64))

  ! 6: IFLG2 (TOTDG x 1, integer -> double)
  if (nlhs >= 6) then
    plhs(6) = mxCreateDoubleMatrix(int(totdg, mwSize), 1_mwSize, mxREAL)
    ptr => mxGetDoubles(plhs(6))
    do i = 1, totdg
      ptr(i) = real(iflg2(i), real64)
    end do
  end if

  deallocate(numt, coef, kdeg, iflg2, lambda, roots, arclen, nfe_arr)
end subroutine mexFunction
