#include "fintrf.h"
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
      SUBROUTINE MEXFUNCTION(NLHS, PLHS, NRHS, PRHS)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90, ONLY : FIXPNF
      USE CALLBACK_STATE
      IMPLICIT NONE

      mwPointer PLHS(*), PRHS(*)
      INTEGER   NLHS, NRHS

! --- MEX API declarations ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar
      mwPointer mxGetPr
      REAL*8    mxGetScalar

! --- local variables ---
      INTEGER       :: N, IFLAG, NFE, TRACE
      REAL (KIND=R8) :: ARCRE, ARCAE, ANSRE, ANSAE, ARCLEN
      REAL (KIND=R8), ALLOCATABLE :: Y(:), A(:)
      REAL (KIND=R8) :: SSPAR(8)
      mwSize :: n_sz, np1_sz, eight_sz

! =====================  input validation  ============================
      IF (NRHS .LT. 12) THEN
        CALL mexErrMsgTxt( &
          'fixpnf_mex requires 12 input arguments')
      END IF
      IF (NLHS .LT. 1) THEN
        CALL mexErrMsgTxt( &
          'fixpnf_mex requires at least 1 output argument')
      END IF

! =====================  extract inputs  ==============================
      N     = INT(mxGetScalar(PRHS(1)))
      IFLAG = INT(mxGetScalar(PRHS(3)))
      ARCRE = mxGetScalar(PRHS(4))
      ARCAE = mxGetScalar(PRHS(5))
      ANSRE = mxGetScalar(PRHS(6))
      ANSAE = mxGetScalar(PRHS(7))
      TRACE = INT(mxGetScalar(PRHS(8)))

      n_sz    = N
      np1_sz  = N + 1
      eight_sz = 8

      ALLOCATE(Y(N+1), A(N))

      CALL mxCopyPtrToReal8(mxGetPr(PRHS(2)),  Y,     np1_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(9)),  A,     n_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(10)), SSPAR, eight_sz)

! =====================  set up callbacks  ============================
      cb_n            = N
      cb_problem_type = IFLAG
      cb_f_handle     = PRHS(11)
      cb_jac_handle   = PRHS(12)
      CALL CB_INVALIDATE_CACHE()

! =====================  call HOMPACK90 driver  =======================
      CALL FIXPNF(N, Y, IFLAG, ARCRE, ARCAE, ANSRE, ANSAE, &
                  TRACE, A, SSPAR, NFE, ARCLEN)

! =====================  create outputs  ==============================
!     plhs(1) = Y
      PLHS(1) = mxCreateDoubleMatrix(np1_sz, 1, 0)
      CALL mxCopyReal8ToPtr(Y, mxGetPr(PLHS(1)), np1_sz)

      IF (NLHS .GE. 2) THEN
        PLHS(2) = mxCreateDoubleScalar(DBLE(IFLAG))
      END IF
      IF (NLHS .GE. 3) THEN
        PLHS(3) = mxCreateDoubleScalar(ARCRE)
      END IF
      IF (NLHS .GE. 4) THEN
        PLHS(4) = mxCreateDoubleScalar(ARCAE)
      END IF
      IF (NLHS .GE. 5) THEN
        PLHS(5) = mxCreateDoubleScalar(ANSRE)
      END IF
      IF (NLHS .GE. 6) THEN
        PLHS(6) = mxCreateDoubleScalar(ANSAE)
      END IF
      IF (NLHS .GE. 7) THEN
        PLHS(7) = mxCreateDoubleScalar(DBLE(NFE))
      END IF
      IF (NLHS .GE. 8) THEN
        PLHS(8) = mxCreateDoubleScalar(ARCLEN)
      END IF
      IF (NLHS .GE. 9) THEN
        PLHS(9) = mxCreateDoubleMatrix(n_sz, 1, 0)
        CALL mxCopyReal8ToPtr(A, mxGetPr(PLHS(9)), n_sz)
      END IF
      IF (NLHS .GE. 10) THEN
        PLHS(10) = mxCreateDoubleMatrix(eight_sz, 1, 0)
        CALL mxCopyReal8ToPtr(SSPAR, mxGetPr(PLHS(10)), eight_sz)
      END IF

! =====================  clean up  ====================================
      DEALLOCATE(Y, A)
      CALL CB_INVALIDATE_CACHE()

      RETURN
      END SUBROUTINE MEXFUNCTION
