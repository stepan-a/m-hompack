#include "fintrf.h"
!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine FIXPQS (augmented Jacobian, sparse).
!
! MATLAB call:
!   [Y,IFLAG,ARCRE,ARCAE,ANSRE,ANSAE,NFE,ARCLEN,A,SSPAR] = ...
!     fixpqs_mex(N, Y, IFLAG, ARCRE, ARCAE, ANSRE, ANSAE, ...
!                TRACE, A, SSPAR, MODE, LENQR, f_handle, jac_handle)
!-----------------------------------------------------------------------
      SUBROUTINE MEXFUNCTION(NLHS, PLHS, NRHS, PRHS)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90, ONLY : FIXPQS
      USE CALLBACK_STATE
      IMPLICIT NONE

      mwPointer PLHS(*), PRHS(*)
      INTEGER   NLHS, NRHS

      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      REAL*8    mxGetScalar

      INTEGER        :: N, IFLAG, NFE, TRACE, MODE, LENQR
      REAL (KIND=R8) :: ARCRE, ARCAE, ANSRE, ANSAE, ARCLEN
      REAL (KIND=R8), ALLOCATABLE :: Y(:), A(:)
      REAL (KIND=R8) :: SSPAR(8)
      mwSize :: n_sz, np1_sz, eight_sz

      IF (NRHS .LT. 14) CALL mexErrMsgTxt( &
        'fixpqs_mex requires 14 input arguments')

      N     = INT(mxGetScalar(PRHS(1)))
      IFLAG = INT(mxGetScalar(PRHS(3)))
      ARCRE = mxGetScalar(PRHS(4))
      ARCAE = mxGetScalar(PRHS(5))
      ANSRE = mxGetScalar(PRHS(6))
      ANSAE = mxGetScalar(PRHS(7))
      TRACE = INT(mxGetScalar(PRHS(8)))
      MODE  = INT(mxGetScalar(PRHS(11)))
      LENQR = INT(mxGetScalar(PRHS(12)))

      n_sz     = N
      np1_sz   = N + 1
      eight_sz = 8

      ALLOCATE(Y(N+1), A(N))
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(2)),  Y,     np1_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(9)),  A,     n_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(10)), SSPAR, eight_sz)

      cb_n            = N
      cb_problem_type = IFLAG
      cb_f_handle     = PRHS(13)
      cb_jac_handle   = PRHS(14)
      CALL CB_INVALIDATE_CACHE()

      CALL FIXPQS(N, Y, IFLAG, ARCRE, ARCAE, ANSRE, ANSAE, &
                  TRACE, A, NFE, ARCLEN, MODE, LENQR, SSPAR)

!     Outputs
      PLHS(1) = mxCreateDoubleMatrix(np1_sz, 1, 0)
      CALL mxCopyReal8ToPtr(Y, mxGetPr(PLHS(1)), np1_sz)
      IF (NLHS .GE. 2)  PLHS(2)  = mxCreateDoubleScalar(DBLE(IFLAG))
      IF (NLHS .GE. 3)  PLHS(3)  = mxCreateDoubleScalar(ARCRE)
      IF (NLHS .GE. 4)  PLHS(4)  = mxCreateDoubleScalar(ARCAE)
      IF (NLHS .GE. 5)  PLHS(5)  = mxCreateDoubleScalar(ANSRE)
      IF (NLHS .GE. 6)  PLHS(6)  = mxCreateDoubleScalar(ANSAE)
      IF (NLHS .GE. 7)  PLHS(7)  = mxCreateDoubleScalar(DBLE(NFE))
      IF (NLHS .GE. 8)  PLHS(8)  = mxCreateDoubleScalar(ARCLEN)
      IF (NLHS .GE. 9) THEN
        PLHS(9) = mxCreateDoubleMatrix(n_sz, 1, 0)
        CALL mxCopyReal8ToPtr(A, mxGetPr(PLHS(9)), n_sz)
      END IF
      IF (NLHS .GE. 10) THEN
        PLHS(10) = mxCreateDoubleMatrix(eight_sz, 1, 0)
        CALL mxCopyReal8ToPtr(SSPAR, mxGetPr(PLHS(10)), eight_sz)
      END IF

      DEALLOCATE(Y, A)
      CALL CB_INVALIDATE_CACHE()
      RETURN
      END SUBROUTINE MEXFUNCTION
