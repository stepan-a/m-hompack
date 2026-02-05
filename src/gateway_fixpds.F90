#include "fintrf.h"
!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine FIXPDS (ODE-based, sparse).
!
! MATLAB call:
!   [Y,IFLAG,ARCTOL,EPS,NFE,ARCLEN,A] = ...
!     fixpds_mex(N, Y, IFLAG, ARCTOL, EPS, TRACE, A, NDIMA, ...
!                MODE, LENQR, f_handle, jac_handle [, rhoa_handle])
!-----------------------------------------------------------------------
      SUBROUTINE MEXFUNCTION(NLHS, PLHS, NRHS, PRHS)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90, ONLY : FIXPDS
      USE CALLBACK_STATE
      IMPLICIT NONE

      mwPointer PLHS(*), PRHS(*)
      INTEGER   NLHS, NRHS

      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      REAL*8    mxGetScalar

      INTEGER        :: N, IFLAG, NFE, TRACE, NDIMA, MODE, LENQR
      REAL (KIND=R8) :: ARCTOL, EPS, ARCLEN
      REAL (KIND=R8), ALLOCATABLE :: Y(:), A(:)
      mwSize :: np1_sz, ndima_sz

      IF (NRHS .LT. 12) CALL mexErrMsgTxt( &
        'fixpds_mex requires at least 12 input arguments')

      N      = INT(mxGetScalar(PRHS(1)))
      IFLAG  = INT(mxGetScalar(PRHS(3)))
      ARCTOL = mxGetScalar(PRHS(4))
      EPS    = mxGetScalar(PRHS(5))
      TRACE  = INT(mxGetScalar(PRHS(6)))
      NDIMA  = INT(mxGetScalar(PRHS(8)))
      MODE   = INT(mxGetScalar(PRHS(9)))
      LENQR  = INT(mxGetScalar(PRHS(10)))

      np1_sz   = N + 1
      ndima_sz = NDIMA

      ALLOCATE(Y(N+1), A(NDIMA))
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(2)), Y, np1_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(7)), A, ndima_sz)

      cb_n            = N
      cb_problem_type = IFLAG
      cb_f_handle     = PRHS(11)
      cb_jac_handle   = PRHS(12)
      IF (NRHS .GE. 13) THEN
        cb_rhoa_handle = PRHS(13)
      ELSE
        cb_rhoa_handle = 0
      END IF
      CALL CB_INVALIDATE_CACHE()

      CALL FIXPDS(N, Y, IFLAG, ARCTOL, EPS, TRACE, A, NDIMA, &
                  NFE, ARCLEN, MODE, LENQR)

!     Outputs
      PLHS(1) = mxCreateDoubleMatrix(np1_sz, 1, 0)
      CALL mxCopyReal8ToPtr(Y, mxGetPr(PLHS(1)), np1_sz)
      IF (NLHS .GE. 2) PLHS(2) = mxCreateDoubleScalar(DBLE(IFLAG))
      IF (NLHS .GE. 3) PLHS(3) = mxCreateDoubleScalar(ARCTOL)
      IF (NLHS .GE. 4) PLHS(4) = mxCreateDoubleScalar(EPS)
      IF (NLHS .GE. 5) PLHS(5) = mxCreateDoubleScalar(DBLE(NFE))
      IF (NLHS .GE. 6) PLHS(6) = mxCreateDoubleScalar(ARCLEN)
      IF (NLHS .GE. 7) THEN
        PLHS(7) = mxCreateDoubleMatrix(ndima_sz, 1, 0)
        CALL mxCopyReal8ToPtr(A, mxGetPr(PLHS(7)), ndima_sz)
      END IF

      DEALLOCATE(Y, A)
      CALL CB_INVALIDATE_CACHE()
      RETURN
      END SUBROUTINE MEXFUNCTION
