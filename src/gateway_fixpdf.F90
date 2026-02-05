#include "fintrf.h"
!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine FIXPDF (ODE-based, dense).
!
! MATLAB call:
!   [Y,IFLAG,ARCTOL,EPS,NFE,ARCLEN,A] = ...
!     fixpdf_mex(N, Y, IFLAG, ARCTOL, EPS, TRACE, A, NDIMA, ...
!                f_handle, jac_handle [, rhoa_handle])
!
! Inputs  (prhs):
!   1  N       - integer (as double)
!   2  Y       - double(N+1)  [lambda; x0]
!   3  IFLAG   - integer (as double):  0=fixpt, -1=zero, -2=homotopy
!   4  ARCTOL  - double
!   5  EPS     - double
!   6  TRACE   - integer (as double)
!   7  A       - double(NDIMA)
!   8  NDIMA   - integer (as double)
!   9  f_handle   - function_handle  (@f)      [fixpt/zero]
!  10  jac_handle - function_handle  (@fjac or @rhojac)
!  11  rhoa_handle- function_handle  (@rhoa)   [homotopy only, optional]
!
! Outputs (plhs):
!   1  Y       - double(N+1)
!   2  IFLAG   - double
!   3  ARCTOL  - double
!   4  EPS     - double
!   5  NFE     - double
!   6  ARCLEN  - double
!   7  A       - double(NDIMA)
!-----------------------------------------------------------------------
      SUBROUTINE MEXFUNCTION(NLHS, PLHS, NRHS, PRHS)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90, ONLY : FIXPDF
      USE CALLBACK_STATE
      IMPLICIT NONE

      mwPointer PLHS(*), PRHS(*)
      INTEGER   NLHS, NRHS

! --- MEX API declarations ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar
      mwPointer mxGetPr
      REAL*8    mxGetScalar

! --- local variables ---
      INTEGER        :: N, IFLAG, NFE, TRACE, NDIMA
      REAL (KIND=R8) :: ARCTOL, EPS, ARCLEN
      REAL (KIND=R8), ALLOCATABLE :: Y(:), A(:)
      mwSize :: np1_sz, ndima_sz

! =====================  input validation  ============================
      IF (NRHS .LT. 10) THEN
        CALL mexErrMsgTxt( &
          'fixpdf_mex requires at least 10 input arguments')
      END IF

! =====================  extract inputs  ==============================
      N      = INT(mxGetScalar(PRHS(1)))
      IFLAG  = INT(mxGetScalar(PRHS(3)))
      ARCTOL = mxGetScalar(PRHS(4))
      EPS    = mxGetScalar(PRHS(5))
      TRACE  = INT(mxGetScalar(PRHS(6)))
      NDIMA  = INT(mxGetScalar(PRHS(8)))

      np1_sz   = N + 1
      ndima_sz = NDIMA

      ALLOCATE(Y(N+1), A(NDIMA))

      CALL mxCopyPtrToReal8(mxGetPr(PRHS(2)), Y, np1_sz)
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(7)), A, ndima_sz)

! =====================  set up callbacks  ============================
      cb_n            = N
      cb_problem_type = IFLAG
      cb_f_handle     = PRHS(9)
      cb_jac_handle   = PRHS(10)
      IF (NRHS .GE. 11) THEN
        cb_rhoa_handle = PRHS(11)
      ELSE
        cb_rhoa_handle = 0
      END IF
      CALL CB_INVALIDATE_CACHE()

! =====================  call HOMPACK90 driver  =======================
      CALL FIXPDF(N, Y, IFLAG, ARCTOL, EPS, TRACE, A, NDIMA, &
                  NFE, ARCLEN)

! =====================  create outputs  ==============================
      PLHS(1) = mxCreateDoubleMatrix(np1_sz, 1, 0)
      CALL mxCopyReal8ToPtr(Y, mxGetPr(PLHS(1)), np1_sz)

      IF (NLHS .GE. 2) THEN
        PLHS(2) = mxCreateDoubleScalar(DBLE(IFLAG))
      END IF
      IF (NLHS .GE. 3) THEN
        PLHS(3) = mxCreateDoubleScalar(ARCTOL)
      END IF
      IF (NLHS .GE. 4) THEN
        PLHS(4) = mxCreateDoubleScalar(EPS)
      END IF
      IF (NLHS .GE. 5) THEN
        PLHS(5) = mxCreateDoubleScalar(DBLE(NFE))
      END IF
      IF (NLHS .GE. 6) THEN
        PLHS(6) = mxCreateDoubleScalar(ARCLEN)
      END IF
      IF (NLHS .GE. 7) THEN
        PLHS(7) = mxCreateDoubleMatrix(ndima_sz, 1, 0)
        CALL mxCopyReal8ToPtr(A, mxGetPr(PLHS(7)), ndima_sz)
      END IF

! =====================  clean up  ====================================
      DEALLOCATE(Y, A)
      CALL CB_INVALIDATE_CACHE()

      RETURN
      END SUBROUTINE MEXFUNCTION
