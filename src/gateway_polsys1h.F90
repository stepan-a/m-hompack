#include "fintrf.h"
!-----------------------------------------------------------------------
! MEX gateway for HOMPACK90 subroutine POLSYS1H (polynomial systems).
!
! MATLAB call:
!   [LAMBDA, ROOTS_flat, ARCLEN, NFE, IFLG1, IFLG2] = ...
!     polsys1h_mex(N, MAXT, TOTDG, NUMT, COEF, KDEG, ...
!                   IFLG1, IFLG2, EPSBIG, EPSSML, SSPAR, NUMRR)
!
! Inputs  (prhs):
!   1  N       - integer (as double)
!   2  MAXT    - integer (as double), max terms per equation
!   3  TOTDG   - integer (as double), total degree
!   4  NUMT    - double(N), number of terms per equation
!   5  COEF    - double(N, MAXT), coefficients
!   6  KDEG    - double(N*(N+1)*MAXT), degree array flattened col-major
!   7  IFLG1   - integer (as double)
!   8  IFLG2   - double(TOTDG), path selection flags
!   9  EPSBIG  - double
!  10  EPSSML  - double
!  11  SSPAR   - double(8)
!  12  NUMRR   - integer (as double)
!
! Outputs (plhs):
!   1  LAMBDA  - double(TOTDG)
!   2  ROOTS   - double(2*(N+1)*TOTDG), flattened; reshape in MATLAB
!   3  ARCLEN  - double(TOTDG)
!   4  NFE     - double(TOTDG)
!   5  IFLG1   - double
!   6  IFLG2   - double(TOTDG)
!-----------------------------------------------------------------------
      SUBROUTINE MEXFUNCTION(NLHS, PLHS, NRHS, PRHS)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90, ONLY : POLSYS1H
      IMPLICIT NONE

      mwPointer PLHS(*), PRHS(*)
      INTEGER   NLHS, NRHS

! --- MEX API declarations ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      REAL*8    mxGetScalar

! --- local variables ---
      INTEGER :: N, MAXT, TOTDG, IFLG1, NUMRR
      REAL (KIND=R8) :: EPSBIG, EPSSML
      REAL (KIND=R8) :: SSPAR(8)

      INTEGER, ALLOCATABLE :: NUMT(:), KDEG(:,:,:), IFLG2(:), NFE_ARR(:)
      REAL (KIND=R8), ALLOCATABLE :: COEF(:,:), LAMBDA(:)
      REAL (KIND=R8), ALLOCATABLE :: ROOTS(:,:,:), ARCLEN(:)
      REAL (KIND=R8), ALLOCATABLE :: DTMP(:)

      mwSize :: sz, total_elems
      INTEGER :: I, J, K, L, IDX

! =====================  input validation  ============================
      IF (NRHS .LT. 12) THEN
        CALL mexErrMsgTxt( &
          'polsys1h_mex requires 12 input arguments')
      END IF

! =====================  extract scalar inputs  =======================
      N     = INT(mxGetScalar(PRHS(1)))
      MAXT  = INT(mxGetScalar(PRHS(2)))
      TOTDG = INT(mxGetScalar(PRHS(3)))
      IFLG1 = INT(mxGetScalar(PRHS(7)))
      EPSBIG = mxGetScalar(PRHS(9))
      EPSSML = mxGetScalar(PRHS(10))
      NUMRR = INT(mxGetScalar(PRHS(12)))

!     SSPAR
      sz = 8
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(11)), SSPAR, sz)

! =====================  allocate arrays  =============================
      ALLOCATE(NUMT(N))
      ALLOCATE(COEF(N, MAXT))
      ALLOCATE(KDEG(N, N+1, MAXT))
      ALLOCATE(IFLG2(TOTDG))
      ALLOCATE(LAMBDA(TOTDG))
      ALLOCATE(ROOTS(2, N+1, TOTDG))
      ALLOCATE(ARCLEN(TOTDG))
      ALLOCATE(NFE_ARR(TOTDG))

! =====================  extract NUMT (double -> integer)  ============
      sz = N
      ALLOCATE(DTMP(N))
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(4)), DTMP, sz)
      DO I = 1, N
        NUMT(I) = INT(DTMP(I))
      END DO
      DEALLOCATE(DTMP)

! =====================  extract COEF (N x MAXT)  =====================
      sz = N * MAXT
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(5)), COEF, sz)

! =====================  extract KDEG (double -> integer, 3D)  ========
!     MATLAB passes N*(N+1)*MAXT doubles in column-major order
!     matching Fortran's KDEG(N, N+1, MAXT) layout.
      total_elems = N * (N+1) * MAXT
      ALLOCATE(DTMP(total_elems))
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(6)), DTMP, total_elems)
      IDX = 1
      DO K = 1, MAXT
        DO L = 1, N+1
          DO J = 1, N
            KDEG(J, L, K) = INT(DTMP(IDX))
            IDX = IDX + 1
          END DO
        END DO
      END DO
      DEALLOCATE(DTMP)

! =====================  extract IFLG2 (double -> integer)  ===========
      sz = TOTDG
      ALLOCATE(DTMP(TOTDG))
      CALL mxCopyPtrToReal8(mxGetPr(PRHS(8)), DTMP, sz)
      DO I = 1, TOTDG
        IFLG2(I) = INT(DTMP(I))
      END DO
      DEALLOCATE(DTMP)

! =====================  call POLSYS1H  ===============================
      CALL POLSYS1H(N, NUMT, COEF, KDEG, IFLG1, IFLG2, &
                     EPSBIG, EPSSML, SSPAR, NUMRR, &
                     LAMBDA, ROOTS, ARCLEN, NFE_ARR)

! =====================  create outputs  ==============================
!     1: LAMBDA (TOTDG x 1)
      sz = TOTDG
      PLHS(1) = mxCreateDoubleMatrix(sz, 1, 0)
      CALL mxCopyReal8ToPtr(LAMBDA, mxGetPr(PLHS(1)), sz)

!     2: ROOTS flat (2*(N+1)*TOTDG x 1), reshape in MATLAB
      IF (NLHS .GE. 2) THEN
        total_elems = 2 * (N+1) * TOTDG
        PLHS(2) = mxCreateDoubleMatrix(total_elems, 1, 0)
        CALL mxCopyReal8ToPtr(ROOTS, mxGetPr(PLHS(2)), total_elems)
      END IF

!     3: ARCLEN (TOTDG x 1)
      IF (NLHS .GE. 3) THEN
        sz = TOTDG
        PLHS(3) = mxCreateDoubleMatrix(sz, 1, 0)
        CALL mxCopyReal8ToPtr(ARCLEN, mxGetPr(PLHS(3)), sz)
      END IF

!     4: NFE (TOTDG x 1, integer -> double)
      IF (NLHS .GE. 4) THEN
        sz = TOTDG
        ALLOCATE(DTMP(TOTDG))
        DO I = 1, TOTDG
          DTMP(I) = DBLE(NFE_ARR(I))
        END DO
        PLHS(4) = mxCreateDoubleMatrix(sz, 1, 0)
        CALL mxCopyReal8ToPtr(DTMP, mxGetPr(PLHS(4)), sz)
        DEALLOCATE(DTMP)
      END IF

!     5: IFLG1 (scalar)
      IF (NLHS .GE. 5) THEN
        PLHS(5) = mxCreateDoubleScalar(DBLE(IFLG1))
      END IF

!     6: IFLG2 (TOTDG x 1, integer -> double)
      IF (NLHS .GE. 6) THEN
        sz = TOTDG
        ALLOCATE(DTMP(TOTDG))
        DO I = 1, TOTDG
          DTMP(I) = DBLE(IFLG2(I))
        END DO
        PLHS(6) = mxCreateDoubleMatrix(sz, 1, 0)
        CALL mxCopyReal8ToPtr(DTMP, mxGetPr(PLHS(6)), sz)
        DEALLOCATE(DTMP)
      END IF

! =====================  clean up  ====================================
      DEALLOCATE(NUMT, COEF, KDEG, IFLG2)
      DEALLOCATE(LAMBDA, ROOTS, ARCLEN, NFE_ARR)

      RETURN
      END SUBROUTINE MEXFUNCTION
