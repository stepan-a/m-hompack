#include "fintrf.h"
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
      SUBROUTINE F(X, V)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), DIMENSION(:), INTENT(IN)  :: X
      REAL (KIND=R8), DIMENSION(:), INTENT(OUT) :: V
! --- MEX API declarations ---
      mwPointer mxCreateDoubleMatrix, mxGetPr, mxDuplicateArray
      INTEGER*4 mexCallMATLAB
! --- local ---
      mwPointer :: prhs_call(2), plhs_call(1), mx_x, mx_v
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N

      N    = cb_n
      n_sz = N

!     Create MATLAB column vector for X
      mx_x = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

!     Call:  v = feval(f_handle, x)
      prhs_call(1) = mxDuplicateArray(cb_f_handle)
      prhs_call(2) = mx_x
      status = mexCallMATLAB(1, plhs_call, 2, prhs_call, 'feval')
      IF (status .NE. 0) THEN
        CALL mexErrMsgTxt('HOMPACK:F: MATLAB callback failed')
      END IF
      mx_v = plhs_call(1)

!     Copy result back to V
      CALL mxCopyPtrToReal8(mxGetPr(mx_v), V, n_sz)

!     Clean up
      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(mx_v)
      RETURN
      END SUBROUTINE F


!=====================================================================
! FJAC(X, V, K)  --  return K-th column of Jacobian of F at X
!
! Uses caching: on first call (or when X changes), calls MATLAB to
! get the full N x N Jacobian; subsequent calls extract column K.
!=====================================================================
      SUBROUTINE FJAC(X, V, K)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), DIMENSION(:), INTENT(IN)  :: X
      REAL (KIND=R8), DIMENSION(:), INTENT(OUT) :: V
      INTEGER, INTENT(IN) :: K
! --- MEX API declarations ---
      mwPointer mxCreateDoubleMatrix, mxGetPr, mxDuplicateArray
      INTEGER*4 mexCallMATLAB
! --- local ---
      mwPointer :: prhs_call(2), plhs_call(1), mx_x, mx_jac
      mwSize    :: n_sz, nn_sz
      INTEGER*4 :: status
      INTEGER   :: N, I
      LOGICAL   :: need_update

      N    = cb_n
      n_sz = N

!     Check whether cache is still valid for this X
      need_update = .NOT. jac_cache_valid
      IF (.NOT. need_update) THEN
        IF (.NOT. ALLOCATED(x_cache)) THEN
          need_update = .TRUE.
        ELSE IF (SIZE(x_cache) .NE. N) THEN
          need_update = .TRUE.
        ELSE
          DO I = 1, N
            IF (x_cache(I) .NE. X(I)) THEN
              need_update = .TRUE.
              EXIT
            END IF
          END DO
        END IF
      END IF

      IF (need_update) THEN
!       Call MATLAB:  J = fjac_handle(x)   returns N x N matrix
        mx_x = mxCreateDoubleMatrix(n_sz, 1, 0)
        CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

        prhs_call(1) = mxDuplicateArray(cb_jac_handle)
        prhs_call(2) = mx_x
        status = mexCallMATLAB(1, plhs_call, 2, prhs_call, 'feval')
        IF (status .NE. 0) THEN
          CALL mexErrMsgTxt('HOMPACK:FJAC: MATLAB callback failed')
        END IF
        mx_jac = plhs_call(1)

!       (Re)allocate cache
        IF (ALLOCATED(jac_cache)) DEALLOCATE(jac_cache)
        IF (ALLOCATED(x_cache))   DEALLOCATE(x_cache)
        ALLOCATE(jac_cache(N, N))
        ALLOCATE(x_cache(N))

!       Copy full Jacobian (column-major) into cache
        nn_sz = N * N
        CALL mxCopyPtrToReal8(mxGetPr(mx_jac), jac_cache, nn_sz)
        x_cache(1:N) = X(1:N)
        jac_cache_valid = .TRUE.

        CALL mxDestroyArray(prhs_call(1))
        CALL mxDestroyArray(mx_x)
        CALL mxDestroyArray(mx_jac)
      END IF

!     Extract column K from cache
      V(1:N) = jac_cache(1:N, K)
      RETURN
      END SUBROUTINE FJAC


!=====================================================================
! RHO(A, LAMBDA, X, V)  --  evaluate homotopy map
!=====================================================================
      SUBROUTINE RHO(A, LAMBDA, X, V)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), INTENT(IN)       :: A(:), X(:)
      REAL (KIND=R8), INTENT(IN OUT)   :: LAMBDA
      REAL (KIND=R8), INTENT(OUT)      :: V(:)
! --- MEX API ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray, mxGetScalar
      INTEGER*4 mexCallMATLAB
! --- local ---
      mwPointer :: prhs_call(4), plhs_call(2), mx_a, mx_lam, mx_x
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N
      REAL (KIND=R8) :: lam_out

      N    = cb_n
      n_sz = N

!     Clamp lambda >= 0 (standard HOMPACK convention)
      IF (LAMBDA .LT. 0.0_R8) LAMBDA = 0.0_R8

      mx_a   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(A, mxGetPr(mx_a), n_sz)
      mx_lam = mxCreateDoubleScalar(DBLE(LAMBDA))
      mx_x   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

!     Call:  v = feval(rho_handle, a, lambda, x)
      prhs_call(1) = mxDuplicateArray(cb_f_handle)
      prhs_call(2) = mx_a
      prhs_call(3) = mx_lam
      prhs_call(4) = mx_x
      status = mexCallMATLAB(1, plhs_call, 4, prhs_call, 'feval')
      IF (status .NE. 0) THEN
        CALL mexErrMsgTxt('HOMPACK:RHO: MATLAB callback failed')
      END IF

      CALL mxCopyPtrToReal8(mxGetPr(plhs_call(1)), V, n_sz)

      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_a)
      CALL mxDestroyArray(mx_lam)
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(plhs_call(1))
      RETURN
      END SUBROUTINE RHO


!=====================================================================
! RHOA(A, LAMBDA, X)  --  compute A such that RHO(A,LAMBDA,X)=0
!=====================================================================
      SUBROUTINE RHOA(A, LAMBDA, X)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), INTENT(OUT)  :: A(:)
      REAL (KIND=R8), INTENT(IN)   :: LAMBDA, X(:)
! --- MEX API ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray
      INTEGER*4 mexCallMATLAB
! --- local ---
      mwPointer :: prhs_call(3), plhs_call(1), mx_lam, mx_x
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N

      N    = cb_n
      n_sz = N

      mx_lam = mxCreateDoubleScalar(DBLE(LAMBDA))
      mx_x   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

!     Call:  a = feval(rhoa_handle, lambda, x)
      prhs_call(1) = mxDuplicateArray(cb_rhoa_handle)
      prhs_call(2) = mx_lam
      prhs_call(3) = mx_x
      status = mexCallMATLAB(1, plhs_call, 3, prhs_call, 'feval')
      IF (status .NE. 0) THEN
        CALL mexErrMsgTxt('HOMPACK:RHOA: MATLAB callback failed')
      END IF

      CALL mxCopyPtrToReal8(mxGetPr(plhs_call(1)), A, n_sz)

      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_lam)
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(plhs_call(1))
      RETURN
      END SUBROUTINE RHOA


!=====================================================================
! RHOJAC(A, LAMBDA, X, V, K)  --  K-th column of [dRHO/dlam, dRHO/dX]
!
! Caches the full N x (N+1) Jacobian, same strategy as FJAC.
!=====================================================================
      SUBROUTINE RHOJAC(A, LAMBDA, X, V, K)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), INTENT(IN)       :: A(:), X(:)
      REAL (KIND=R8), INTENT(IN OUT)   :: LAMBDA
      REAL (KIND=R8), INTENT(OUT)      :: V(:)
      INTEGER, INTENT(IN)              :: K
! --- MEX API ---
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray
      INTEGER*4 mexCallMATLAB
! --- local ---
      mwPointer :: prhs_call(4), plhs_call(1), mx_a, mx_lam, mx_x
      mwSize    :: n_sz, nj_sz
      INTEGER*4 :: status
      INTEGER   :: N, I
      LOGICAL   :: need_update

      N    = cb_n
      n_sz = N

!     Clamp lambda >= 0
      IF (LAMBDA .LT. 0.0_R8) LAMBDA = 0.0_R8

!     Check cache validity (compare X and LAMBDA)
      need_update = .NOT. jac_cache_valid
      IF (.NOT. need_update) THEN
        IF (.NOT. ALLOCATED(x_cache)) THEN
          need_update = .TRUE.
        ELSE IF (SIZE(x_cache) .NE. N) THEN
          need_update = .TRUE.
        ELSE IF (lambda_cache .NE. LAMBDA) THEN
          need_update = .TRUE.
        ELSE
          DO I = 1, N
            IF (x_cache(I) .NE. X(I)) THEN
              need_update = .TRUE.
              EXIT
            END IF
          END DO
        END IF
      END IF

      IF (need_update) THEN
!       Call MATLAB:  J = rhojac_handle(a, lambda, x)
!       Returns N x (N+1) matrix
        mx_a   = mxCreateDoubleMatrix(n_sz, 1, 0)
        CALL mxCopyReal8ToPtr(A, mxGetPr(mx_a), n_sz)
        mx_lam = mxCreateDoubleScalar(DBLE(LAMBDA))
        mx_x   = mxCreateDoubleMatrix(n_sz, 1, 0)
        CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

        prhs_call(1) = mxDuplicateArray(cb_jac_handle)
        prhs_call(2) = mx_a
        prhs_call(3) = mx_lam
        prhs_call(4) = mx_x
        status = mexCallMATLAB(1, plhs_call, 4, prhs_call, 'feval')
        IF (status .NE. 0) THEN
          CALL mexErrMsgTxt( &
            'HOMPACK:RHOJAC: MATLAB callback failed')
        END IF

!       (Re)allocate cache for N x (N+1)
        IF (ALLOCATED(jac_cache)) DEALLOCATE(jac_cache)
        IF (ALLOCATED(x_cache))   DEALLOCATE(x_cache)
        ALLOCATE(jac_cache(N, N+1))
        ALLOCATE(x_cache(N))

        nj_sz = N * (N + 1)
        CALL mxCopyPtrToReal8(mxGetPr(plhs_call(1)), &
             jac_cache, nj_sz)
        x_cache(1:N)   = X(1:N)
        lambda_cache    = LAMBDA
        jac_cache_valid = .TRUE.

        CALL mxDestroyArray(prhs_call(1))
        CALL mxDestroyArray(mx_a)
        CALL mxDestroyArray(mx_lam)
        CALL mxDestroyArray(mx_x)
        CALL mxDestroyArray(plhs_call(1))
      END IF

!     Extract column K
      V(1:N) = jac_cache(1:N, K)
      RETURN
      END SUBROUTINE RHOJAC


!=====================================================================
! FJACS  --  stub (not used by dense drivers)
!=====================================================================
      SUBROUTINE FJACS(X)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90_GLOBAL, ONLY : QRSPARSE, ROWPOS, COLPOS
      REAL (KIND=R8), DIMENSION(:), INTENT(IN) :: X
      CALL mexErrMsgTxt('HOMPACK:FJACS: not implemented ' // &
        'for dense drivers')
      RETURN
      END SUBROUTINE FJACS


!=====================================================================
! RHOJS  --  stub (not used by dense drivers)
!=====================================================================
      SUBROUTINE RHOJS(A, LAMBDA, X)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90_GLOBAL, ONLY : QRSPARSE, ROWPOS, COLPOS
      REAL (KIND=R8), INTENT(IN) :: A(:), LAMBDA, X(:)
      CALL mexErrMsgTxt('HOMPACK:RHOJS: not implemented ' // &
        'for dense drivers')
      RETURN
      END SUBROUTINE RHOJS
