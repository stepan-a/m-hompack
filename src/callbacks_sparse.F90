#include "fintrf.h"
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
      SUBROUTINE F(X, V)
      USE REAL_PRECISION, ONLY : R8
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), DIMENSION(:), INTENT(IN)  :: X
      REAL (KIND=R8), DIMENSION(:), INTENT(OUT) :: V
      mwPointer mxCreateDoubleMatrix, mxGetPr, mxDuplicateArray
      INTEGER*4 mexCallMATLAB
      mwPointer :: prhs_call(2), plhs_call(1), mx_x, mx_v
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N

      N    = cb_n
      n_sz = N
      mx_x = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)
      prhs_call(1) = mxDuplicateArray(cb_f_handle)
      prhs_call(2) = mx_x
      status = mexCallMATLAB(1, plhs_call, 2, prhs_call, 'feval')
      IF (status .NE. 0) &
        CALL mexErrMsgTxt('HOMPACK:F: MATLAB callback failed')
      mx_v = plhs_call(1)
      CALL mxCopyPtrToReal8(mxGetPr(mx_v), V, n_sz)
      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(mx_v)
      RETURN
      END SUBROUTINE F


!=====================================================================
! FJAC(X, V, K)  --  stub (not used by sparse drivers)
!=====================================================================
      SUBROUTINE FJAC(X, V, K)
      USE REAL_PRECISION, ONLY : R8
      IMPLICIT NONE
      REAL (KIND=R8), DIMENSION(:), INTENT(IN)  :: X
      REAL (KIND=R8), DIMENSION(:), INTENT(OUT) :: V
      INTEGER, INTENT(IN) :: K
      V(1) = X(1) + DBLE(K)
      CALL mexErrMsgTxt('HOMPACK:FJAC: not implemented ' // &
        'for sparse drivers')
      RETURN
      END SUBROUTINE FJAC


!=====================================================================
! FJACS(X)  --  evaluate sparse Jacobian of F, store in CSR format
!
! Calls MATLAB: J = feval(cb_jac_handle, x)  -> sparse N x N matrix
! Converts MATLAB CSC to HOMPACK CSR and stores in QRSPARSE,
! ROWPOS, COLPOS (from HOMPACK90_GLOBAL).
!=====================================================================
      SUBROUTINE FJACS(X)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90_GLOBAL, ONLY : QRSPARSE, ROWPOS, COLPOS
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), DIMENSION(:), INTENT(IN) :: X

      mwPointer mxCreateDoubleMatrix, mxGetPr, mxDuplicateArray
      mwPointer mxGetIr, mxGetJc
      INTEGER*4 mexCallMATLAB

      mwPointer :: prhs_call(2), plhs_call(1), mx_x, mx_jac
      mwSize    :: n_sz, nnz_sz, ncols_p1
      INTEGER*4 :: status
      INTEGER   :: N, NNZ, I, col, row, pos

      REAL (KIND=R8), ALLOCATABLE :: ir_buf(:), jc_buf(:), vals(:)
      INTEGER, ALLOCATABLE :: ir(:), jc(:), row_count(:)

      N    = cb_n
      n_sz = N

!     Call MATLAB:  J = feval(fjacs_handle, x)
      mx_x = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)
      prhs_call(1) = mxDuplicateArray(cb_jac_handle)
      prhs_call(2) = mx_x
      status = mexCallMATLAB(1, plhs_call, 2, prhs_call, 'feval')
      IF (status .NE. 0) &
        CALL mexErrMsgTxt('HOMPACK:FJACS: MATLAB callback failed')
      mx_jac = plhs_call(1)

!     Read jc array (N+1 entries for N-column matrix, 0-based)
      ncols_p1 = N + 1
      ALLOCATE(jc_buf(N+1), jc(N+1))
      CALL mxCopyPtrToReal8(mxGetJc(mx_jac), jc_buf, ncols_p1)
      DO I = 1, N+1
        jc(I) = TRANSFER(jc_buf(I), 1)
      END DO
      NNZ = jc(N+1)
      DEALLOCATE(jc_buf)

!     Read ir and values
      nnz_sz = NNZ
      ALLOCATE(ir_buf(NNZ), ir(NNZ), vals(NNZ))
      CALL mxCopyPtrToReal8(mxGetIr(mx_jac), ir_buf, nnz_sz)
      CALL mxCopyPtrToReal8(mxGetPr(mx_jac), vals, nnz_sz)
      DO I = 1, NNZ
        ir(I) = TRANSFER(ir_buf(I), 1) + 1
      END DO
      DEALLOCATE(ir_buf)

!     Convert CSC -> CSR
!     Step 1: Count entries per row
      ALLOCATE(row_count(N))
      row_count = 0
      DO I = 1, NNZ
        row_count(ir(I)) = row_count(ir(I)) + 1
      END DO

!     Step 2: Build ROWPOS (1-based cumulative)
      ROWPOS(1) = 1
      DO I = 1, N
        ROWPOS(I+1) = ROWPOS(I) + row_count(I)
      END DO

!     Step 3: Fill QRSPARSE and COLPOS row by row
!     jc is 0-based: entries for col c (1-based) at ir/vals positions
!     jc(c)+1 .. jc(c+1)
      row_count = 0
      DO col = 1, N
        DO I = jc(col) + 1, jc(col + 1)
          row = ir(I)
          pos = ROWPOS(row) + row_count(row)
          QRSPARSE(pos) = vals(I)
          COLPOS(pos)   = col
          row_count(row) = row_count(row) + 1
        END DO
      END DO

      DEALLOCATE(ir, jc, vals, row_count)
      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(mx_jac)
      RETURN
      END SUBROUTINE FJACS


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
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray
      INTEGER*4 mexCallMATLAB
      mwPointer :: prhs_call(4), plhs_call(1), mx_a, mx_lam, mx_x
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N

      N    = cb_n
      n_sz = N
      IF (LAMBDA .LT. 0.0_R8) LAMBDA = 0.0_R8

      mx_a   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(A, mxGetPr(mx_a), n_sz)
      mx_lam = mxCreateDoubleScalar(DBLE(LAMBDA))
      mx_x   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

      prhs_call(1) = mxDuplicateArray(cb_f_handle)
      prhs_call(2) = mx_a
      prhs_call(3) = mx_lam
      prhs_call(4) = mx_x
      status = mexCallMATLAB(1, plhs_call, 4, prhs_call, 'feval')
      IF (status .NE. 0) &
        CALL mexErrMsgTxt('HOMPACK:RHO: MATLAB callback failed')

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
      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray
      INTEGER*4 mexCallMATLAB
      mwPointer :: prhs_call(3), plhs_call(1), mx_lam, mx_x
      mwSize    :: n_sz
      INTEGER*4 :: status
      INTEGER   :: N

      N    = cb_n
      n_sz = N
      mx_lam = mxCreateDoubleScalar(DBLE(LAMBDA))
      mx_x   = mxCreateDoubleMatrix(n_sz, 1, 0)
      CALL mxCopyReal8ToPtr(X, mxGetPr(mx_x), n_sz)

      prhs_call(1) = mxDuplicateArray(cb_rhoa_handle)
      prhs_call(2) = mx_lam
      prhs_call(3) = mx_x
      status = mexCallMATLAB(1, plhs_call, 3, prhs_call, 'feval')
      IF (status .NE. 0) &
        CALL mexErrMsgTxt('HOMPACK:RHOA: MATLAB callback failed')

      CALL mxCopyPtrToReal8(mxGetPr(plhs_call(1)), A, n_sz)
      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_lam)
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(plhs_call(1))
      RETURN
      END SUBROUTINE RHOA


!=====================================================================
! RHOJAC(A, LAMBDA, X, V, K)  --  stub (not used by sparse drivers)
!=====================================================================
      SUBROUTINE RHOJAC(A, LAMBDA, X, V, K)
      USE REAL_PRECISION, ONLY : R8
      IMPLICIT NONE
      REAL (KIND=R8), INTENT(IN)       :: A(:), X(:)
      REAL (KIND=R8), INTENT(IN OUT)   :: LAMBDA
      REAL (KIND=R8), INTENT(OUT)      :: V(:)
      INTEGER, INTENT(IN)              :: K
      V(1) = A(1) + LAMBDA + X(1) + DBLE(K)
      CALL mexErrMsgTxt('HOMPACK:RHOJAC: not implemented ' // &
        'for sparse drivers')
      RETURN
      END SUBROUTINE RHOJAC


!=====================================================================
! RHOJS(A, LAMBDA, X)  --  evaluate sparse Jacobian of homotopy map
!
! Calls MATLAB: J = feval(cb_jac_handle, a, lambda, x)
!   -> sparse N x (N+1) matrix
! Converts CSC -> CSR and stores in QRSPARSE, ROWPOS, COLPOS.
!=====================================================================
      SUBROUTINE RHOJS(A, LAMBDA, X)
      USE REAL_PRECISION, ONLY : R8
      USE HOMPACK90_GLOBAL, ONLY : QRSPARSE, ROWPOS, COLPOS
      USE CALLBACK_STATE
      IMPLICIT NONE
      REAL (KIND=R8), INTENT(IN) :: A(:), LAMBDA, X(:)

      mwPointer mxCreateDoubleMatrix, mxCreateDoubleScalar, mxGetPr
      mwPointer mxDuplicateArray, mxGetIr, mxGetJc
      INTEGER*4 mexCallMATLAB

      mwPointer :: prhs_call(4), plhs_call(1)
      mwPointer :: mx_a, mx_lam, mx_x, mx_jac
      mwSize    :: n_sz, nnz_sz, ncols_p1
      INTEGER*4 :: status
      INTEGER   :: N, NCOLS, NNZ, I, col, row, pos

      REAL (KIND=R8), ALLOCATABLE :: ir_buf(:), jc_buf(:), vals(:)
      INTEGER, ALLOCATABLE :: ir(:), jc(:), row_count(:)

      N     = cb_n
      n_sz  = N
      NCOLS = N + 1

!     Call MATLAB: J = feval(rhojs_handle, a, lambda, x)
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
      IF (status .NE. 0) &
        CALL mexErrMsgTxt('HOMPACK:RHOJS: MATLAB callback failed')
      mx_jac = plhs_call(1)

!     Read jc array (NCOLS+1 entries for (N+1)-column matrix)
      ncols_p1 = NCOLS + 1
      ALLOCATE(jc_buf(NCOLS+1), jc(NCOLS+1))
      CALL mxCopyPtrToReal8(mxGetJc(mx_jac), jc_buf, ncols_p1)
      DO I = 1, NCOLS + 1
        jc(I) = TRANSFER(jc_buf(I), 1)
      END DO
      NNZ = jc(NCOLS + 1)
      DEALLOCATE(jc_buf)

!     Read ir and values
      nnz_sz = NNZ
      ALLOCATE(ir_buf(NNZ), ir(NNZ), vals(NNZ))
      CALL mxCopyPtrToReal8(mxGetIr(mx_jac), ir_buf, nnz_sz)
      CALL mxCopyPtrToReal8(mxGetPr(mx_jac), vals, nnz_sz)
      DO I = 1, NNZ
        ir(I) = TRANSFER(ir_buf(I), 1) + 1
      END DO
      DEALLOCATE(ir_buf)

!     Convert CSC -> CSR
!     Step 1: Count entries per row
      ALLOCATE(row_count(N))
      row_count = 0
      DO I = 1, NNZ
        row_count(ir(I)) = row_count(ir(I)) + 1
      END DO

!     Step 2: Build ROWPOS
      ROWPOS(1) = 1
      DO I = 1, N
        ROWPOS(I+1) = ROWPOS(I) + row_count(I)
      END DO

!     Step 3: Fill QRSPARSE and COLPOS
      row_count = 0
      DO col = 1, NCOLS
        DO I = jc(col) + 1, jc(col + 1)
          row = ir(I)
          pos = ROWPOS(row) + row_count(row)
          QRSPARSE(pos) = vals(I)
          COLPOS(pos)   = col
          row_count(row) = row_count(row) + 1
        END DO
      END DO

      DEALLOCATE(ir, jc, vals, row_count)
      CALL mxDestroyArray(prhs_call(1))
      CALL mxDestroyArray(mx_a)
      CALL mxDestroyArray(mx_lam)
      CALL mxDestroyArray(mx_x)
      CALL mxDestroyArray(mx_jac)
      RETURN
      END SUBROUTINE RHOJS
