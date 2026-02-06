#include "fintrf.h"
!-----------------------------------------------------------------------
! Module CALLBACK_STATE
!
! Stores MATLAB function handle pointers and Jacobian cache for the
! MEX callback mechanism. The gateway sets the handles before calling
! a HOMPACK90 driver; the user subroutines (F, FJAC, etc.) read them
! to call back into MATLAB via mexCallMATLAB / feval.
!-----------------------------------------------------------------------
      MODULE CALLBACK_STATE
      USE HOMPACK90  ! Force build ordering (Meson tracks this module)
      USE REAL_PRECISION, ONLY : R8
      IMPLICIT NONE

! MATLAB function handle pointers (set by gateway before driver call)
      mwPointer :: cb_f_handle   = 0  ! @f  or @rho
      mwPointer :: cb_jac_handle = 0  ! @fjac or @rhojac
      mwPointer :: cb_rhoa_handle = 0 ! @rhoa  (only FIXPDF homotopy)

! Problem configuration (set by gateway)
      INTEGER :: cb_n = 0             ! problem dimension N
      INTEGER :: cb_problem_type = 0  ! IFLAG: 0=fixpt,-1=zero,-2=hom

! Jacobian cache  --  HOMPACK calls FJAC(X,V,K) for K=1..N with the
! same X.  We call MATLAB once to get the full Jacobian and cache it.
      REAL (KIND=R8), ALLOCATABLE :: jac_cache(:,:)
      REAL (KIND=R8), ALLOCATABLE :: x_cache(:)
      REAL (KIND=R8) :: lambda_cache = -999.0_R8
      LOGICAL :: jac_cache_valid = .FALSE.

      CONTAINS

      SUBROUTINE CB_INVALIDATE_CACHE()
        jac_cache_valid = .FALSE.
      END SUBROUTINE CB_INVALIDATE_CACHE

      SUBROUTINE CB_CLEANUP()
        IF (ALLOCATED(jac_cache)) DEALLOCATE(jac_cache)
        IF (ALLOCATED(x_cache))   DEALLOCATE(x_cache)
        jac_cache_valid = .FALSE.
        cb_f_handle   = 0
        cb_jac_handle = 0
        cb_rhoa_handle = 0
        cb_n = 0
      END SUBROUTINE CB_CLEANUP

      END MODULE CALLBACK_STATE
