! Fortran interface to a few functions of the MATLAB C Matrix and MEX APIs.
!
! Written from the MathWorks documentation of the C API.
!
! SPDX-License-Identifier: MIT
!
! An mxArray is an opaque object, always handled through a type(c_ptr). The
! procedures are bound to the interleaved complex version of the API (R2018a or
! later), whose symbols end with _800.

module mex_api
  use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_size_t, c_double, c_bool, &
       c_char, c_null_char, c_associated, c_f_pointer
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private

  public :: mwSize, mwIndex, mxREAL
  public :: mxGetScalar, mxCreateDoubleScalar, mxCreateDoubleMatrix
  public :: mxDuplicateArray, mxDestroyArray
  public :: mxGetDoubles, mxGetIr, mxGetJc
  public :: mxIsDouble, mxIsComplex, mxIsSparse, mxGetM, mxGetN, mxGetNumberOfElements
  public :: mexErrMsgTxt, mexCallMATLAB

  integer, parameter :: mwSize = c_size_t
  integer, parameter :: mwIndex = c_size_t

  ! First value of the C enumeration mxComplexity.
  integer(c_int), parameter :: mxREAL = 0_c_int

  ! Target of the pointers returned for arrays without any element.
  real(real64), target, save :: no_doubles(0)

  ! C functions which can be called directly.
  interface
     real(c_double) function mxGetScalar(p) bind(c, name='mxGetScalar_800')
       import :: c_double, c_ptr
       type(c_ptr), value :: p
     end function mxGetScalar

     type(c_ptr) function mxCreateDoubleScalar(x) bind(c, name='mxCreateDoubleScalar_800')
       import :: c_double, c_ptr
       real(c_double), value :: x
     end function mxCreateDoubleScalar

     type(c_ptr) function mxCreateDoubleMatrix(m, n, flag) bind(c, name='mxCreateDoubleMatrix_800')
       import :: c_int, c_ptr, mwSize
       integer(mwSize), value :: m, n
       integer(c_int), value :: flag
     end function mxCreateDoubleMatrix

     type(c_ptr) function mxDuplicateArray(p) bind(c, name='mxDuplicateArray_800')
       import :: c_ptr
       type(c_ptr), value :: p
     end function mxDuplicateArray

     subroutine mxDestroyArray(p) bind(c, name='mxDestroyArray_800')
       import :: c_ptr
       type(c_ptr), value :: p
     end subroutine mxDestroyArray

     logical(c_bool) function mxIsDouble(p) bind(c, name='mxIsDouble_800')
       import :: c_bool, c_ptr
       type(c_ptr), value :: p
     end function mxIsDouble

     logical(c_bool) function mxIsComplex(p) bind(c, name='mxIsComplex_800')
       import :: c_bool, c_ptr
       type(c_ptr), value :: p
     end function mxIsComplex

     logical(c_bool) function mxIsSparse(p) bind(c, name='mxIsSparse_800')
       import :: c_bool, c_ptr
       type(c_ptr), value :: p
     end function mxIsSparse

     integer(c_size_t) function mxGetM(p) bind(c, name='mxGetM_800')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: p
     end function mxGetM

     ! Product of the dimensions after the first one.
     integer(c_size_t) function mxGetN(p) bind(c, name='mxGetN_800')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: p
     end function mxGetN

     integer(c_size_t) function mxGetNumberOfElements(p) bind(c, name='mxGetNumberOfElements_800')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: p
     end function mxGetNumberOfElements
  end interface

  ! C functions used by the wrappers below, not visible from outside.
  interface
     integer(mwSize) function nzmax(p) bind(c, name='mxGetNzmax_800')
       import :: c_ptr, mwSize
       type(c_ptr), value :: p
     end function nzmax

     type(c_ptr) function doubles_address(p) bind(c, name='mxGetDoubles_800')
       import :: c_ptr
       type(c_ptr), value :: p
     end function doubles_address

     type(c_ptr) function ir_address(p) bind(c, name='mxGetIr_800')
       import :: c_ptr
       type(c_ptr), value :: p
     end function ir_address

     type(c_ptr) function jc_address(p) bind(c, name='mxGetJc_800')
       import :: c_ptr
       type(c_ptr), value :: p
     end function jc_address

     subroutine raise_error(message) bind(c, name='mexErrMsgTxt_800')
       import :: c_char
       character(kind=c_char), intent(in) :: message(*)
     end subroutine raise_error

     integer(c_int) function call_matlab(nlhs, plhs, nrhs, prhs, name) bind(c, name='mexCallMATLAB_800')
       import :: c_char, c_int, c_ptr
       integer(c_int), value :: nlhs, nrhs
       type(c_ptr), intent(inout) :: plhs(*)
       type(c_ptr), intent(in) :: prhs(*)
       character(kind=c_char), intent(in) :: name(*)
     end function call_matlab
  end interface

contains

  ! Data of a real double array, in column-major order. Only the stored values
  ! (nzmax of them) if the array is sparse.
  function mxGetDoubles(p) result(x)
    type(c_ptr), intent(in) :: p
    real(real64), pointer, contiguous :: x(:)
    type(c_ptr) :: address
    address = doubles_address(p)
    if (.not. c_associated(address)) then
       x => no_doubles
    else if (mxIsSparse(p)) then
       call c_f_pointer(address, x, [nzmax(p)])
    else
       call c_f_pointer(address, x, [mxGetNumberOfElements(p)])
    end if
  end function mxGetDoubles

  ! Row numbers, starting from 0, of the values stored in a sparse array. The
  ! result is a null pointer if the array is not sparse.
  function mxGetIr(p) result(ir)
    type(c_ptr), intent(in) :: p
    integer(mwIndex), pointer, contiguous :: ir(:)
    nullify(ir)
    if (mxIsSparse(p)) call c_f_pointer(ir_address(p), ir, [nzmax(p)])
  end function mxGetIr

  ! Column j of a sparse array holds the stored values jc(j)+1 to jc(j+1), when
  ! these are counted from 1. Null pointer if the array is not sparse.
  function mxGetJc(p) result(jc)
    type(c_ptr), intent(in) :: p
    integer(mwIndex), pointer, contiguous :: jc(:)
    nullify(jc)
    if (mxIsSparse(p)) call c_f_pointer(jc_address(p), jc, [mxGetN(p)+1_mwSize])
  end function mxGetJc

  ! Stop the MEX file with an error. MATLAB takes over, there is no return: the
  ! procedure is never left normally, hence recursive (also required by gfortran's
  ! -fcheck=recursion).
  recursive subroutine mexErrMsgTxt(message)
    character(len=*), intent(in) :: message
    ! A local variable, since an allocated temporary would never be freed.
    character(kind=c_char, len=len(message)+1) :: c_message
    c_message(:len(message)) = message
    c_message(len(message)+1:) = c_null_char
    call raise_error(c_message)
  end subroutine mexErrMsgTxt

  ! Call a MATLAB function, the result is 0 on success. An error in the function
  ! stops the MEX file. Recursive, as the function may call the same MEX file.
  recursive function mexCallMATLAB(nlhs, plhs, nrhs, prhs, name) result(status)
    integer(c_int), intent(in) :: nlhs, nrhs
    type(c_ptr), intent(inout) :: plhs(*)
    type(c_ptr), intent(in) :: prhs(*)
    character(len=*), intent(in) :: name
    integer(c_int) :: status
    character(kind=c_char, len=len(name)+1) :: c_name
    c_name(:len(name)) = name
    c_name(len(name)+1:) = c_null_char
    status = call_matlab(nlhs, plhs, nrhs, prhs, c_name)
  end function mexCallMATLAB

end module mex_api
