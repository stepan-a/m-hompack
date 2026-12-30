/* MATLAB MEX API symbols (interleaved complex, suffix _800) for GNU Octave.
 *
 * Octave provides the same functions under other names. Each function below only
 * calls its Octave counterpart, so that the Fortran sources, bound to the MATLAB
 * symbols in mex_api.f08, are the same for MATLAB and Octave.
 *
 * SPDX-License-Identifier: MIT
 */

/* Must be defined before the inclusion of mex.h. */
#define MX_HAS_INTERLEAVED_COMPLEX 1
#include "mex.h"

/* Symbols read by Octave when it loads a MEX file (mkoctfile adds them to the MEX
 * files it links): version of the MEX library, and complex numbers convention.
 * Octave 10 or later refuses the MEX file if the first one is not its own version. */
const int __octave_mex_soversion__ = 1;
const int __mx_has_interleaved_complex__ = 1;

double mxGetScalar_800(const mxArray *p) { return mxGetScalar(p); }

mxArray *mxCreateDoubleScalar_800(double x) { return mxCreateDoubleScalar(x); }

mxArray *mxCreateDoubleMatrix_800(mwSize m, mwSize n, mxComplexity flag)
{
  return mxCreateDoubleMatrix(m, n, flag);
}

mxArray *mxDuplicateArray_800(const mxArray *p) { return mxDuplicateArray(p); }

void mxDestroyArray_800(mxArray *p) { mxDestroyArray(p); }

bool mxIsSparse_800(const mxArray *p) { return mxIsSparse(p); }

size_t mxGetNumberOfElements_800(const mxArray *p) { return mxGetNumberOfElements(p); }

size_t mxGetM_800(const mxArray *p) { return mxGetM(p); }

size_t mxGetN_800(const mxArray *p) { return mxGetN(p); }

bool mxIsDouble_800(const mxArray *p) { return mxIsDouble(p); }

bool mxIsComplex_800(const mxArray *p) { return mxIsComplex(p); }

mwSize mxGetNzmax_800(const mxArray *p) { return mxGetNzmax(p); }

double *mxGetDoubles_800(const mxArray *p) { return mxGetDoubles(p); }

mwIndex *mxGetIr_800(const mxArray *p) { return mxGetIr(p); }

mwIndex *mxGetJc_800(const mxArray *p) { return mxGetJc(p); }

void mexErrMsgTxt_800(const char *message) { mexErrMsgTxt(message); }

int mexCallMATLAB_800(int nlhs, mxArray *plhs[], int nrhs, mxArray *prhs[], const char *name)
{
  return mexCallMATLAB(nlhs, plhs, nrhs, prhs, name);
}

/* mex_api.f08 uses 64-bit integers for these types. */
_Static_assert(sizeof(mwSize) == sizeof(size_t) && sizeof(mwIndex) == sizeof(size_t),
               "Octave must be compiled with 64-bit indices");
