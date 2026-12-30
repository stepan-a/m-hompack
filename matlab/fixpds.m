function [x, lambda, info] = fixpds(x0, f, fjacs, varargin)
%FIXPDS  Solve nonlinear system using ODE-based homotopy (sparse Jacobian).
%
%   [x, lambda, info] = FIXPDS(x0, @f, @fjacs)
%       Solve F(x)=0 starting from x0 (zero-finding, default).
%
%   [x, lambda, info] = FIXPDS(x0, @f, @fjacs, Name, Value, ...)
%
%   Name-Value pairs:
%     'problem'  - 'zero' (default), 'fixpoint', or 'homotopy'
%     'a'        - parameter vector for 'homotopy' (required)
%     'ndima'    - dimension of A for homotopy (default N)
%     'rhoa'     - function_handle @rhoa(lambda, x) returning A
%                  (required for homotopy)
%     'arctol'   - arc-length tolerance (default 0, reset internally)
%     'eps'      - answer tolerance     (default 1e-10)
%     'trace'    - I/O unit for tracing, 0 = off (default 0)
%     'maxcall'  - max re-calls on IFLAG=2,3 (default 3)
%     'lenqr'    - number of nonzeros (auto-detected if omitted)
%
%   Callback signatures:
%     For 'zero' or 'fixpoint':
%       v = f(x)        x is N-vector, v is N-vector
%       J = fjacs(x)    x is N-vector, J is N x N SPARSE matrix
%     For 'homotopy':
%       a = rhoa(lambda, x)                  NDIMA-vector
%       J = rhojs(a, lambda, x)              N x (N+1) SPARSE matrix
%
%   Only sparse row storage (MODE=2) is supported.
%
%   Outputs:
%     x      - solution N-vector
%     lambda - homotopy parameter (should be 1.0 on success)
%     info   - struct with fields: iflag, nfe, arclen, arctol, eps

% --- Parse inputs ---
p = inputParser;
% With partial matching, Octave takes 'a' for another parameter
if exist('OCTAVE_VERSION', 'builtin')
    p.PartialMatching = false;
end
addRequired(p, 'x0',    @(v) isnumeric(v) && isvector(v));
addRequired(p, 'f',     @(v) isa(v, 'function_handle'));
addRequired(p, 'fjacs', @(v) isa(v, 'function_handle'));
addParameter(p, 'problem', 'zero', ...
    @(v) any(strcmp(v, {'zero','fixpoint','homotopy'})));
addParameter(p, 'a',       [],        @isnumeric);
addParameter(p, 'ndima',   [],        @isnumeric);
addParameter(p, 'rhoa',    [],        @(v) isempty(v) || isa(v, 'function_handle'));
addParameter(p, 'arctol',  0,         @isnumeric);
addParameter(p, 'eps',     1e-10,     @isnumeric);
addParameter(p, 'trace',   0,         @isnumeric);
addParameter(p, 'maxcall', 3,         @isnumeric);
addParameter(p, 'lenqr',   [],        @isnumeric);
parse(p, x0, f, fjacs, varargin{:});
opts = p.Results;

x0 = x0(:);
N  = length(x0);
MODE = 2;

switch opts.problem
    case 'fixpoint', iflag = 0;
    case 'zero',     iflag = -1;
    case 'homotopy', iflag = -2;
end

if iflag == -2
    assert(~isempty(opts.rhoa), ...
        'HOMPACK:fixpds:missingRHOA', ...
        'Function handle ''rhoa'' is required for homotopy problems.');
    if isempty(opts.a)
        if isempty(opts.ndima), NDIMA = N; else, NDIMA = opts.ndima; end
        A = zeros(NDIMA, 1);
    else
        A = opts.a(:);
        NDIMA = length(A);
    end
else
    NDIMA = N;
    A = zeros(N, 1);
end

if isempty(opts.lenqr)
    if iflag == -2
        J0 = fjacs(A, 0, x0);
    else
        J0 = fjacs(x0);
    end
    LENQR = nnz(J0);
else
    LENQR = opts.lenqr;
end

Y = [x0; 0];

arctol  = opts.arctol;
eps_val = opts.eps;

if iflag == -2
    rhoa_handle = opts.rhoa;
    mex_args = {N, Y, iflag, arctol, eps_val, opts.trace, A, NDIMA, ...
                MODE, LENQR, f, fjacs, rhoa_handle};
else
    mex_args = {N, Y, iflag, arctol, eps_val, opts.trace, A, NDIMA, ...
                MODE, LENQR, f, fjacs};
end

for attempt = 0 : opts.maxcall
    [Y, iflag_out, arctol, eps_val, nfe, arclen, A] = ...
        fixpds_mex(mex_args{:});

    if iflag_out == 1 || iflag_out >= 4
        break
    end
    mex_args{2} = Y;
    mex_args{3} = iflag_out;
    mex_args{4} = arctol;
    mex_args{5} = eps_val;
    mex_args{7} = A;
end

x      = Y(1:N);
lambda = Y(N+1);

info.iflag  = iflag_out;
info.nfe    = nfe;
info.arclen = arclen;
info.arctol = arctol;
info.eps    = eps_val;

if iflag_out ~= 1
    warning('HOMPACK:fixpds:abnormal', ...
        'FIXPDS returned IFLAG = %d (expected 1).', iflag_out);
end
end
