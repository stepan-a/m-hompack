function [x, lambda, info] = fixpdf(x0, f, fjac, varargin)
%FIXPDF  Solve nonlinear system using ODE-based homotopy (dense Jacobian).
%
%   [x, lambda, info] = FIXPDF(x0, @f, @fjac)
%       Solve F(x)=0 starting from x0 (zero-finding, default).
%
%   [x, lambda, info] = FIXPDF(x0, @f, @fjac, Name, Value, ...)
%
%   Name-Value pairs:
%     'problem'  - 'zero' (default), 'fixpoint', or 'homotopy'
%     'a'        - parameter vector for 'homotopy' (required).
%                  For homotopy, length may differ from N (set via 'ndima').
%     'ndima'    - dimension of A for homotopy (default N)
%     'arctol'   - arc-length tolerance (default 0, reset internally)
%     'eps'      - answer tolerance     (default 1e-10)
%     'trace'    - I/O unit for tracing, 0 = off (default 0)
%     'maxcall'  - max re-calls on IFLAG=2,3 (default 3)
%
%   For 'homotopy' problems, fjac is the @rhojac callback and an
%   additional 'rhoa' parameter must be supplied:
%     'rhoa'     - function_handle @rhoa(lambda, x) returning A
%
%   Callback signatures:
%     For 'zero' or 'fixpoint':
%       v = f(x)        x is N-vector, v is N-vector
%       J = fjac(x)     x is N-vector, J is N x N matrix
%     For 'homotopy':
%       a = rhoa(lambda, x)            NDIMA-vector
%       J = rhojac(a, lambda, x)       N x (N+1) matrix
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
addRequired(p, 'x0',   @(v) isnumeric(v) && isvector(v));
addRequired(p, 'f',    @(v) isa(v, 'function_handle'));
addRequired(p, 'fjac', @(v) isa(v, 'function_handle'));
addParameter(p, 'problem', 'zero', ...
    @(v) any(strcmp(v, {'zero','fixpoint','homotopy'})));
addParameter(p, 'a',       [],        @isnumeric);
addParameter(p, 'ndima',   [],        @isnumeric);
addParameter(p, 'rhoa',    [],        @(v) isempty(v) || isa(v, 'function_handle'));
addParameter(p, 'arctol',  0,         @isnumeric);
addParameter(p, 'eps',     1e-10,     @isnumeric);
addParameter(p, 'trace',   0,         @isnumeric);
addParameter(p, 'maxcall', 3,         @isnumeric);
parse(p, x0, f, fjac, varargin{:});
opts = p.Results;

x0 = x0(:);
N  = length(x0);

% Map problem type to IFLAG
switch opts.problem
    case 'fixpoint', iflag = 0;
    case 'zero',     iflag = -1;
    case 'homotopy', iflag = -2;
end

% Build initial Y = [lambda; x0]  (lambda=0 on first call)
Y = [0; x0];

% Initialise A and NDIMA
if iflag == -2
    % Homotopy mode
    assert(~isempty(opts.rhoa), ...
        'HOMPACK:fixpdf:missingRHOA', ...
        'Function handle ''rhoa'' is required for homotopy problems.');
    if isempty(opts.a)
        if isempty(opts.ndima)
            NDIMA = N;
        else
            NDIMA = opts.ndima;
        end
        A = zeros(NDIMA, 1);
    else
        A = opts.a(:);
        NDIMA = length(A);
    end
else
    % Fixed point / zero finding
    NDIMA = N;
    A = zeros(N, 1);
end

arctol = opts.arctol;
eps_val = opts.eps;

% --- Build MEX call arguments ---
% For homotopy: f_handle is unused, jac_handle = @rhojac, rhoa_handle = @rhoa
% For fixpt/zero: f_handle = @f, jac_handle = @fjac
if iflag == -2
    rhoa_handle = opts.rhoa;
    mex_args = {N, Y, iflag, arctol, eps_val, opts.trace, A, NDIMA, ...
                f, fjac, rhoa_handle};
else
    mex_args = {N, Y, iflag, arctol, eps_val, opts.trace, A, NDIMA, ...
                f, fjac};
end

% --- Call MEX with restart loop ---
for attempt = 0 : opts.maxcall
    [Y, iflag_out, arctol, eps_val, nfe, arclen, A] = ...
        fixpdf_mex(mex_args{:});

    if iflag_out == 1 || iflag_out >= 4
        break
    end
    % IFLAG 2 or 3: can continue with same parameters
    mex_args{2} = Y;
    mex_args{3} = iflag_out;
    mex_args{4} = arctol;
    mex_args{5} = eps_val;
    mex_args{7} = A;
end

% --- Build outputs ---
lambda = Y(1);
x      = Y(2:N+1);

info.iflag  = iflag_out;
info.nfe    = nfe;
info.arclen = arclen;
info.arctol = arctol;
info.eps    = eps_val;

% Warn on abnormal return
if iflag_out ~= 1
    warning('HOMPACK:fixpdf:abnormal', ...
        'FIXPDF returned IFLAG = %d (expected 1).', iflag_out);
end
end
