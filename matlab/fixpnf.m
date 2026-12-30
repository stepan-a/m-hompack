function [x, lambda, info] = fixpnf(x0, f, fjac, varargin)
%FIXPNF  Solve nonlinear system using normal-flow homotopy (dense Jacobian).
%
%   [x, lambda, info] = FIXPNF(x0, @f, @fjac)
%       Solve F(x)=0 starting from x0 (zero-finding, default).
%
%   [x, lambda, info] = FIXPNF(x0, @f, @fjac, Name, Value, ...)
%
%   Name-Value pairs:
%     'problem'  - 'zero' (default), 'fixpoint', or 'homotopy'
%     'a'        - parameter vector for 'homotopy' (required)
%     'arcre'    - relative arc-length error  (default 0, reset internally)
%     'arcae'    - absolute arc-length error  (default 0, reset internally)
%     'ansre'    - relative answer error      (default 1e-10)
%     'ansae'    - absolute answer error      (default 1e-10)
%     'trace'    - I/O unit for tracing, 0 = off (default 0)
%     'sspar'    - step-size parameters, 8-vector (default zeros)
%     'maxcall'  - max re-calls on IFLAG=2,3 (default 3)
%
%   Callback signatures:
%     For 'zero' or 'fixpoint':
%       v = f(x)        x is N-vector, v is N-vector
%       J = fjac(x)     x is N-vector, J is N x N matrix
%     For 'homotopy':
%       v = rho(a, lambda, x)          N-vector
%       J = rhojac(a, lambda, x)       N x (N+1) matrix
%
%   Outputs:
%     x      - solution N-vector
%     lambda - homotopy parameter (should be 1.0 on success)
%     info   - struct with fields: iflag, nfe, arclen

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
addParameter(p, 'arcre',   0,         @isnumeric);
addParameter(p, 'arcae',   0,         @isnumeric);
addParameter(p, 'ansre',   1e-10,     @isnumeric);
addParameter(p, 'ansae',   1e-10,     @isnumeric);
addParameter(p, 'trace',   0,         @isnumeric);
addParameter(p, 'sspar',   zeros(8,1),@isnumeric);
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

% Initialise A
if iflag == -2
    assert(~isempty(opts.a), ...
        'HOMPACK:fixpnf:missingA', ...
        'Parameter vector ''a'' is required for homotopy problems.');
    A = opts.a(:);
    assert(length(A) == N, 'HOMPACK:fixpnf:badA', ...
        '''a'' must have the same length as x0.');
else
    A = zeros(N, 1);
end

sspar = opts.sspar(:);
if length(sspar) < 8
    sspar(end+1:8) = 0;
end

arcre = opts.arcre;
arcae = opts.arcae;
ansre = opts.ansre;
ansae = opts.ansae;

% --- Call MEX with restart loop ---
for attempt = 0 : opts.maxcall
    [Y, iflag_out, arcre, arcae, ansre, ansae, nfe, arclen, A, sspar] = ...
        fixpnf_mex(N, Y, iflag, arcre, arcae, ansre, ansae, ...
                    opts.trace, A, sspar, f, fjac);

    if iflag_out == 1 || iflag_out >= 4
        break
    end
    % IFLAG 2 or 3: can continue with same parameters
    iflag = iflag_out;
end

% --- Build outputs ---
lambda = Y(1);
x      = Y(2:N+1);

info.iflag  = iflag_out;
info.nfe    = nfe;
info.arclen = arclen;
info.arcre  = arcre;
info.arcae  = arcae;
info.ansre  = ansre;
info.ansae  = ansae;

% Warn on abnormal return
if iflag_out ~= 1
    warning('HOMPACK:fixpnf:abnormal', ...
        'FIXPNF returned IFLAG = %d (expected 1).', iflag_out);
end
end
