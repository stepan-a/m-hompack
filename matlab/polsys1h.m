function [roots_out, info] = polsys1h(numt, coef, kdeg, varargin)
%POLSYS1H  Find all solutions to a polynomial system using homotopy.
%
%   [roots, info] = POLSYS1H(numt, coef, kdeg)
%   [roots, info] = POLSYS1H(numt, coef, kdeg, Name, Value, ...)
%
%   Solves the system F(x) = 0 where
%
%     F_j(x) = sum_{k=1}^{numt(j)} coef(j,k) * x(1)^kdeg(j,1,k) * ... * x(N)^kdeg(j,N,k)
%
%   for j = 1, ..., N.
%
%   Required inputs:
%     numt  - N-vector of integers: number of terms per equation
%     coef  - N x MAXT matrix: coefficients (MAXT = max(numt))
%     kdeg  - N x N x MAXT array: variable degrees
%             kdeg(j,l,k) = degree of variable l in term k of equation j
%
%   Name-Value pairs:
%     'scale'       - true/false, use automatic scaling (default true)
%     'epsbig'      - path tracking tolerance (default 1e-4)
%     'epssml'      - solution accuracy (default 1e-14)
%     'sspar'       - step-size parameters, 8-vector (default zeros)
%     'numrr'       - max restarts per path (default 10)
%     'paths'       - which paths to track (default all);
%                     vector of path indices, or 'all'. The outputs
%                     associated to the other paths are NaN
%
%   Outputs:
%     roots - N x TOTDG complex matrix (solutions across paths)
%     info  - struct with fields:
%               lambda  - TOTDG-vector of lambda values
%               iflg1   - global flag (input validation)
%               iflg2   - TOTDG-vector of per-path flags (1 if the path
%                         converged, 0 if it was not tracked)
%               nfe     - TOTDG-vector of function evaluations
%               arclen  - TOTDG-vector of arc lengths
%               totdg   - total degree
%               z       - (N+1) x TOTDG complex projective coordinates

% --- Parse inputs ---
p = inputParser;
addRequired(p, 'numt', @(v) isnumeric(v) && isvector(v));
addRequired(p, 'coef', @(v) isnumeric(v) && ismatrix(v));
addRequired(p, 'kdeg', @(v) isnumeric(v) && ndims(v) <= 3);
addParameter(p, 'scale',       true, @islogical);
addParameter(p, 'epsbig',      1e-4, @isnumeric);
addParameter(p, 'epssml',      1e-14, @isnumeric);
addParameter(p, 'sspar',       zeros(8,1), @isnumeric);
addParameter(p, 'numrr',       10,    @isnumeric);
addParameter(p, 'paths',       'all');
parse(p, numt, coef, kdeg, varargin{:});
opts = p.Results;

% The MEX file reads these arrays as doubles, any other class crashes MATLAB
numt = double(numt(:));
coef = double(coef);
kdeg = double(kdeg);
N    = length(numt);
MAXT = max(numt);

% Validate dimensions
assert(size(coef, 1) == N, ...
    'HOMPACK:polsys1h:badCOEF', 'COEF must have N rows.');
if size(coef, 2) < MAXT
    error('HOMPACK:polsys1h:badCOEF', ...
        'COEF must have at least %d columns (max(numt)).', MAXT);
end

% kdeg should be N x N x MAXT  (or at least N x N x max_terms_used)
if ndims(kdeg) == 2
    % Single term: kdeg is N x N, expand to N x N x 1
    kdeg = reshape(kdeg, [N, N, 1]);
end
assert(size(kdeg, 1) == N && size(kdeg, 2) == N, ...
    'HOMPACK:polsys1h:badKDEG', 'KDEG must be N x N x MAXT.');

% Pad COEF and KDEG to exactly MAXT columns/pages if needed
if size(coef, 2) > MAXT
    coef = coef(:, 1:MAXT);
end
if size(kdeg, 3) < MAXT
    kdeg(end, end, MAXT) = 0;  % extend with zeros
end
if size(kdeg, 3) > MAXT
    kdeg = kdeg(:, :, 1:MAXT);
end

% Compute total degree = product of degrees of each equation
% Degree of equation j = max over terms k of sum of kdeg(j,:,k)
totdg = 1;
for j = 1:N
    max_deg = 0;
    for k = 1:numt(j)
        term_deg = sum(kdeg(j, :, k));
        if term_deg > max_deg
            max_deg = term_deg;
        end
    end
    totdg = totdg * max_deg;
end

% Build IFLG1 from options. The projective transformation is always used:
% without it POLSYS1H writes outside of ROOTS.
iflg1 = 10 + opts.scale;

% Build IFLG2 array
iflg2 = zeros(totdg, 1);
if ischar(opts.paths) && strcmp(opts.paths, 'all')
    iflg2(:) = -2;  % track all paths
else
    % Track only specified paths
    iflg2(:) = 0;
    iflg2(opts.paths) = -2;
end

% SSPAR
sspar = double(opts.sspar(:));
if length(sspar) < 8
    sspar(end+1:8) = 0;
end

% Expand KDEG to N x (N+1) x MAXT (add homogeneous variable column)
kdeg_full = zeros(N, N+1, MAXT);
kdeg_full(:, 1:N, :) = kdeg;
% Column N+1 is for the homogeneous variable, initialized to 0

% Flatten KDEG for MEX (column-major: N*(N+1)*MAXT)
kdeg_flat = kdeg_full(:);

% --- Call MEX ---
[lambda, roots_flat, arclen, nfe, iflg1_out, iflg2_out] = ...
    polsys1h_mex(N, MAXT, totdg, double(numt), coef, kdeg_flat, ...
                  iflg1, double(iflg2), opts.epsbig, opts.epssml, ...
                  sspar, opts.numrr);

% Check for input errors
if iflg1_out < 0
    error('HOMPACK:polsys1h:inputError', ...
        'POLSYS1H input error: IFLG1 = %d', iflg1_out);
end

% Reshape ROOTS: flat 2*(N+1)*TOTDG -> 2 x (N+1) x TOTDG
roots_raw = reshape(roots_flat, [2, N+1, totdg]);

% POLSYS1H does not set the outputs of the paths which are not tracked
skipped = iflg2 ~= -2;
roots_raw(:, :, skipped) = NaN;
lambda(skipped) = NaN;
nfe(skipped) = NaN;
arclen(skipped) = NaN;

% Build complex roots: N x TOTDG
% (no squeeze, which returns a wrong shape if N = 1 or TOTDG = 1)
roots_out = complex(reshape(roots_raw(1, 1:N, :), [N, totdg]), ...
                     reshape(roots_raw(2, 1:N, :), [N, totdg]));

% Build info struct
info.lambda = lambda;
info.iflg1  = iflg1_out;
info.iflg2  = iflg2_out;
info.nfe    = nfe;
info.arclen = arclen;
info.totdg  = totdg;
% Projective coordinates (complex): (N+1) x TOTDG
info.z = complex(reshape(roots_raw(1, :, :), [N+1, totdg]), ...
                  reshape(roots_raw(2, :, :), [N+1, totdg]));

% Warn if any paths failed
bad = find(iflg2_out ~= 1 & ~skipped);
if ~isempty(bad)
    warning('HOMPACK:polsys1h:pathFailed', ...
        '%d path(s) returned non-normal IFLG2 values.', length(bad));
end

end
