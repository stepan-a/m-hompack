function test_callbacks()
%TEST_CALLBACKS  Check the values returned by the functions of the user.
%
%   A matrix with the wrong storage (sparse for a dense driver, full for a sparse
%   one) is converted, anything else which cannot be read is an error. Uses the
%   tridiagonal system of test_sparse.

fprintf('\n=== test_callbacks: values returned by the user functions ===\n');

N = 8;
x0 = zeros(N, 1);
f = @trid_f;
fsparse = @trid_fjac;
ffull = @(x) full(trid_fjac(x));

xref = fixpnf(x0, f, ffull);
assert(norm(f(xref)) < 1e-8, 'Reference solution: residual too large');

% --- Sparse Jacobian matrix with the dense drivers ---
x = fixpnf(x0, f, fsparse);
assert(norm(x - xref) < 1e-8, 'FIXPNF with a sparse Jacobian matrix');
x = fixpqf(x0, f, fsparse);
assert(norm(x - xref) < 1e-6, 'FIXPQF with a sparse Jacobian matrix');
x = fixpdf(x0, f, fsparse);
assert(norm(x - xref) < 1e-6, 'FIXPDF with a sparse Jacobian matrix');
fprintf('Sparse Jacobian matrix with the dense drivers: PASS\n');

% --- Full Jacobian matrix with the sparse drivers ---
x = fixpns(x0, f, ffull);
assert(norm(x - xref) < 1e-6, 'FIXPNS with a full Jacobian matrix');
x = fixpqs(x0, f, ffull);
assert(norm(x - xref) < 1e-6, 'FIXPQS with a full Jacobian matrix');
x = fixpds(x0, f, ffull);
assert(norm(x - xref) < 1e-6, 'FIXPDS with a full Jacobian matrix');
fprintf('Full Jacobian matrix with the sparse drivers: PASS\n');

% --- Sparse vector ---
x = fixpnf(x0, @(x) sparse(f(x)), ffull);
assert(norm(x - xref) < 1e-8, 'FIXPNF with a sparse vector');
fprintf('Sparse vector: PASS\n');

% --- Values which cannot be used ---
must_fail(@() fixpnf(x0, f, @(x) ones(N-1, N)), 'N x N matrix');
must_fail(@() fixpnf(x0, f, @(x) ones(N+1)), 'N x N matrix');
must_fail(@() fixpqf(x0, f, @(x) single(ffull(x))), 'real doubles');
must_fail(@() fixpdf(x0, f, @(x) complex(ffull(x), 1)), 'real doubles');
must_fail(@() fixpnf(x0, @(x) ones(N-1, 1), ffull), 'N elements');
must_fail(@() fixpnf(x0, @(x) 'abcdefgh', ffull), 'real doubles');
must_fail(@() fixpns(x0, f, @(x) sparse(N, N+1)), 'N x N matrix');
must_fail(@() fixpns(x0, @(x) ones(N+1, 1), fsparse), 'N elements');
must_fail(@() fixpnf(x0, @(a, lambda, x) f(x), @(a, lambda, x) ffull(x), ...
                     'problem', 'homotopy', 'a', x0), 'N x (N+1) matrix');
% More nonzero elements than the storage allocated by the driver
must_fail(@() fixpns(x0, f, fsparse, 'lenqr', 5), 'LENQR');
must_fail(@() fixpqs(x0, f, fsparse, 'lenqr', 5), 'LENQR');
must_fail(@() fixpds(x0, f, fsparse, 'lenqr', 5), 'LENQR');
fprintf('Unusable values: PASS\n\n');
end

% ---------------------------------------------------------------
% The call must stop with an error whose message contains the pattern
% ---------------------------------------------------------------
function must_fail(call, pattern)
    try
        call();
    catch err
        assert(~isempty(strfind(err.message, pattern)), ...
            'Unexpected error message: %s', err.message);
        return
    end
    error('An error was expected (%s)', pattern);
end

% ---------------------------------------------------------------
% Discretized  -u'' + u^3 = 1  on (0,1) with u(0)=u(N+1)=0
% ---------------------------------------------------------------
function v = trid_f(x)
    N = length(x);
    h2 = 1 / (N + 1)^2;
    v = (2*x - [0; x(1:N-1)] - [x(2:N); 0]) / h2 + x.^3 - 1;
end

function J = trid_fjac(x)
    N = length(x);
    h2 = 1 / (N + 1)^2;
    e = -ones(N, 1) / h2;
    J = spdiags([e, 2/h2 + 3*x.^2, e], [-1 0 1], N, N);
end
