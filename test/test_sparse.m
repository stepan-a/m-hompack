function test_sparse()
%TEST_SPARSE  Validate sparse drivers (FIXPQS, FIXPNS, FIXPDS).
%
%   Uses a tridiagonal nonlinear system (discretized -u'' + u^3 = 1)
%   whose Jacobian has a FIXED tridiagonal sparsity pattern.

fprintf('\n=== test_sparse: tridiagonal system, N=8, zero finding ===\n');

N = 8;
x0 = zeros(N, 1);

f = @(x) trid_f(x);
fjacs = @(x) trid_fjacs(x);

% Verify the sparse Jacobian has consistent nnz
J0 = fjacs(x0);
fprintf('nnz at x0 = %d, pattern: %dx%d tridiagonal\n', nnz(J0), N, N);

% --- Test FIXPQS ---
fprintf('\n--- FIXPQS ---\n');
[x, lambda, info] = fixpqs(x0, f, fjacs, 'ansre', 1e-10, 'ansae', 1e-10);
fprintf('LAMBDA = %.8f   IFLAG = %d   NFE = %d   ARCLEN = %.3f\n', ...
    lambda, info.iflag, info.nfe, info.arclen);
fprintf('Solution: ');
fprintf(' %.6f', x);
fprintf('\n');
assert(info.iflag == 1, 'FIXPQS: Expected IFLAG=1, got %d', info.iflag);
assert(abs(lambda - 1.0) < 1e-6, 'FIXPQS: Expected lambda=1');
verify_solution(x, f, 1e-8, 'FIXPQS');
fprintf('FIXPQS PASS\n');

% --- Test FIXPNS ---
fprintf('\n--- FIXPNS ---\n');
[x, lambda, info] = fixpns(x0, f, fjacs, 'ansre', 1e-10, 'ansae', 1e-10);
fprintf('LAMBDA = %.8f   IFLAG = %d   NFE = %d   ARCLEN = %.3f\n', ...
    lambda, info.iflag, info.nfe, info.arclen);
fprintf('Solution: ');
fprintf(' %.6f', x);
fprintf('\n');
assert(info.iflag == 1, 'FIXPNS: Expected IFLAG=1, got %d', info.iflag);
assert(abs(lambda - 1.0) < 1e-6, 'FIXPNS: Expected lambda=1');
verify_solution(x, f, 1e-8, 'FIXPNS');
fprintf('FIXPNS PASS\n');

% --- Test FIXPDS ---
fprintf('\n--- FIXPDS ---\n');
[x, lambda, info] = fixpds(x0, f, fjacs, 'eps', 1e-10);
fprintf('LAMBDA = %.8f   IFLAG = %d   NFE = %d   ARCLEN = %.3f\n', ...
    lambda, info.iflag, info.nfe, info.arclen);
fprintf('Solution: ');
fprintf(' %.6f', x);
fprintf('\n');
assert(info.iflag == 1, 'FIXPDS: Expected IFLAG=1, got %d', info.iflag);
assert(abs(lambda - 1.0) < 1e-6, 'FIXPDS: Expected lambda=1');
verify_solution(x, f, 1e-8, 'FIXPDS');
fprintf('FIXPDS PASS\n');

fprintf('\nAll sparse tests PASS\n\n');
end

% ---------------------------------------------------------------
% Discretized  -u'' + u^3 = 1  on (0,1) with u(0)=u(N+1)=0
% h = 1/(N+1), F(i) = (-x(i-1) + 2*x(i) - x(i+1))/h^2 + x(i)^3 - 1
% ---------------------------------------------------------------
function v = trid_f(x)
    N = length(x);
    h = 1 / (N + 1);
    h2 = h^2;
    v = zeros(N, 1);
    for i = 1:N
        xim1 = 0; xip1 = 0;
        if i > 1, xim1 = x(i-1); end
        if i < N, xip1 = x(i+1); end
        v(i) = (-xim1 + 2*x(i) - xip1) / h2 + x(i)^3 - 1;
    end
end

% ---------------------------------------------------------------
% Sparse Jacobian: tridiagonal, always 3*N-2 nonzeros
% J(i,i)   = 2/h^2 + 3*x(i)^2
% J(i,i-1) = -1/h^2
% J(i,i+1) = -1/h^2
% ---------------------------------------------------------------
function J = trid_fjacs(x)
    N = length(x);
    h = 1 / (N + 1);
    h2 = h^2;
    d0 = 2/h2 + 3*x.^2;         % main diagonal (N x 1)
    e  = -ones(N, 1) / h2;       % off-diagonal value
    J = spdiags([e d0 e], [-1 0 1], N, N);
end

% ---------------------------------------------------------------
function verify_solution(x, f, tol, name)
    res = f(x);
    nrm = norm(res);
    assert(nrm < tol, '%s: Residual norm = %.2e > %.2e', name, nrm, tol);
end
