function test_fixpnf()
%TEST_FIXPNF  Validate fixpnf against Brown's function (N=5, zero-finding).
%
%   Expected output (from MAINF.f):
%     LAMBDA = 1.0,  IFLAG = 1,  19 Jacobian evaluations
%     Solution = [1, 1, 1, 1, 1]

fprintf('\n=== test_fixpnf: Brown''s function, N=5, zero finding ===\n');

% Brown's function:
%   F(1) = prod(x) - 1
%   F(i) = sum(x) - (N+1) + x(i)   for i = 2..N
f = @(x) brown_f(x);

% Full Jacobian of Brown's function
fjac = @(x) brown_fjac(x);

% Starting point
N  = 5;
x0 = zeros(N, 1);

% Solve
[x, lambda, info] = fixpnf(x0, f, fjac, 'ansre', 1e-10, 'ansae', 1e-10);

% Display results
fprintf('LAMBDA = %.8f   IFLAG = %d   NFE = %d   ARCLEN = %.3f\n', ...
    lambda, info.iflag, info.nfe, info.arclen);
fprintf('Solution: ');
fprintf(' %.8e', x);
fprintf('\n');

% Assertions
assert(info.iflag == 1, 'Expected IFLAG=1 (normal return), got %d', info.iflag);
assert(abs(lambda - 1.0) < 1e-6, ...
    'Expected lambda=1, got %.8f', lambda);
assert(norm(x - ones(N,1)) < 1e-6, ...
    'Expected x = [1,...,1], got max error = %.2e', max(abs(x-1)));

fprintf('PASS\n\n');
end

% ---------------------------------------------------------------
function v = brown_f(x)
    N = length(x);
    v = zeros(N, 1);
    v(1) = prod(x) - 1;
    v(2:N) = sum(x) - (N+1) + x(2:N);
end

% ---------------------------------------------------------------
function J = brown_fjac(x)
    N = length(x);
    J = zeros(N, N);
    % Row 1: d(prod(x)-1)/dx_k = prod(x)/x_k  (= product of all other x_j)
    for k = 1:N
        p = 1;
        for j = [1:k-1, k+1:N]
            p = p * x(j);
        end
        J(1, k) = p;
    end
    % Rows 2..N: d(sum(x)-(N+1)+x_i)/dx_k = 1 + delta(i,k)
    J(2:N, :) = 1;
    for i = 2:N
        J(i, i) = J(i, i) + 1;
    end
end
