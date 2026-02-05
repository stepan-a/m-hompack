function test_fixpqf()
%TEST_FIXPQF  Validate fixpqf against Brown's function (N=5, zero-finding).
%
%   Uses same test problem as test_fixpnf (Brown's function).

fprintf('\n=== test_fixpqf: Brown''s function, N=5, zero finding ===\n');

f = @(x) brown_f(x);
fjac = @(x) brown_fjac(x);

N  = 5;
x0 = zeros(N, 1);

[x, lambda, info] = fixpqf(x0, f, fjac, 'ansre', 1e-10, 'ansae', 1e-10);

fprintf('LAMBDA = %.8f   IFLAG = %d   NFE = %d   ARCLEN = %.3f\n', ...
    lambda, info.iflag, info.nfe, info.arclen);
fprintf('Solution: ');
fprintf(' %.8e', x);
fprintf('\n');

assert(info.iflag == 1, 'Expected IFLAG=1 (normal return), got %d', info.iflag);
assert(abs(lambda - 1.0) < 1e-6, ...
    'Expected lambda=1, got %.8f', lambda);
assert(norm(x - ones(N,1)) < 1e-6, ...
    'Expected x = [1,...,1], got max error = %.2e', max(abs(x-1)));

fprintf('PASS\n\n');
end

function v = brown_f(x)
    N = length(x);
    v = zeros(N, 1);
    v(1) = prod(x) - 1;
    v(2:N) = sum(x) - (N+1) + x(2:N);
end

function J = brown_fjac(x)
    N = length(x);
    J = zeros(N, N);
    for k = 1:N
        p = 1;
        for j = [1:k-1, k+1:N]
            p = p * x(j);
        end
        J(1, k) = p;
    end
    J(2:N, :) = 1;
    for i = 2:N
        J(i, i) = J(i, i) + 1;
    end
end
