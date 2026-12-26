function test_polsys1h()
%TEST_POLSYS1H  Validate polsys1h with two quadrics (from MAINP.f).
%
%   Expected: 4 paths, 2 real finite solutions, 2 complex finite solutions.
%   Total degree = 2*2 = 4.
%
%   Real solution 1:  x1 ~ 2342.34,  x2 ~ -0.7883
%   Real solution 2:  x1 ~ 0.09089, x2 ~ -0.09115

fprintf('\n=== test_polsys1h: Two quadrics, 4 paths ===\n');

N = 2;

% Number of terms per equation
numt = [6; 6];

% Coefficients: coef(j,k) = coefficient of term k in equation j
MAXT = 6;
coef = zeros(N, MAXT);

% Equation 1:
%   -0.00098*x1^2 + 978000*x2^2 - 9.8*x1*x2 - 235*x1 + 88900*x2 - 1
coef(1,1) = -0.00098;
coef(1,2) =  978000.0;
coef(1,3) = -9.8;
coef(1,4) = -235.0;
coef(1,5) =  88900.0;
coef(1,6) = -1.0;

% Equation 2:
%   -0.01*x1^2 - 0.984*x2^2 - 29.7*x1*x2 + 0.00987*x1 - 0.124*x2 - 0.25
coef(2,1) = -0.0100;
coef(2,2) = -0.9840;
coef(2,3) = -29.70;
coef(2,4) =  0.00987;
coef(2,5) = -0.1240;
coef(2,6) = -0.2500;

% Degree array: kdeg(j,l,k) = degree of variable l in term k of equation j
kdeg = zeros(N, N, MAXT);

% Equation 1 degrees:
kdeg(1,1,1) = 2; kdeg(1,2,1) = 0;  % x1^2
kdeg(1,1,2) = 0; kdeg(1,2,2) = 2;  % x2^2
kdeg(1,1,3) = 1; kdeg(1,2,3) = 1;  % x1*x2
kdeg(1,1,4) = 1; kdeg(1,2,4) = 0;  % x1
kdeg(1,1,5) = 0; kdeg(1,2,5) = 1;  % x2
kdeg(1,1,6) = 0; kdeg(1,2,6) = 0;  % constant

% Equation 2 degrees:
kdeg(2,1,1) = 2; kdeg(2,2,1) = 0;  % x1^2
kdeg(2,1,2) = 0; kdeg(2,2,2) = 2;  % x2^2
kdeg(2,1,3) = 1; kdeg(2,2,3) = 1;  % x1*x2
kdeg(2,1,4) = 1; kdeg(2,2,4) = 0;  % x1
kdeg(2,1,5) = 0; kdeg(2,2,5) = 1;  % x2
kdeg(2,1,6) = 0; kdeg(2,2,6) = 0;  % constant

% Solve
[roots_sol, info] = polsys1h(numt, coef, kdeg, ...
    'scale', true, ...
    'epsbig', 1e-4, 'epssml', 1e-14, ...
    'sspar', [0;0;0;0;1;0;0;0], 'numrr', 10);

% Display results
fprintf('IFLG1 = %d   TOTDG = %d\n', info.iflg1, info.totdg);
total_nfe = 0;
for m = 1:info.totdg
    fprintf('\nPath %d:  IFLG2=%d  NFE=%d  ARCLEN=%.3f  LAMBDA=%.8e\n', ...
        m, info.iflg2(m), info.nfe(m), info.arclen(m), info.lambda(m));
    for j = 1:N
        fprintf('  x(%d) = %.14e + %.14e i\n', j, ...
            real(roots_sol(j,m)), imag(roots_sol(j,m)));
    end
    total_nfe = total_nfe + info.nfe(m);
end
fprintf('\nTotal NFE = %d\n', total_nfe);

% --- Assertions ---
assert(info.totdg == 4, 'Expected TOTDG=4, got %d', info.totdg);
assert(all(info.iflg2 == 1), ...
    'Expected all paths to converge (IFLG2=1)');

% Check that all lambdas are near 1
assert(all(abs(info.lambda - 1) < 1e-4), ...
    'Expected all lambda near 1');

% Identify real solutions (small imaginary part)
real_tol = 1e-4;
real_mask = all(abs(imag(roots_sol)) < real_tol, 1);
n_real = sum(real_mask);
fprintf('\nNumber of real solutions: %d\n', n_real);
assert(n_real == 2, 'Expected 2 real solutions, got %d', n_real);

% Check the two known real solutions
real_sols = real(roots_sol(:, real_mask));
% Sort by x1 for consistent comparison
[~, idx] = sort(real_sols(1,:));
real_sols = real_sols(:, idx);

% Solution 1 (small): x1 ~ 0.0909, x2 ~ -0.0911
fprintf('Real solution 1: x1=%.8f, x2=%.8f\n', real_sols(1,1), real_sols(2,1));
assert(abs(real_sols(1,1) - 0.0909) < 0.01, ...
    'Real solution 1: x1 expected ~0.091, got %.6f', real_sols(1,1));
assert(abs(real_sols(2,1) - (-0.0911)) < 0.01, ...
    'Real solution 1: x2 expected ~-0.091, got %.6f', real_sols(2,1));

% Solution 2 (large): x1 ~ 2342.3, x2 ~ -0.7883
fprintf('Real solution 2: x1=%.8f, x2=%.8f\n', real_sols(1,2), real_sols(2,2));
assert(abs(real_sols(1,2) - 2342.3) < 1.0, ...
    'Real solution 2: x1 expected ~2342.3, got %.6f', real_sols(1,2));
assert(abs(real_sols(2,2) - (-0.7883)) < 0.01, ...
    'Real solution 2: x2 expected ~-0.788, got %.6f', real_sols(2,2));

% Inputs which are not doubles: x1^2 = 1, x2^2 = 4
coef = [1, -1; 1, -4];
kdeg = zeros(2, 2, 2);
kdeg(1,1,1) = 2;
kdeg(2,2,1) = 2;
ref = polsys1h([2; 2], coef, kdeg);
for class_name = {'int32', 'single'}
    sol = polsys1h(cast([2; 2], class_name{1}), cast(coef, class_name{1}), cast(kdeg, class_name{1}), ...
        'sspar', zeros(8, 1, class_name{1}));
    assert(max(abs(sol(:) - ref(:))) < 1e-10, ...
        'Wrong solution with inputs of class %s', class_name{1});
end

% Subset of the paths: same results for the tracked paths, NaN for the others, no warning
[ref, ref_info] = polsys1h([2; 2], coef, kdeg);
lastwarn('');
[sol, info] = polsys1h([2; 2], coef, kdeg, 'paths', [1, 3]);
assert(isempty(lastwarn), 'Unexpected warning with a subset of the paths');
assert(isequal(info.iflg2(:)', [1, 0, 1, 0]), 'Wrong flags with a subset of the paths');
assert(max(abs(sol(:, [1, 3]) - ref(:, [1, 3])), [], 'all') < 1e-10, ...
    'Wrong solution with a subset of the paths');
assert(isequal(info.nfe([1, 3]), ref_info.nfe([1, 3])), 'Wrong NFE with a subset of the paths');
assert(all(isnan(sol(:, [2, 4])), 'all') && all(isnan(info.z(:, [2, 4])), 'all') && ...
    all(isnan([info.lambda([2, 4]); info.nfe([2, 4]); info.arclen([2, 4])])), ...
    'Expected NaN for the paths which are not tracked');

% Shape of the outputs with a single path: x1 + x2 = 3, x1 - x2 = -1
kdeg = zeros(2, 2, 3);
kdeg(:,1,1) = 1;
kdeg(:,2,2) = 1;
[sol, info] = polsys1h([3; 3], [1, 1, -3; 1, -1, 1], kdeg);
assert(isequal(size(sol), [2, 1]) && isequal(size(info.z), [3, 1]), 'Wrong shape with a single path');
assert(norm(sol - [1; 2]) < 1e-10, 'Wrong solution with a single path');

% Shape of the outputs with a single unknown: x^2 = 4
[sol, info] = polsys1h(2, [1, -4], reshape([2, 0], [1, 1, 2]));
assert(isequal(size(sol), [1, 2]) && isequal(size(info.z), [2, 2]), 'Wrong shape with a single unknown');
assert(norm(sort(real(sol)) - [-2, 2]) < 1e-10, 'Wrong solution with a single unknown');

fprintf('\nPASS\n\n');
end
