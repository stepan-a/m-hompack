function test_all()
%TEST_ALL  Run all HOMPACK90 MEX interface tests.

fprintf('Running all HOMPACK90 MEX tests...\n');

test_fixpnf;
test_fixpqf;
test_fixpdf;
test_polsys1h;
test_sparse;
test_callbacks;

fprintf('=== ALL TESTS PASSED ===\n');
end
