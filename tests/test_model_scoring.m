function tests = test_model_scoring
%TEST_MODEL_SCORING Check physical coefficients, refitting and residual scores.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
setup_paths();
testCase.TestData.Method = struct('solver','PG','penalty','L1');
end

function testFiniteEmptySupportUsesZeroModelAndFirstTie(testCase)
actual = solve_sparse_path(1,0.005,testCase.TestData.Method,[0.1,0.9], ...
    zero_tolerance=0.01,max_iter=100,rel_tol=1e-12);
expected = log(0.005^2+eps);
verifyEqual(testCase,actual.models,[0,0]);
verifyEqual(testCase,actual.bic,repmat(expected,2,1),'AbsTol',1e-12);
verifyEqual(testCase,actual.selected_index,1);
end

function testThresholdBoundaryAndMixedPath(testCase)
boundary = solve_sparse_path(1,1,struct('solver','STLS','penalty',''),1, ...
    zero_tolerance=1);
verifyEqual(testCase,boundary.xi,0);
verifyEqual(testCase,boundary.bic,log(1+eps),'AbsTol',1e-12);
mixed = solve_sparse_path(1,1,testCase.TestData.Method,[0.9,0.1], ...
    zero_tolerance=0.25,max_iter=100,rel_tol=1e-12);
verifyEqual(testCase,mixed.models,[0,1]);
verifyEqual(testCase,mixed.selected_index,2);
end

function testNonemptySupportRecoversLeastSquaresCoefficients(testCase)
A = [1,0;0,2;1,1;2,-1];
truth = [2;-0.5];
actual = solve_sparse_path(A,A*truth,testCase.TestData.Method,[0.001,0.02,0.1], ...
    zero_tolerance=1e-8,max_iter=500,rel_tol=1e-12);
verifyEqual(testCase,actual.models,repmat(truth,1,3),'AbsTol',1e-12);
verifyEqual(testCase,actual.bic,repmat(4*log(eps)+2*log(4),3,1), ...
    'AbsTol',1e-10);
end

function testDisabledRefitRetainsShrinkage(testCase)
parameters = [0.1,0.9];
actual = solve_sparse_path(1,0.005,testCase.TestData.Method,parameters, ...
    debias=false,zero_tolerance=0.01,max_iter=100,rel_tol=1e-12);
% For this normalized scalar problem, soft thresholding gives 1-lambda.
expected = 0.005*(1-parameters);
verifyEqual(testCase,actual.models,expected,'AbsTol',1e-12);
verifyEqual(testCase,actual.bic,log((expected(:)-0.005).^2+eps), ...
    'AbsTol',1e-10);
end

function testPhysicalScalingSignAndZeroObservations(testCase)
A = [1,0;0,2;1,1;2,-1];
negative = solve_sparse_path([1;2;-1],-0.005*[1;2;-1], ...
    testCase.TestData.Method,0.1,zero_tolerance=0.01,max_iter=100,rel_tol=1e-12);
zero = solve_sparse_path(A,zeros(4,1),testCase.TestData.Method,0.1, ...
    zero_tolerance=0.01,max_iter=100,rel_tol=1e-12);
verifyEqual(testCase,negative.models,0);
verifyEqual(testCase,zero.models,zeros(2,1));
verifyEqual(testCase,negative.bic, ...
    3*log(sum((0.005*[1;2;-1]).^2)/3+eps),'AbsTol',1e-12);
verifyEqual(testCase,zero.bic,4*log(eps),'AbsTol',1e-12);
end

function testNonfiniteCandidateRemainsVisible(testCase)
actual = solve_sparse_path(0,NaN,testCase.TestData.Method,0.1);
verifyFalse(testCase,all(isfinite(actual.models),'all'));
verifyFalse(testCase,all(isfinite(actual.bic),'all'));
end
