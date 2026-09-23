function tests = test_smoke_reproduction
%TEST_SMOKE_REPRODUCTION Bounded checks through documented entry points.

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
resolvedRoot = setup_paths();
assert(strcmp(resolvedRoot, packageRoot));
testCase.TestData.PackageRoot = packageRoot;
end

function testPublicEntryPointsPlanExperimentsSafely(testCase)
packageRoot = setup_paths();
catalog = experiment_catalog();
plan = run_experiment("all", Execute=false);

verifyEqual(testCase, packageRoot, testCase.TestData.PackageRoot);
verifyEqual(testCase, height(catalog), 12);
verifyEqual(testCase, numel(unique(catalog.ID)), height(catalog));
verifyEqual(testCase, nnz(catalog.Dispatched), 8);
verifyEqual(testCase, numel(plan.experiment_ids), 8);
verifyFalse(testCase, plan.executed);
verifyFalse(testCase, isfolder(plan.output_root));
verifyError(testCase, @() run_experiment("unknown", Execute=false), ...
    'run_experiment:UnknownExperiment');
verifyError(testCase, @() run_experiment( ...
    ["lorenz96-recovery", "lorenz96-recovery"], Execute=false), ...
    'run_experiment:DuplicateExperiment');
verifyError(testCase, @() run_experiment( ...
    "scalar-proximal-selection", Profile="full", Execute=false), ...
    'run_experiment:FullOutputRequired');
end

function testSparsePathRecoversScaledCoefficients(testCase)
designMatrix = [1, 0; 0, 2; 1, 2; 2, -1];
truth = [1.5; 0];
response = designMatrix * truth;
method = struct('name', 'ArcTan', 'solver', 'PG', ...
    'penalty', 'ArcTan');

result = solve_sparse_path(designMatrix, response, method, ...
    [1e-4, 1e-3], max_iter=300, rel_tol=1e-10, ...
    step_safety=0.95, debias=true, zero_tolerance=1e-8);

verifySize(testCase, result.xi, size(truth));
verifyTrue(testCase, all(isfinite(result.xi)));
verifyLessThan(testCase, norm(result.xi - truth), 1e-6);
end

function testQuickLorenzRecoveryReturnsReplicateMetrics(testCase)
config = lorenz96_benchmark_config("quick");
config.noise_levels = 0;
config.row_counts = 20;
config.condition_mask = true;
config.num_trials = 2;
config.trial_seeds = [901, 902];
config.time_grid = 0:0.02:1;
config.weak_num_centers = 40;
config.method_names = ["L1", "ArcTan"];
config.pg_parameter_grid = 0.01;
config.max_iter = 60;

result = run_lorenz96_unified_benchmark(config, WriteArtifacts=false);

verifySize(testCase, result.raw.f1, [1, 1, 2, 2]);
verifySize(testCase, result.raw.coefficient_error, [1, 1, 2, 2]);
verifyTrue(testCase, all(isfinite(result.raw.f1(:))));
verifyEqual(testCase, result.summary.f1.n, 2);
verifyEqual(testCase, result.config.trial_seeds, [901, 902]);
verifyEqual(testCase, height(result.path_point_summary), 2);
verifyTrue(testCase, all(startsWith(result.path_point_summary.Method, ...
    "WF-PG-")));
end

function testQuickSolverComparisonPreservesTheoryScope(testCase)
config = lorenz96_benchmark_config("quick");
config.time_grid = 0:0.02:2;
config.weak_num_centers = 80;
config.row_counts = 40;
config.pg_parameter_grid = [1e-3, 1e-2];
config.bridge_max_iter = 120;

result = run_solver_bridge(config, WriteArtifacts=false);

verifyTrue(testCase, result.certified.objective_monotone);
verifyTrue(testCase, all(isfinite(result.certified.objective_history)));
verifyEqual(testCase, result.certified.parameter, ...
    result.adaptive_bb.parameter);
verifyEqual(testCase, result.theory_applies_to, ...
    "certified_fixed_step_only");
end

function testDuffingSeparatrixDistanceUsesOppositeLabels(testCase)
xGrid = [-1, 0, 1];
vGrid = [-1, 0, 1];
labels = repmat([-1, -1, 1], 3, 1);
states = [0.5, -1; 0, 0];

[distance, boundary] = separatrix_distance_from_grid( ...
    xGrid, vGrid, labels, states);

verifyEqual(testCase, distance, [0, 1.5], 'AbsTol', 1e-12);
verifyTrue(testCase, any(all(abs(boundary-[0.5,0]) < 1e-12, 2)));
end
