function tests = test_experiment_contracts
%TEST_EXPERIMENT_CONTRACTS Check specifications tied to reported results.

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
resolvedRoot = setup_paths();
assert(strcmp(resolvedRoot, packageRoot));
testCase.TestData.PackageRoot = packageRoot;
end

function testFullConfigurationUsesIndependentReplicates(testCase)
config = lorenz96_benchmark_config("full");

verifyGreaterThanOrEqual(testCase, config.num_trials, 10);
verifyEqual(testCase, numel(config.trial_seeds), config.num_trials);
verifyEqual(testCase, numel(unique(config.trial_seeds)), config.num_trials);
verifyTrue(testCase, config.strict_validation);
verifyEqual(testCase, config.max_iter, 100000);
verifyEqual(testCase, config.relative_tolerance, 1e-6, 'AbsTol', eps);
verifyEqual(testCase, nnz(config.condition_mask), ...
    numel(config.noise_levels) + numel(config.row_counts) - 1);
end

function testRecoveryStepFactorsAreExplicit(testCase)
lorenz = lorenz96_benchmark_config("full");
pde = pde_repeated_benchmark_config("full");
duffing = duffing_mechanics_benchmark_config("full");

verifyEqual(testCase, lorenz.step_safety, 0.95, 'AbsTol', eps);
verifyEqual(testCase, pde.step_safety, 0.99, 'AbsTol', eps);
verifyEqual(testCase, duffing.step_safety, 0.99, 'AbsTol', eps);
verifyEqual(testCase, [lorenz.relative_tolerance, ...
    pde.relative_tolerance, duffing.relative_tolerance], ...
    1e-6*ones(1, 3), 'AbsTol', eps);
end

function testMethodLabelsExposeRepresentationAndSolver(testCase)
config = lorenz96_benchmark_config("full");
labels = benchmark_method_display_names(config.method_names);

verifyEqual(testCase, labels, ["FD-STLS", "WF-STLS", ...
    "WF-SR3-L0", "WF-PG-L1", "WF-PG-L1/2", ...
    "WF-PG-Log", "WF-PG-Rat", "WF-PG-ArcTan", ...
    "WF-PG-S-ArcTan"]);
verifyEqual(testCase, numel(unique(labels)), numel(labels));
end

function testPairedRowSelectionIsSeededAndUnique(testCase)
first = paired_row_indices(500, 80, 1234);
second = paired_row_indices(500, 80, 1234);
other = paired_row_indices(500, 80, 1235);

verifyEqual(testCase, first, second);
verifyEqual(testCase, numel(unique(first)), 80);
verifyTrue(testCase, all(first >= 1 & first <= 500));
verifyNotEqual(testCase, first, other);
end

function testReferenceResultsPreserveStoppingOutcomes(testCase)
root = fullfile(testCase.TestData.PackageRoot, 'reference_results', ...
    'lorenz96_overcomplete');
artifact = load(fullfile(root, 'benchmark_result.mat'));
summary = readtable(fullfile(root, 'convergence_summary.csv'), ...
    TextType='string');

verifyEqual(testCase, artifact.config.max_iter, 100000);
arcRow = summary.LibraryDegree == 4 & ...
    summary.Method == "WF-PG-ArcTan";
l1Row = summary.LibraryDegree == 4 & ...
    summary.Method == "WF-PG-L1";
sr3Row = summary.LibraryDegree == 4 & ...
    summary.Method == "WF-SR3-L0";
verifyEqual(testCase, summary.ConvergedStateEquations(arcRow), 60);
verifyEqual(testCase, summary.ConvergedStateEquations(l1Row), 59);
verifyEqual(testCase, summary.ConvergedStateEquations(sr3Row), 14);
verifyEqual(testCase, summary.ModelsAllStatesConverged(arcRow), 10);
end

function testLorenzRecoveryReferenceUsesHighCapTerminationEvidence(testCase)
root = fullfile(testCase.TestData.PackageRoot, 'reference_results', ...
    'lorenz96_recovery');
artifact = load(fullfile(root, 'replicate_metrics.mat'));

verifyEqual(testCase, artifact.config.max_iter, 100000);
verifyEqual(testCase, artifact.config.relative_tolerance, 1e-6, ...
    'AbsTol', eps);
active = repmat(artifact.config.condition_mask, 1, 1, ...
    artifact.config.num_trials, artifact.config.state_dimension);
for methodIndex = 4:9
    selected = squeeze(artifact.raw.converged(:, :, methodIndex, :, :));
    verifyTrue(testCase, all(selected(active)));
end
pgIterations = artifact.raw.selected_iterations(:, :, 4:9, :, :);
pgBounds = artifact.raw.selected_stationarity_bound(:, :, 4:9, :, :);
verifyEqual(testCase, max(pgIterations, [], 'all'), 79176);
verifyLessThanOrEqual(testCase, max(pgBounds, [], 'all'), 3.47e-5);
verifyEqual(testCase, artifact.config.step_safety, 0.95, 'AbsTol', eps);
verifyTrue(testCase, isfield(artifact.config, 'penalty_summary_methods'));
verifyTrue(testCase, isfield(artifact.config, 'strict_validation'));
end

function testPublicPdeAndDuffingResultsRecordStepFactor(testCase)
root = testCase.TestData.PackageRoot;
pde = load(fullfile(root, 'reference_results', 'pde_recovery', ...
    'replicate_metrics.mat'), 'config');
duffing = load(fullfile(root, 'reference_results', 'duffing_mechanics', ...
    'benchmark_result.mat'), 'config');

verifyEqual(testCase, pde.config.step_safety, 0.99, 'AbsTol', eps);
verifyEqual(testCase, duffing.config.step_safety, 0.99, 'AbsTol', eps);
verifyTrue(testCase, pde.config.strict_validation);
verifyTrue(testCase, duffing.config.strict_validation);
end

function testDynamicsMetricsAreExactForIdenticalTrajectories(testCase)
time = (0:0.5:2).';
truth = [sin(time), cos(time), 1 + time];
metrics = lorenz96_dynamics_metrics(time, truth, truth, ...
    Thresholds=[0.1, 0.3, 0.5], StatisticsStartTime=0, ...
    PdfEdges=linspace(-1, 3, 17));

verifyTrue(testCase, metrics.integration_success);
verifyEqual(testCase, metrics.relative_state_error, zeros(size(time)), ...
    'AbsTol', 1e-12);
verifyEqual(testCase, metrics.prediction_horizon, 2 * ones(1, 3), ...
    'AbsTol', 1e-12);
verifyEqual(testCase, metrics.mean_absolute_error, 0, 'AbsTol', 1e-12);
verifyEqual(testCase, metrics.mean_energy_relative_error, 0, ...
    'AbsTol', 1e-12);
verifyEqual(testCase, metrics.pdf_l1_distance, 0, 'AbsTol', 1e-12);
end

function testDuffingBasinRefinementPreservesReplicateOutcomes(testCase)
config = duffing_mechanics_benchmark_config("quick");
config.basin_x_grid = linspace(-1.8, 1.8, 7);
config.basin_v_grid = linspace(-2.2, 2.2, 9);
[~, charset] = getLibrary(zeros(1, 2), config.polynomial_degree);
xi = zeros(numel(charset), 2);
xi(strcmp(charset, 'x2'), 1) = 1;
xi(strcmp(charset, 'x1'), 2) = 1;
xi(strcmp(charset, 'x2'), 2) = -config.damping;
xi(strcmp(charset, 'x1x1x1'), 2) = -1;
[x0, v0] = ndgrid(config.basin_x_grid, config.basin_v_grid);
coarse = duffing_double_well_metrics(config, xi, charset, ...
    [x0(:).'; v0(:).']);
ensembleExact = [-1, 1; -1, 1];
ensembleIdentified = [-1, 1; 1, 1];
result = struct('config', config, ...
    'representative', struct('xi', xi, 'charset', {charset}), ...
    'double_well', struct('representative', coarse, ...
    'basin_initial_states', [x0(:).'; v0(:).'], ...
    'exact_terminal_well', ensembleExact, ...
    'identified_terminal_well', ensembleIdentified));

refined = refine_duffing_basin_result(result, XCount=21, VCount=25);

verifyEqual(testCase, numel(refined.config.basin_x_grid), 21);
verifyEqual(testCase, numel(refined.config.basin_v_grid), 25);
verifySize(testCase, refined.double_well.basin_initial_states, [2, 21*25]);
verifyEqual(testCase, refined.double_well.exact_terminal_well, ensembleExact);
verifyEqual(testCase, refined.double_well.identified_terminal_well, ...
    ensembleIdentified);
verifyEqual(testCase, refined.basin_refinement.source_grid_size, [7, 9]);
verifyEqual(testCase, refined.basin_refinement.refined_grid_size, [21, 25]);
verifyTrue(testCase, refined.basin_refinement.replicate_outcomes_reused);
end
