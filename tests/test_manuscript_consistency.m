function tests = test_manuscript_consistency
%TEST_MANUSCRIPT_CONSISTENCY Check manuscript-linked numerical consistency.

tests = functiontests(localfunctions);
end

function setupOnce(~)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
setup_paths();
end

function testScreenedAndCompleteMapsAgreeInGuaranteedConvexRegime(testCase)
values = reshape(linspace(-4, 4, 161), [], 1);
penalties = {'Log', 'Rat', 'ArcTan', 'S-ArcTan'};
etas = [0.01, 0.25, 0.5, 1];

for penaltyIndex = 1:numel(penalties)
    for eta = etas
        complete = prox_nonconvex_global(values, eta, penalties{penaltyIndex});
        screened = prox_nonconvex_screened_diagnostic( ...
            values, eta, penalties{penaltyIndex});
        verifyEqual(testCase, screened, complete, 'AbsTol', 2e-10, ...
            sprintf('%s maps disagree at eta=%g.', ...
            penalties{penaltyIndex}, eta));
    end
end
end

function testOutsideConvexityGuaranteeContainsDocumentedCounterexample(testCase)
complete = prox_nonconvex_global(2, 2, 'Log');
screened = prox_nonconvex_screened_diagnostic(2, 2, 'Log');

verifyEqual(testCase, complete, 1, 'AbsTol', 1e-12);
verifyEqual(testCase, screened, 0, 'AbsTol', 1e-12);
end

function testScalarAnalysisSeparatesGuaranteedAndOutsideRegimes(testCase)
analysis = scalar_prox_candidate_analysis( ...
    Penalties=["Log", "Rat", "ArcTan", "S-ArcTan"], ...
    EtaGrid=[0.5, 1, 2], RhoGrid=linspace(0, 3, 31), ...
    WriteArtifacts=false);

verifyEqual(testCase, analysis.summary.ConvexRegimeDisagreementCount, ...
    zeros(4, 1));
verifyEqual(testCase, analysis.summary.ConvexRegimeMaximumNormalizedGap, ...
    zeros(4, 1), 'AbsTol', 1e-12);
verifyTrue(testCase, any(analysis.summary.OutsideRegimeDisagreementCount > 0));

fig = scalar_prox_ambiguity_figure(analysis);
testCase.addTeardown(@() close(fig));
verifyNumElements(testCase, findall(fig, 'Tag', 'convexity-boundary'), 4);
verifyEmpty(testCase, findall(fig, 'Tag', 'lorenz-eta-upper'));
end

function testHalfPenaltyUsesOnlyPositiveSubstitutionRoots(testCase)
values = reshape(linspace(-8, 8, 161), [], 1);
etas = [1e-4, 0.03, 0.4, 1, 3, 10];

for eta = etas
    actual = prox_nonconvex_global(values, eta, 'L1/2');
    expected = arrayfun(@(value) halfPenaltyReference(value, eta), values);
    verifyEqual(testCase, actual, expected, 'AbsTol', 3e-10, ...
        sprintf('Half-penalty prox differs at eta=%g.', eta));
end
end

function testFixedStepSolverReportsVerifiableTerminationMetadata(testCase)
A = [1, 0.2, 0; 0.1, 1, 0.3; 0, 0.2, 1; 1, -0.3, 0.2];
b = [1; -0.5; 0.25; 0.8];
[~, info] = PG_Nonconvex_Certified(A, b, 0.03, 'ArcTan', ...
    max_iter=500, rel_tol=1e-10, step_safety=0.95, ...
    store_history=false);

verifyTrue(testCase, isfinite(info.final_objective));
verifyTrue(testCase, isfinite(info.last_relative_change));
verifyTrue(testCase, isfinite(info.last_step_norm));
verifyEqual(testCase, info.stationarity_bound, ...
    (info.L + 1/info.step) * info.last_step_norm, ...
    'AbsTol', 10*eps(max(1, info.stationarity_bound)));
verifyEqual(testCase, info.last_relative_change <= 1e-10, ...
    info.converged);
end

function testScreenedSolverDoesNotClaimStationarityCertificate(testCase)
A = eye(2);
b = [2; -2];
[~, info] = PG_Nonconvex_ScreenedDiagnostic(A, b, 2, 'Log', ...
    max_iter=5, rel_tol=1e-10, step_safety=0.95, store_history=true);

verifyFalse(testCase, info.stationarity_certificate_available);
verifyFalse(testCase, isfield(info, 'stationarity_bound'));
verifyTrue(testCase, isfinite(info.final_objective));
end

function testSparsePathExposesSelectedTerminationEvidence(testCase)
A = [1, 0; 0, 2; 1, 2; 2, -1];
b = A*[1.5; 0];
method = struct('name', 'ArcTan', 'solver', 'PG', 'penalty', 'ArcTan');
path = solve_sparse_path(A, b, method, [1e-4, 1e-3], ...
    max_iter=300, rel_tol=1e-10, step_safety=0.95, ...
    debias=true, zero_tolerance=1e-8);

verifySize(testCase, path.iterations, [2, 1]);
verifySize(testCase, path.last_relative_change, [2, 1]);
verifySize(testCase, path.stationarity_bound, [2, 1]);
verifySize(testCase, path.final_objective, [2, 1]);
verifyTrue(testCase, all(isfinite(path.last_relative_change)));
verifyTrue(testCase, all(isfinite(path.stationarity_bound)));
end

function testStoredPathCanBeRefitAtAlternativeSupportTolerances(testCase)
A = [1, 0.1, 0; 0.2, 1, 0.3; 0, 0.4, 1; 1, -0.2, 0.5; ...
    0.5, 1, -0.1];
b = A*[1.2; 0; -0.35];
method = struct('name', 'ArcTan', 'solver', 'PG', 'penalty', 'ArcTan');
grid = [1e-4, 1e-3, 1e-2];
rawPath = solve_sparse_path(A, b, method, grid, max_iter=1000, ...
    rel_tol=1e-10, step_safety=0.95, debias=false, ...
    zero_tolerance=0);

for tolerance = [1e-3, 1e-2]
    direct = solve_sparse_path(A, b, method, grid, max_iter=1000, ...
        rel_tol=1e-10, step_safety=0.95, debias=true, ...
        zero_tolerance=tolerance);
    [estimate, bic, selectedIndex, models] = ...
        refit_sparse_path_by_tolerance(A, b, rawPath.models, tolerance);
    verifyEqual(testCase, estimate, direct.xi, 'AbsTol', 1e-12);
    verifyEqual(testCase, bic, direct.bic, 'AbsTol', 1e-10);
    verifyEqual(testCase, selectedIndex, direct.selected_index);
    verifyEqual(testCase, models, direct.models, 'AbsTol', 1e-12);
end
end

function testUnifiedBenchmarkRetainsEveryRegularizationPathPoint(testCase)
config = lorenz96_benchmark_config("quick");
config.noise_levels = 0.10;
config.row_counts = 40;
config.condition_mask = true;
config.method_names = "L1";
config.method_display_names = benchmark_method_display_names(config.method_names);
config.num_trials = 2;
config.trial_seeds = [81001, 81002];
config.max_iter = 1200;
result = run_lorenz96_unified_benchmark(config, WriteArtifacts=false);

expectedPathPoints = config.num_trials * config.state_dimension * ...
    numel(config.pg_parameter_grid);
verifyEqual(testCase, nnz(result.raw.path_active), expectedPathPoints);
verifyEqual(testCase, nnz(isfinite(result.raw.path_parameter)), ...
    expectedPathPoints);
verifyEqual(testCase, nnz(isfinite(result.raw.path_bic)), expectedPathPoints);
verifyEqual(testCase, nnz(isfinite(result.raw.selected_path_index)), ...
    config.num_trials * config.state_dimension);
verifyEqual(testCase, nnz( ...
    result.raw.converged_only_selection_available), ...
    config.num_trials * config.state_dimension);
end

function testStoredMainPathAndSensitivitySummariesMatchManuscript(testCase)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
recoveryRoot = fullfile(packageRoot, 'reference_results', ...
    'lorenz96_recovery');
sensitivityRoot = fullfile(packageRoot, 'reference_results', ...
    'lorenz96_sensitivity');

pathSummary = readtable(fullfile(recoveryRoot, ...
    'path_point_summary.csv'), TextType='string');
verifyEqual(testCase, sum(pathSummary.PathPointCount), 14400);
verifyEqual(testCase, pathSummary.StoppingCriterionMetCount, ...
    pathSummary.PathPointCount);
verifyEqual(testCase, pathSummary.IterationLimitCount, zeros(6,1));
verifyEqual(testCase, pathSummary.ConvergedOnlySupportChangeCount, ...
    zeros(6,1));
verifyTrue(testCase, all(startsWith(pathSummary.Method, "WF-PG-")));

gridContrasts = readtable(fullfile(sensitivityRoot, ...
    'parameter_grid_contrasts.csv'));
highNoise = abs(gridContrasts.noiseFraction-0.40) < 1e-12;
verifyEqual(testCase, nnz(highNoise), 1);
verifyGreaterThan(testCase, ...
    gridContrasts.f1ArcTanMinusL1(highNoise) - ...
    gridContrasts.f1ContrastCI95(highNoise), 0);

supportContrasts = readtable(fullfile(sensitivityRoot, ...
    'support_tolerance_contrasts.csv'));
verifyEqual(testCase, supportContrasts.SupportTolerance, ...
    [1e-3; 5e-3; 1e-2; 2e-2], 'AbsTol', 1e-14);
verifyGreaterThan(testCase, supportContrasts.F1ArcTanMinusL1 - ...
    supportContrasts.F1ContrastCI95, zeros(4,1));
verifyGreaterThan(testCase, supportContrasts.FalsePositiveReduction - ...
    supportContrasts.FalsePositiveReductionCI95, zeros(4,1));

runtime = readtable(fullfile(sensitivityRoot, 'runtime_summary.csv'), ...
    TextType='string');
verifyEqual(testCase, height(runtime), 9);
verifyEqual(testCase, runtime.allPathCriterionMetFraction(4:9), ...
    ones(6,1));
end

function y = halfPenaltyReference(value, eta)
radius = abs(value);
substitutionRoots = roots([1, 0, -radius, eta/2]);
substitutionRoots = real(substitutionRoots( ...
    abs(imag(substitutionRoots)) <= 1e-10 & ...
    real(substitutionRoots) > 1e-10));
candidates = [0; substitutionRoots(:).^2];
objectives = 0.5*(candidates-radius).^2 + eta*sqrt(candidates);
minimum = min(objectives);
tied = abs(objectives-minimum) <= 1e-12*(1+abs(minimum));
y = sign(value)*min(candidates(tied));
end
