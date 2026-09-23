function result = run_lorenz96_sensitivity_studies(options)
%RUN_LORENZ96_SENSITIVITY_STUDIES Reproduce supplementary sensitivity tables.

arguments
    options.MainResult (1,1) string = ""
    options.WriteArtifacts (1,1) logical = false
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

packageRoot = fileparts(fileparts(mfilename('fullpath')));
if strlength(options.MainResult) == 0
    options.MainResult = fullfile(packageRoot, 'reference_results', ...
        'lorenz96_recovery', 'replicate_metrics.mat');
end
loaded = load(options.MainResult, 'config', 'raw');
main = struct('config', loaded.config, 'raw', loaded.raw);

result = struct();
result.main_result = options.MainResult;
result.endpoint_summary = endpoint_summary(main);
[result.grid_result, result.grid_summary, result.grid_contrasts] = ...
    grid_sensitivity(main.config);
[result.support_results, result.support_summary, ...
    result.support_contrasts] = support_tolerance_sensitivity();
result.runtime_summary = runtime_summary(main);
result.artifacts = struct();
if options.WriteArtifacts
    result.artifacts = write_artifacts(result, options.OutputRoot, ...
        options.Overwrite);
end
end

function output = endpoint_summary(main)
pgMethods = ["L1", "L1/2", "Log", "Rat", "ArcTan", "S-ArcTan"];
methods = string(main.config.method_names);
grid = main.config.pg_parameter_grid(:);
nMethods = numel(pgMethods);
stateEquationCount = zeros(nMethods, 1);
minimumGridSelectionCount = zeros(nMethods, 1);
maximumGridSelectionCount = zeros(nMethods, 1);
interiorSelectionCount = zeros(nMethods, 1);
for methodIndex = 1:nMethods
    sourceIndex = find(methods == pgMethods(methodIndex), 1);
    values = squeeze(main.raw.selected_parameter(:, :, sourceIndex, :, :));
    values = values(isfinite(values));
    tolerance = 1e-12 * (1 + abs(values));
    atMinimum = abs(values-grid(1)) <= tolerance;
    atMaximum = abs(values-grid(end)) <= tolerance;
    stateEquationCount(methodIndex) = numel(values);
    minimumGridSelectionCount(methodIndex) = nnz(atMinimum);
    maximumGridSelectionCount(methodIndex) = nnz(atMaximum);
    interiorSelectionCount(methodIndex) = nnz(~atMinimum & ~atMaximum);
end
output = table(benchmark_method_display_names(pgMethods(:)), ...
    stateEquationCount, minimumGridSelectionCount, ...
    maximumGridSelectionCount, interiorSelectionCount, ...
    'VariableNames', {'Method', 'StateEquationCount', ...
    'MinimumGridSelectionCount', 'MaximumGridSelectionCount', ...
    'InteriorSelectionCount'});
end

function [study, summary, contrasts] = grid_sensitivity(baseConfig)
config = baseConfig;
config.profile = "parameter-grid-sensitivity";
config.method_names = ["L1", "ArcTan"];
config.method_display_names = benchmark_method_display_names( ...
    config.method_names);
config.pg_parameter_grid = 10.^[-5, -4.5, -4, -3.625, -3.25, ...
    -2.875, -2.5, -2.125, -1.75, -1.375, -1, -0.5, 0];
config.condition_mask(:) = false;
[~, zeroNoise] = min(abs(config.noise_levels));
[~, highNoise] = max(config.noise_levels);
[~, maximumRows] = max(config.row_counts);
config.condition_mask([zeroNoise, highNoise], maximumRows) = true;
study = run_lorenz96_unified_benchmark(config, WriteArtifacts=false);

conditions = [zeroNoise, maximumRows; highNoise, maximumRows];
nRows = size(conditions, 1) * numel(config.method_names);
noiseFraction = zeros(nRows, 1);
weakRows = zeros(nRows, 1);
method = strings(nRows, 1);
f1Mean = zeros(nRows, 1);
f1CI95 = zeros(nRows, 1);
coefficientErrorMean = zeros(nRows, 1);
coefficientErrorCI95 = zeros(nRows, 1);
exactSupportFraction = zeros(nRows, 1);
minimumGridSelectionCount = zeros(nRows, 1);
maximumGridSelectionCount = zeros(nRows, 1);
stateEquationCount = zeros(nRows, 1);
row = 0;
for conditionIndex = 1:size(conditions, 1)
    ni = conditions(conditionIndex, 1);
    ri = conditions(conditionIndex, 2);
    for methodIndex = 1:numel(config.method_names)
        row = row + 1;
        f1Values = squeeze(study.raw.f1(ni, ri, methodIndex, :));
        errorValues = squeeze(study.raw.coefficient_error( ...
            ni, ri, methodIndex, :));
        exactValues = squeeze(study.raw.exact_support( ...
            ni, ri, methodIndex, :));
        parameters = squeeze(study.raw.selected_parameter( ...
            ni, ri, methodIndex, :, :));
        noiseFraction(row) = config.noise_levels(ni);
        weakRows(row) = config.row_counts(ri);
        method(row) = config.method_display_names(methodIndex);
        [f1Mean(row), f1CI95(row)] = mean_interval(f1Values);
        [coefficientErrorMean(row), coefficientErrorCI95(row)] = ...
            mean_interval(errorValues);
        exactSupportFraction(row) = mean(exactValues);
        minimumGridSelectionCount(row) = nnz(abs(parameters- ...
            config.pg_parameter_grid(1)) <= 1e-12*(1+abs(parameters)));
        maximumGridSelectionCount(row) = nnz(abs(parameters- ...
            config.pg_parameter_grid(end)) <= 1e-12*(1+abs(parameters)));
        stateEquationCount(row) = numel(parameters);
    end
end
summary = table(noiseFraction, weakRows, method, f1Mean, f1CI95, ...
    coefficientErrorMean, coefficientErrorCI95, exactSupportFraction, ...
    stateEquationCount, minimumGridSelectionCount, ...
    maximumGridSelectionCount);

nConditions = size(conditions, 1);
noiseFraction = zeros(nConditions, 1);
f1ArcTanMinusL1 = zeros(nConditions, 1);
f1ContrastCI95 = zeros(nConditions, 1);
coefficientErrorReduction = zeros(nConditions, 1);
coefficientErrorReductionCI95 = zeros(nConditions, 1);
for conditionIndex = 1:nConditions
    ni = conditions(conditionIndex, 1);
    ri = conditions(conditionIndex, 2);
    f1Difference = squeeze(study.raw.f1(ni, ri, 2, :) - ...
        study.raw.f1(ni, ri, 1, :));
    errorReduction = squeeze(study.raw.coefficient_error(ni, ri, 1, :) - ...
        study.raw.coefficient_error(ni, ri, 2, :));
    noiseFraction(conditionIndex) = config.noise_levels(ni);
    [f1ArcTanMinusL1(conditionIndex), f1ContrastCI95(conditionIndex)] = ...
        mean_interval(f1Difference);
    [coefficientErrorReduction(conditionIndex), ...
        coefficientErrorReductionCI95(conditionIndex)] = ...
        mean_interval(errorReduction);
end
contrasts = table(noiseFraction, f1ArcTanMinusL1, f1ContrastCI95, ...
    coefficientErrorReduction, coefficientErrorReductionCI95);
end

function [study, summary, contrasts] = support_tolerance_sensitivity()
tolerances = [1e-3, 5e-3, 1e-2, 2e-2];
config = lorenz96_overcomplete_config("full");
config.profile = "support-tolerance-sensitivity";
config.method_names = ["L1", "ArcTan"];
config.method_display_names = benchmark_method_display_names( ...
    config.method_names);
config.library_degrees = 4;
nTolerances = numel(tolerances);
nMethods = numel(config.method_names);
nTrials = config.num_trials;
f1 = zeros(nTolerances, nMethods, nTrials);
falsePositives = zeros(nTolerances, nMethods, nTrials);
selectedConverged = false(nTolerances, nMethods, nTrials, ...
    config.state_dimension);

[~, charset] = getLibrary(zeros(10, config.state_dimension), 4);
xiTrue = lorenz96_true_coefficients( ...
    charset, config.state_dimension, config.forcing);
wrapped = @(index) mod(index-1, config.state_dimension)+1;
rhs = @(~, state) arrayfun(@(index) ...
    (state(wrapped(index+1))-state(wrapped(index-2))) * ...
    state(wrapped(index-1))-state(index)+config.forcing, ...
    (1:config.state_dimension)');

for trial = 1:nTrials
    trialSeed = config.trial_seeds(trial);
    fprintf('[support-tolerance-sensitivity] replicate %d/%d\n', ...
        trial, nTrials);
    trajectoryStream = RandStream('mt19937ar', 'Seed', trialSeed);
    initialState = config.initial_state + config.initial_perturbation_std * ...
        randn(trajectoryStream, config.state_dimension, 1);
    [time, cleanState] = ode45(rhs, config.time_grid, initialState);
    noiseStream = RandStream('mt19937ar', 'Seed', trialSeed+1000);
    noisyState = cleanState + config.noise_fraction * std(cleanState(:)) * ...
        randn(noiseStream, size(cleanState));
    weakModel = SparseIdentification_IntegralForm(time, noisyState);
    weakOptions = struct('tau', config.weak_tau, ...
        'num_centers', config.weak_num_centers, ...
        'phi_power', config.weak_phi_power, ...
        'overlap_frac', config.weak_overlap_fraction);
    weakModel.getLibrary_WeakFormConv(4, weakOptions);
    selectedRows = paired_row_indices(size(weakModel.A, 1), ...
        config.row_count, trialSeed+100000);
    A = weakModel.A(selectedRows, :);
    B = weakModel.b(selectedRows, :);
    estimates = cell(nTolerances, nMethods);
    for toleranceIndex = 1:nTolerances
        for methodIndex = 1:nMethods
            estimates{toleranceIndex, methodIndex} = zeros(size(xiTrue));
        end
    end

    for methodIndex = 1:nMethods
        methodSpec = struct('name', char(config.method_names(methodIndex)), ...
            'solver', 'PG', ...
            'penalty', char(config.method_names(methodIndex)));
        for stateIndex = 1:config.state_dimension
            path = solve_sparse_path(A, B(:, stateIndex), methodSpec, ...
                config.pg_parameter_grid, max_iter=config.max_iter, ...
                rel_tol=config.relative_tolerance, ...
                step_safety=config.step_safety, debias=false, ...
                zero_tolerance=0);
            for toleranceIndex = 1:nTolerances
                [estimate, ~, selectedIndex] = ...
                    refit_sparse_path_by_tolerance( ...
                    A, B(:, stateIndex), path.models, ...
                    tolerances(toleranceIndex));
                estimates{toleranceIndex, methodIndex}(:, stateIndex) = ...
                    estimate;
                selectedConverged(toleranceIndex, methodIndex, trial, ...
                    stateIndex) = path.converged(selectedIndex);
            end
        end
    end
    for toleranceIndex = 1:nTolerances
        for methodIndex = 1:nMethods
            metrics = evaluate_sparse_model( ...
                estimates{toleranceIndex, methodIndex}, xiTrue, ...
                tolerances(toleranceIndex));
            f1(toleranceIndex, methodIndex, trial) = metrics.f1;
            falsePositives(toleranceIndex, methodIndex, trial) = metrics.fp;
        end
    end
end

study = struct('config', config, 'tolerances', tolerances, ...
    'f1', f1, 'false_positives', falsePositives, ...
    'selected_converged', selectedConverged);
nRows = nTolerances * nMethods;
supportTolerance = zeros(nRows, 1);
method = strings(nRows, 1);
f1Mean = zeros(nRows, 1);
f1CI95 = zeros(nRows, 1);
falsePositiveMean = zeros(nRows, 1);
falsePositiveCI95 = zeros(nRows, 1);
selectedStoppingCriterionMetCount = zeros(nRows, 1);
stateEquationCount = zeros(nRows, 1);
f1ArcTanMinusL1 = zeros(nTolerances, 1);
f1ContrastCI95 = zeros(nTolerances, 1);
falsePositiveReduction = zeros(nTolerances, 1);
falsePositiveReductionCI95 = zeros(nTolerances, 1);
row = 0;
for toleranceIndex = 1:nTolerances
    for methodIndex = 1:nMethods
        row = row + 1;
        f1Values = squeeze(f1(toleranceIndex, methodIndex, :));
        falsePositiveValues = squeeze( ...
            falsePositives(toleranceIndex, methodIndex, :));
        selectedMet = squeeze( ...
            selectedConverged(toleranceIndex, methodIndex, :, :));
        supportTolerance(row) = tolerances(toleranceIndex);
        method(row) = config.method_display_names(methodIndex);
        [f1Mean(row), f1CI95(row)] = mean_interval(f1Values);
        [falsePositiveMean(row), falsePositiveCI95(row)] = ...
            mean_interval(falsePositiveValues);
        selectedStoppingCriterionMetCount(row) = nnz(selectedMet);
        stateEquationCount(row) = numel(selectedMet);
    end
    f1Difference = squeeze(f1(toleranceIndex, 2, :) - ...
        f1(toleranceIndex, 1, :));
    falsePositiveDifference = squeeze( ...
        falsePositives(toleranceIndex, 1, :) - ...
        falsePositives(toleranceIndex, 2, :));
    [f1ArcTanMinusL1(toleranceIndex), f1ContrastCI95(toleranceIndex)] = ...
        mean_interval(f1Difference);
    [falsePositiveReduction(toleranceIndex), ...
        falsePositiveReductionCI95(toleranceIndex)] = ...
        mean_interval(falsePositiveDifference);
end
summary = table(supportTolerance, method, f1Mean, f1CI95, ...
    falsePositiveMean, falsePositiveCI95, ...
    selectedStoppingCriterionMetCount, stateEquationCount);
contrasts = table(tolerances(:), f1ArcTanMinusL1, f1ContrastCI95, ...
    falsePositiveReduction, falsePositiveReductionCI95, ...
    'VariableNames', {'SupportTolerance', 'F1ArcTanMinusL1', ...
    'F1ContrastCI95', 'FalsePositiveReduction', ...
    'FalsePositiveReductionCI95'});
end

function output = runtime_summary(main)
methods = string(main.config.method_names);
selectedMethods = find(methods ~= "Standard SINDy");
[~, noiseIndex] = min(abs(main.config.noise_levels-0.10));
[~, rowIndex] = max(main.config.row_counts);
method = ["Weak-form preprocessing"; ...
    benchmark_method_display_names(methods(selectedMethods).')];
n = numel(method);
medianSeconds = zeros(n, 1);
minimumSeconds = zeros(n, 1);
maximumSeconds = zeros(n, 1);
meanSeconds = zeros(n, 1);
medianSecondsPerStateEquation = nan(n, 1);
selectedCriterionMetFraction = nan(n, 1);
allPathCriterionMetFraction = nan(n, 1);
values = squeeze(main.raw.weak_preprocess_time(noiseIndex, :));
[medianSeconds(1), minimumSeconds(1), maximumSeconds(1), meanSeconds(1)] = ...
    runtime_values(values);
for index = 1:numel(selectedMethods)
    sourceIndex = selectedMethods(index);
    outputIndex = index + 1;
    values = squeeze(main.raw.solver_time( ...
        noiseIndex, rowIndex, sourceIndex, :));
    [medianSeconds(outputIndex), minimumSeconds(outputIndex), ...
        maximumSeconds(outputIndex), meanSeconds(outputIndex)] = ...
        runtime_values(values);
    medianSecondsPerStateEquation(outputIndex) = ...
        medianSeconds(outputIndex) / main.config.state_dimension;
    selected = squeeze(main.raw.converged( ...
        noiseIndex, rowIndex, sourceIndex, :, :));
    selectedCriterionMetFraction(outputIndex) = mean(selected(:));
    if isfield(main.raw, 'path_active')
        active = squeeze(main.raw.path_active( ...
            noiseIndex, rowIndex, sourceIndex, :, :, :));
        pathMet = squeeze(main.raw.path_converged( ...
            noiseIndex, rowIndex, sourceIndex, :, :, :));
        if nnz(active) > 0
            allPathCriterionMetFraction(outputIndex) = ...
                nnz(active & pathMet) / nnz(active);
        end
    end
end
output = table(method, medianSeconds, minimumSeconds, maximumSeconds, ...
    meanSeconds, medianSecondsPerStateEquation, ...
    selectedCriterionMetFraction, allPathCriterionMetFraction);
end

function [medianValue, minimumValue, maximumValue, meanValue] = ...
        runtime_values(values)
medianValue = median(values);
minimumValue = min(values);
maximumValue = max(values);
meanValue = mean(values);
end

function [meanValue, halfWidth] = mean_interval(values)
values = values(isfinite(values));
meanValue = mean(values);
halfWidth = tinv(0.975, numel(values)-1) * std(values) / sqrt(numel(values));
end

function artifacts = write_artifacts(result, outputRoot, overwrite)
if strlength(outputRoot) == 0
    error('run_lorenz96_sensitivity_studies:OutputRootRequired', ...
        'Select a new output directory when WriteArtifacts is true.');
end
if ~isfolder(outputRoot), mkdir(outputRoot); end
paths = struct( ...
    'EndpointSummaryCsv', fullfile(outputRoot, 'parameter_endpoint_summary.csv'), ...
    'GridSummaryCsv', fullfile(outputRoot, 'parameter_grid_summary.csv'), ...
    'GridContrastsCsv', fullfile(outputRoot, 'parameter_grid_contrasts.csv'), ...
    'SupportSummaryCsv', fullfile(outputRoot, 'support_tolerance_summary.csv'), ...
    'SupportContrastsCsv', fullfile(outputRoot, 'support_tolerance_contrasts.csv'), ...
    'RuntimeSummaryCsv', fullfile(outputRoot, 'runtime_summary.csv'));
targets = struct2cell(paths);
if ~overwrite && any(cellfun(@isfile, targets))
    error('run_lorenz96_sensitivity_studies:ArtifactsExist', ...
        'Refusing to overwrite existing sensitivity artifacts.');
end
writetable(result.endpoint_summary, paths.EndpointSummaryCsv);
writetable(result.grid_summary, paths.GridSummaryCsv);
writetable(result.grid_contrasts, paths.GridContrastsCsv);
writetable(result.support_summary, paths.SupportSummaryCsv);
writetable(result.support_contrasts, paths.SupportContrastsCsv);
writetable(result.runtime_summary, paths.RuntimeSummaryCsv);
artifacts = paths;
end
