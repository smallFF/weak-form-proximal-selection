function result = run_lorenz96_unified_benchmark(config, options)
%RUN_LORENZ96_UNIFIED_BENCHMARK Paired repeated sparse-recovery benchmark.

arguments
    config (1,1) struct
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

validate_config(config);
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(project_root);
addpath(fullfile(project_root, 'src'));
addpath(fileparts(mfilename('fullpath')));

method_names = string(config.method_names);
n_noise = numel(config.noise_levels);
n_rows = numel(config.row_counts);
n_methods = numel(method_names);
n_trials = config.num_trials;
n_states = config.state_dimension;
max_parameter_count = max([numel(config.stls_parameter_grid), ...
    numel(config.sr3_parameter_grid), numel(config.pg_parameter_grid)]);

raw_shape = [n_noise, n_rows, n_methods, n_trials];
raw = struct();
raw.precision = nan(raw_shape);
raw.recall = nan(raw_shape);
raw.f1 = nan(raw_shape);
raw.exact_support = nan(raw_shape);
raw.coefficient_error = nan(raw_shape);
raw.solver_time = nan(raw_shape);
raw.selected_parameter = nan([raw_shape, n_states]);
raw.converged = false([raw_shape, n_states]);
raw.selected_iterations = nan([raw_shape, n_states]);
raw.selected_last_relative_change = nan([raw_shape, n_states]);
raw.selected_stationarity_bound = nan([raw_shape, n_states]);
path_shape = [raw_shape, n_states, max_parameter_count];
raw.path_active = false(path_shape);
raw.path_parameter = nan(path_shape);
raw.path_converged = false(path_shape);
raw.path_iterations = nan(path_shape);
raw.path_last_relative_change = nan(path_shape);
raw.path_stationarity_bound = nan(path_shape);
raw.path_bic = nan(path_shape);
raw.path_support_size = nan(path_shape);
raw.selected_path_index = nan([raw_shape, n_states]);
raw.converged_only_selected_path_index = nan([raw_shape, n_states]);
raw.converged_only_selected_parameter = nan([raw_shape, n_states]);
raw.converged_only_selection_available = false([raw_shape, n_states]);
raw.converged_only_support_unchanged = false([raw_shape, n_states]);
raw.standard_preprocess_time = nan(n_noise, n_trials);
raw.weak_preprocess_time = nan(n_noise, n_trials);

wrapped = @(k) mod(k - 1, n_states) + 1;
rhs = @(~, x) arrayfun(@(i) ...
    (x(wrapped(i + 1)) - x(wrapped(i - 2))) * ...
    x(wrapped(i - 1)) - x(i) + config.forcing, (1:n_states)');
[~, charset] = getLibrary(zeros(10, n_states), config.polynomial_degree);
xi_true = lorenz96_true_coefficients(charset, n_states, config.forcing);

for trial = 1:n_trials
    trial_seed = config.trial_seeds(trial);
    fprintf('[Lorenz96 recovery %s] trial %d/%d (seed %d)\n', ...
        char(config.profile), trial, n_trials, trial_seed);
    trajectory_stream = RandStream('mt19937ar', 'Seed', trial_seed);
    initial_state = config.initial_state + config.initial_perturbation_std * ...
        randn(trajectory_stream, n_states, 1);
    [time, clean_state] = ode45(rhs, config.time_grid, initial_state);

    for noise_index = 1:n_noise
        noise_fraction = config.noise_levels(noise_index);
        fprintf('  noise %.0f%% (%d/%d)\n', ...
            100 * noise_fraction, noise_index, n_noise);
        noise_stream = RandStream('mt19937ar', ...
            'Seed', trial_seed + 1000 * noise_index);
        noisy_state = clean_state + noise_fraction * std(clean_state(:)) * ...
            randn(noise_stream, size(clean_state));

        preprocess_clock = tic;
        [derivative_fd, ~, ~] = finiteDifference(noisy_state, time);
        state_fd = noisy_state(2:end-1, :);
        theta_fd = getLibrary(state_fd, config.polynomial_degree);
        raw.standard_preprocess_time(noise_index, trial) = toc(preprocess_clock);

        preprocess_clock = tic;
        weak_model = SparseIdentification_IntegralForm(time, noisy_state);
        weak_options = struct('tau', config.weak_tau, ...
            'num_centers', config.weak_num_centers, ...
            'phi_power', config.weak_phi_power, ...
            'overlap_frac', config.weak_overlap_fraction);
        weak_model.getLibrary_WeakFormConv( ...
            config.polynomial_degree, weak_options);
        theta_weak = weak_model.A;
        derivative_weak = weak_model.b;
        raw.weak_preprocess_time(noise_index, trial) = toc(preprocess_clock);

        for row_index = 1:n_rows
            if ~config.condition_mask(noise_index, row_index)
                continue;
            end
            requested_rows = config.row_counts(row_index);
            row_seed = trial_seed + 100000 * noise_index + row_index;
            standard_rows = paired_row_indices( ...
                size(theta_fd, 1), requested_rows, row_seed);
            weak_rows = paired_row_indices( ...
                size(theta_weak, 1), requested_rows, row_seed);

            for method_index = 1:n_methods
                [method, parameter_grid, use_standard_form] = ...
                    method_spec(method_names(method_index), config);
                if use_standard_form
                    A = theta_fd(standard_rows, :);
                    B = derivative_fd(standard_rows, :);
                else
                    A = theta_weak(weak_rows, :);
                    B = derivative_weak(weak_rows, :);
                end

                xi = zeros(size(xi_true));
                method_clock = tic;
                for state_index = 1:n_states
                    path = solve_sparse_path(A, B(:, state_index), ...
                        method, parameter_grid, ...
                        max_iter=config.max_iter, ...
                        rel_tol=config.relative_tolerance, ...
                        step_safety=config.step_safety, ...
                        debias=true, ...
                        zero_tolerance=config.support_tolerance);
                    xi(:, state_index) = path.xi;
                    raw.selected_parameter(noise_index, row_index, ...
                        method_index, trial, state_index) = ...
                        path.selected_parameter;
                    raw.converged(noise_index, row_index, method_index, ...
                        trial, state_index) = ...
                        path.converged(path.selected_index);
                    raw.selected_iterations(noise_index, row_index, ...
                        method_index, trial, state_index) = ...
                        path.iterations(path.selected_index);
                    raw.selected_last_relative_change(noise_index, ...
                        row_index, method_index, trial, state_index) = ...
                        path.last_relative_change(path.selected_index);
                    raw.selected_stationarity_bound(noise_index, row_index, ...
                        method_index, trial, state_index) = ...
                        path.stationarity_bound(path.selected_index);
                    n_path = numel(path.parameter_grid);
                    path_indices = 1:n_path;
                    raw.path_active(noise_index, row_index, method_index, ...
                        trial, state_index, path_indices) = true;
                    raw.path_parameter(noise_index, row_index, method_index, ...
                        trial, state_index, path_indices) = path.parameter_grid;
                    raw.path_converged(noise_index, row_index, method_index, ...
                        trial, state_index, path_indices) = path.converged;
                    raw.path_iterations(noise_index, row_index, method_index, ...
                        trial, state_index, path_indices) = path.iterations;
                    raw.path_last_relative_change(noise_index, row_index, ...
                        method_index, trial, state_index, path_indices) = ...
                        path.last_relative_change;
                    raw.path_stationarity_bound(noise_index, row_index, ...
                        method_index, trial, state_index, path_indices) = ...
                        path.stationarity_bound;
                    raw.path_bic(noise_index, row_index, method_index, ...
                        trial, state_index, path_indices) = path.bic;
                    raw.path_support_size(noise_index, row_index, ...
                        method_index, trial, state_index, path_indices) = ...
                        sum(abs(path.models) > config.support_tolerance, 1);
                    raw.selected_path_index(noise_index, row_index, ...
                        method_index, trial, state_index) = path.selected_index;

                    converged_indices = find(path.converged);
                    if ~isempty(converged_indices)
                        [~, local_index] = min(path.bic(converged_indices));
                        converged_index = converged_indices(local_index);
                        original_support = abs(path.models(:, ...
                            path.selected_index)) > config.support_tolerance;
                        converged_support = abs(path.models(:, ...
                            converged_index)) > config.support_tolerance;
                        raw.converged_only_selected_path_index( ...
                            noise_index, row_index, method_index, trial, ...
                            state_index) = converged_index;
                        raw.converged_only_selected_parameter( ...
                            noise_index, row_index, method_index, trial, ...
                            state_index) = path.parameter_grid(converged_index);
                        raw.converged_only_selection_available( ...
                            noise_index, row_index, method_index, trial, ...
                            state_index) = true;
                        raw.converged_only_support_unchanged( ...
                            noise_index, row_index, method_index, trial, ...
                            state_index) = isequal(original_support, ...
                            converged_support);
                    end
                end
                raw.solver_time(noise_index, row_index, ...
                    method_index, trial) = toc(method_clock);

                metrics = evaluate_sparse_model( ...
                    xi, xi_true, config.support_tolerance);
                raw.precision(noise_index, row_index, ...
                    method_index, trial) = metrics.precision;
                raw.recall(noise_index, row_index, ...
                    method_index, trial) = metrics.recall;
                raw.f1(noise_index, row_index, ...
                    method_index, trial) = metrics.f1;
                raw.exact_support(noise_index, row_index, ...
                    method_index, trial) = double(metrics.exact_support);
                raw.coefficient_error(noise_index, row_index, ...
                    method_index, trial) = metrics.coefficient_error;
            end
        end
    end
end

summary = struct();
for field = ["precision", "recall", "f1", ...
        "coefficient_error", "solver_time"]
    summary.(field) = summarize_replicates(raw.(field), 4);
end
summary.exact_support = summarize_binary_replicates(raw.exact_support, 4);

result = struct();
result.config = config;
result.charset = charset;
result.xi_true = xi_true;
result.raw = raw;
result.summary = summary;
result.path_point_summary = summarize_pg_path_points(result);
result.artifacts = struct();

if options.WriteArtifacts
    result.artifacts = write_artifacts(result, options.OutputRoot, ...
        options.Overwrite);
end
end

function validate_config(config)
required = {'profile', 'noise_levels', 'row_counts', 'num_trials', ...
    'trial_seeds', 'method_names', 'time_grid', 'state_dimension', ...
    'condition_mask'};
missing = required(~isfield(config, required));
if ~isempty(missing)
    error('run_lorenz96_unified_benchmark:MissingConfig', ...
        'Missing configuration fields: %s.', strjoin(missing, ', '));
end
if config.num_trials < 2 || numel(config.trial_seeds) ~= config.num_trials
    error('run_lorenz96_unified_benchmark:InvalidTrials', ...
        'At least two unique trial seeds are required.');
end
if numel(unique(config.trial_seeds)) ~= config.num_trials
    error('run_lorenz96_unified_benchmark:RepeatedSeed', ...
        'Trial seeds must be unique.');
end
if ~isequal(size(config.condition_mask), ...
        [numel(config.noise_levels), numel(config.row_counts)])
    error('run_lorenz96_unified_benchmark:InvalidConditionMask', ...
        'condition_mask must match noise_levels by row_counts.');
end
end

function [method, grid, use_standard] = method_spec(name, config)
use_standard = false;
switch name
    case "Standard SINDy"
        method = struct('name', char(name), 'solver', 'STLS', 'penalty', '');
        grid = config.stls_parameter_grid;
        use_standard = true;
    case "Weak SINDy"
        method = struct('name', char(name), 'solver', 'STLS', 'penalty', '');
        grid = config.stls_parameter_grid;
    case "SR3-L0"
        method = struct('name', char(name), 'solver', 'SR3', ...
            'penalty', 'L0', 'relaxation', config.sr3_relaxation);
        grid = config.sr3_parameter_grid;
    case "L1"
        method = struct('name', char(name), 'solver', 'PG', 'penalty', 'L1');
        grid = config.pg_parameter_grid;
    case "L1/2"
        method = struct('name', char(name), 'solver', 'PG', 'penalty', 'L1/2');
        grid = config.pg_parameter_grid;
    case "Log"
        method = struct('name', char(name), 'solver', 'PG', 'penalty', 'Log');
        grid = config.pg_parameter_grid;
    case "Rat"
        method = struct('name', char(name), 'solver', 'PG', 'penalty', 'Rat');
        grid = config.pg_parameter_grid;
    case "ArcTan"
        method = struct('name', char(name), 'solver', 'PG', 'penalty', 'ArcTan');
        grid = config.pg_parameter_grid;
    case "S-ArcTan"
        method = struct('name', char(name), 'solver', 'PG', ...
            'penalty', 'S-ArcTan');
        grid = config.pg_parameter_grid;
    otherwise
        error('run_lorenz96_unified_benchmark:UnknownMethod', ...
            'Unknown benchmark method "%s".', name);
end
end

function artifacts = write_artifacts(result, output_root, overwrite)
benchmark_dir = fileparts(mfilename('fullpath'));
if strlength(output_root) == 0
    output_root = fullfile(benchmark_dir, 'results', ...
        'lorenz96_recovery', char(result.config.profile));
end
output_root = char(output_root);
if ~exist(output_root, 'dir')
    mkdir(output_root);
end

mat_path = fullfile(output_root, 'replicate_metrics.mat');
csv_path = fullfile(output_root, 'aggregate_metrics.csv');
contrast_path = fullfile(output_root, 'paired_optimizer_contrasts.csv');
sr3_contrast_path = fullfile(output_root, 'paired_sr3_contrasts.csv');
summary_csv_path = fullfile(output_root, 'penalty_family_metrics.csv');
path_summary_path = fullfile(output_root, 'path_point_summary.csv');
if ~overwrite && (isfile(mat_path) || isfile(csv_path) || ...
        isfile(contrast_path) || isfile(sr3_contrast_path) || ...
        isfile(summary_csv_path) || isfile(path_summary_path))
    error('run_lorenz96_unified_benchmark:ArtifactsExist', ...
        'Refusing to overwrite existing benchmark artifacts.');
end

config = result.config;
raw = result.raw;
summary = result.summary;
charset = result.charset;
xi_true = result.xi_true;
save(mat_path, 'config', 'raw', 'summary', 'charset', 'xi_true', '-v7.3');
writetable(aggregate_table(result), csv_path);
writetable(paired_optimizer_contrasts(result), contrast_path);
writetable(paired_optimizer_contrasts(result, ...
    ReferenceMethod="SR3-L0", CandidateMethod="ArcTan"), ...
    sr3_contrast_path);
writetable(penalty_family_summary_table(result), summary_csv_path);
writetable(result.path_point_summary, path_summary_path);

fig = lorenz96_benchmark_figure(result);
figure_root = fullfile(output_root, 'figures');
paths = paperfig.export(fig, 'FIG04_lorenz96_unified', ...
    Root=figure_root, Kind="line", Overwrite=overwrite);
close(fig);

summary_fig = penalty_family_summary_figure(result);
summary_paths = paperfig.export(summary_fig, 'FIG05_penalty_family_summary', ...
    Root=figure_root, Kind="mixed", Overwrite=overwrite);
close(summary_fig);

artifacts = struct('Mat', mat_path, 'Csv', csv_path, ...
    'PairedContrastsCsv', contrast_path, ...
    'PairedSr3ContrastsCsv', sr3_contrast_path, ...
    'PathPointSummaryCsv', path_summary_path, ...
    'FigurePdf', paths.Pdf, 'FigurePreview', paths.Preview, ...
    'PenaltySummaryCsv', summary_csv_path, ...
    'PenaltySummaryFigurePdf', summary_paths.Pdf, ...
    'PenaltySummaryPreview', summary_paths.Preview);
end

function output = summarize_pg_path_points(result)
config = result.config;
displayNames = benchmark_method_display_names(string(config.method_names));
methodIndices = find(startsWith(displayNames, "WF-PG-"));
nMethods = numel(methodIndices);
method = displayNames(methodIndices).';
pathPointCount = zeros(nMethods, 1);
stoppingCriterionMetCount = zeros(nMethods, 1);
stoppingCriterionMetFraction = zeros(nMethods, 1);
iterationLimitCount = zeros(nMethods, 1);
selectedStateEquationCount = zeros(nMethods, 1);
selectedStoppingCriterionUnmetCount = zeros(nMethods, 1);
convergedOnlySelectionUnavailableCount = zeros(nMethods, 1);
convergedOnlySupportChangeCount = zeros(nMethods, 1);
maximumPathIterations = zeros(nMethods, 1);
maximumPathStationarityBound = nan(nMethods, 1);

for outputIndex = 1:nMethods
    methodIndex = methodIndices(outputIndex);
    active = squeeze(result.raw.path_active(:, :, methodIndex, :, :, :));
    criterionMet = squeeze(result.raw.path_converged( ...
        :, :, methodIndex, :, :, :));
    iterations = squeeze(result.raw.path_iterations( ...
        :, :, methodIndex, :, :, :));
    stationarity = squeeze(result.raw.path_stationarity_bound( ...
        :, :, methodIndex, :, :, :));
    selectedActive = squeeze(isfinite(result.raw.selected_path_index( ...
        :, :, methodIndex, :, :)));
    selectedCriterionMet = squeeze(result.raw.converged( ...
        :, :, methodIndex, :, :));
    convergedOnlyAvailable = squeeze( ...
        result.raw.converged_only_selection_available( ...
        :, :, methodIndex, :, :));
    supportUnchanged = squeeze( ...
        result.raw.converged_only_support_unchanged( ...
        :, :, methodIndex, :, :));

    pathPointCount(outputIndex) = nnz(active);
    stoppingCriterionMetCount(outputIndex) = nnz(active & criterionMet);
    if pathPointCount(outputIndex) > 0
        stoppingCriterionMetFraction(outputIndex) = ...
            stoppingCriterionMetCount(outputIndex) / ...
            pathPointCount(outputIndex);
        maximumPathIterations(outputIndex) = max(iterations(active));
    else
        stoppingCriterionMetFraction(outputIndex) = NaN;
        maximumPathIterations(outputIndex) = NaN;
    end
    iterationLimitCount(outputIndex) = nnz(active & ~criterionMet & ...
        iterations >= config.max_iter);
    selectedStateEquationCount(outputIndex) = nnz(selectedActive);
    selectedStoppingCriterionUnmetCount(outputIndex) = nnz( ...
        selectedActive & ~selectedCriterionMet);
    convergedOnlySelectionUnavailableCount(outputIndex) = nnz( ...
        selectedActive & ~convergedOnlyAvailable);
    convergedOnlySupportChangeCount(outputIndex) = nnz( ...
        selectedActive & convergedOnlyAvailable & ~supportUnchanged);
    finiteStationarity = stationarity(active & isfinite(stationarity));
    if ~isempty(finiteStationarity)
        maximumPathStationarityBound(outputIndex) = max(finiteStationarity);
    end
end

output = table(method, pathPointCount, stoppingCriterionMetCount, ...
    stoppingCriterionMetFraction, iterationLimitCount, ...
    selectedStateEquationCount, selectedStoppingCriterionUnmetCount, ...
    convergedOnlySelectionUnavailableCount, ...
    convergedOnlySupportChangeCount, maximumPathIterations, ...
    maximumPathStationarityBound, 'VariableNames', {'Method', ...
    'PathPointCount', 'StoppingCriterionMetCount', ...
    'StoppingCriterionMetFraction', 'IterationLimitCount', ...
    'SelectedStateEquationCount', ...
    'SelectedStoppingCriterionUnmetCount', ...
    'ConvergedOnlySelectionUnavailableCount', ...
    'ConvergedOnlySupportChangeCount', 'MaximumPathIterations', ...
    'MaximumPathStationarityBound'});
end

function table_out = aggregate_table(result)
config = result.config;
methods = string(config.method_names);
display_names = benchmark_method_display_names(methods);
rows = [];
for noise_index = 1:numel(config.noise_levels)
    for row_index = 1:numel(config.row_counts)
        if ~config.condition_mask(noise_index, row_index)
            continue;
        end
        for method_index = 1:numel(methods)
            rows = [rows; noise_index, row_index, method_index]; %#ok<AGROW>
        end
    end
end

table_out = table( ...
    config.noise_levels(rows(:, 1)).', ...
    config.row_counts(rows(:, 2)).', ...
    display_names(rows(:, 3)).', ...
    linear_metric(result.summary.exact_support.mean, rows), ...
    linear_metric(result.summary.exact_support.lower, rows), ...
    linear_metric(result.summary.exact_support.upper, rows), ...
    linear_metric(result.summary.f1.mean, rows), ...
    linear_metric(result.summary.f1.ci95, rows), ...
    linear_metric(result.summary.coefficient_error.mean, rows), ...
    linear_metric(result.summary.coefficient_error.ci95, rows), ...
    linear_metric(result.summary.solver_time.mean, rows), ...
    'VariableNames', {'NoiseFraction', 'WeakRows', 'Method', ...
    'ExactSupportMean', 'ExactSupportCI95Lower', ...
    'ExactSupportCI95Upper', 'F1Mean', 'F1CI95', ...
    'CoefficientErrorMean', 'CoefficientErrorCI95', 'SolverTimeMean'});
end

function values = linear_metric(array, rows)
values = nan(size(rows, 1), 1);
for index = 1:size(rows, 1)
    values(index) = array(rows(index, 1), rows(index, 2), rows(index, 3), 1);
end
end
