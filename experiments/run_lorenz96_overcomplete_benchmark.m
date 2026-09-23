function result = run_lorenz96_overcomplete_benchmark(config, options)
%RUN_LORENZ96_OVERCOMPLETE_BENCHMARK Paired weak-library stress test.
%
% Every library degree sees the same noisy trajectory and the same selected
% weak rows within a trial.  Thus the paired contrast isolates the effect of
% adding inactive higher-order monomials rather than changing the data.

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

degrees = config.library_degrees;
methods = string(config.method_names);
n_degrees = numel(degrees);
n_methods = numel(methods);
n_trials = config.num_trials;
n_states = config.state_dimension;
shape = [n_degrees, n_methods, n_trials];
raw = struct('precision', nan(shape), 'recall', nan(shape), ...
    'f1', nan(shape), 'exact_support', nan(shape), ...
    'false_positives', nan(shape), 'false_negatives', nan(shape), ...
    'coefficient_error', nan(shape), 'solver_time', nan(shape), ...
    'preprocess_time', nan(n_degrees, n_trials), ...
    'selected_parameter', nan([shape, n_states]), ...
    'selected_iterations', nan([shape, n_states]), ...
    'converged', false([shape, n_states]));
charsets = cell(1, n_degrees);
xi_true = cell(1, n_degrees);
library_term_counts = zeros(1, n_degrees);
for degree_index = 1:n_degrees
    [~, charsets{degree_index}] = getLibrary( ...
        zeros(10, n_states), degrees(degree_index));
    xi_true{degree_index} = lorenz96_true_coefficients( ...
        charsets{degree_index}, n_states, config.forcing);
    library_term_counts(degree_index) = numel(charsets{degree_index});
end

wrapped = @(k) mod(k-1, n_states)+1;
rhs = @(~, x) arrayfun(@(i) ...
    (x(wrapped(i+1))-x(wrapped(i-2)))*x(wrapped(i-1)) ...
    -x(i)+config.forcing, (1:n_states)');

for trial = 1:n_trials
    trial_seed = config.trial_seeds(trial);
    fprintf('[Lorenz96 library %s] trial %d/%d (seed %d)\n', ...
        char(config.profile), trial, n_trials, trial_seed);
    trajectory_stream = RandStream('mt19937ar', 'Seed', trial_seed);
    initial_state = config.initial_state + config.initial_perturbation_std * ...
        randn(trajectory_stream, n_states, 1);
    [time, clean_state] = ode45(rhs, config.time_grid, initial_state);
    noise_stream = RandStream('mt19937ar', 'Seed', trial_seed+1000);
    noisy_state = clean_state + config.noise_fraction * std(clean_state(:)) * ...
        randn(noise_stream, size(clean_state));

    for degree_index = 1:n_degrees
        degree = degrees(degree_index);
        fprintf('  library degree %d (%d terms)\n', ...
            degree, library_term_counts(degree_index));
        preprocess_clock = tic;
        weak_model = SparseIdentification_IntegralForm(time, noisy_state);
        weak_options = struct('tau', config.weak_tau, ...
            'num_centers', config.weak_num_centers, ...
            'phi_power', config.weak_phi_power, ...
            'overlap_frac', config.weak_overlap_fraction);
        weak_model.getLibrary_WeakFormConv(degree, weak_options);
        A_full = weak_model.A;
        B_full = weak_model.b;
        raw.preprocess_time(degree_index, trial) = toc(preprocess_clock);
        row_seed = trial_seed + 100000;
        selected_rows = paired_row_indices( ...
            size(A_full, 1), config.row_count, row_seed);
        A = A_full(selected_rows, :);
        B = B_full(selected_rows, :);

        for method_index = 1:n_methods
            [method, parameter_grid] = method_spec(methods(method_index), config);
            estimate = zeros(size(xi_true{degree_index}));
            method_clock = tic;
            for state_index = 1:n_states
                path = solve_sparse_path(A, B(:, state_index), method, ...
                    parameter_grid, max_iter=config.max_iter, ...
                    rel_tol=config.relative_tolerance, ...
                    step_safety=config.step_safety, debias=true, ...
                    zero_tolerance=config.support_tolerance);
                estimate(:, state_index) = path.xi;
                raw.selected_parameter(degree_index, method_index, trial, ...
                    state_index) = path.selected_parameter;
                raw.selected_iterations(degree_index, method_index, trial, ...
                    state_index) = path.iterations(path.selected_index);
                raw.converged(degree_index, method_index, trial, ...
                    state_index) = path.converged(path.selected_index);
            end
            raw.solver_time(degree_index, method_index, trial) = ...
                toc(method_clock);
            metrics = evaluate_sparse_model(estimate, ...
                xi_true{degree_index}, config.support_tolerance);
            raw.precision(degree_index, method_index, trial) = metrics.precision;
            raw.recall(degree_index, method_index, trial) = metrics.recall;
            raw.f1(degree_index, method_index, trial) = metrics.f1;
            raw.exact_support(degree_index, method_index, trial) = ...
                double(metrics.exact_support);
            raw.false_positives(degree_index, method_index, trial) = metrics.fp;
            raw.false_negatives(degree_index, method_index, trial) = metrics.fn;
            raw.coefficient_error(degree_index, method_index, trial) = ...
                metrics.coefficient_error;
        end
    end
end

summary = struct();
for field = ["precision", "recall", "f1", "false_positives", ...
        "false_negatives", "coefficient_error", "solver_time"]
    summary.(field) = summarize_replicates(raw.(field), 3);
end
summary.exact_support = summarize_binary_replicates(raw.exact_support, 3);
result = struct('config', config, 'charsets', {charsets}, ...
    'xi_true', {xi_true}, 'library_term_counts', library_term_counts, ...
    'raw', raw, 'summary', summary, 'artifacts', struct());
result.convergence = convergence_summary_table(result);
if options.WriteArtifacts
    result.artifacts = write_artifacts(result, options.OutputRoot, ...
        options.Overwrite);
end
end

function validate_config(config)
required = {'profile', 'library_degrees', 'row_count', 'num_trials', ...
    'trial_seeds', 'method_names', 'time_grid', 'state_dimension', ...
    'noise_fraction'};
missing = required(~isfield(config, required));
if ~isempty(missing)
    error('run_lorenz96_overcomplete_benchmark:MissingConfig', ...
        'Missing fields: %s.', strjoin(missing, ', '));
end
if isempty(config.library_degrees) || ...
        any(diff(config.library_degrees) <= 0)
    error('run_lorenz96_overcomplete_benchmark:InvalidDegrees', ...
        'Library degrees must be a nonempty, strictly increasing vector.');
end
if config.num_trials < 2 || ...
        numel(unique(config.trial_seeds)) ~= config.num_trials
    error('run_lorenz96_overcomplete_benchmark:InvalidReplicates', ...
        'At least two unique trial seeds are required.');
end
end

function [method, grid] = method_spec(name, config)
switch name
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
    case "ArcTan"
        method = struct('name', char(name), 'solver', 'PG', ...
            'penalty', 'ArcTan');
        grid = config.pg_parameter_grid;
    otherwise
        error('run_lorenz96_overcomplete_benchmark:UnknownMethod', ...
            'Unknown method %s.', name);
end
end

function artifacts = write_artifacts(result, output_root, overwrite)
benchmark_dir = fileparts(mfilename('fullpath'));
if strlength(output_root) == 0
    output_root = fullfile(benchmark_dir, 'results', ...
        'lorenz96_overcomplete', char(result.config.profile));
end
output_root = char(output_root);
if ~exist(output_root, 'dir'), mkdir(output_root); end
mat_path = fullfile(output_root, 'benchmark_result.mat');
aggregate_path = fullfile(output_root, 'aggregate_metrics.csv');
paired_path = fullfile(output_root, 'paired_library_contrasts.csv');
convergence_path = fullfile(output_root, 'convergence_summary.csv');
if ~overwrite && any(isfile({mat_path, aggregate_path, paired_path, ...
        convergence_path}))
    error('run_lorenz96_overcomplete_benchmark:ArtifactsExist', ...
        'Refusing to overwrite existing overcomplete-library artifacts.');
end
config = result.config; raw = result.raw; summary = result.summary;
charsets = result.charsets; xi_true = result.xi_true;
library_term_counts = result.library_term_counts;
save(mat_path, 'config', 'raw', 'summary', 'charsets', 'xi_true', ...
    'library_term_counts', '-v7.3');
writetable(aggregate_table(result), aggregate_path);
writetable(paired_contrast_table(result), paired_path);
writetable(result.convergence, convergence_path);
fig = lorenz96_overcomplete_figure(result);
paths = paperfig.export(fig, 'FIG07_lorenz96_overcomplete', ...
    Root=fullfile(output_root, 'figures'), Kind="mixed", ...
    Overwrite=overwrite);
close(fig);
artifacts = struct('Mat', mat_path, 'AggregateCsv', aggregate_path, ...
    'PairedContrastsCsv', paired_path, ...
    'ConvergenceSummaryCsv', convergence_path, 'FigurePdf', paths.Pdf, ...
    'FigurePreview', paths.Preview, 'FigureTiff', paths.Tiff);
end

function output = convergence_summary_table(result)
degrees = result.config.library_degrees(:);
methods = benchmark_method_display_names( ...
    string(result.config.method_names));
methods = methods(:);
n_degrees = numel(degrees);
n_methods = numel(methods);
n_rows = n_degrees * n_methods;

library_degree = zeros(n_rows, 1);
library_terms = zeros(n_rows, 1);
method_name = strings(n_rows, 1);
model_count = zeros(n_rows, 1);
models_all_states_converged = zeros(n_rows, 1);
state_equation_fits = zeros(n_rows, 1);
converged_state_equations = zeros(n_rows, 1);
iteration_cap_fits = zeros(n_rows, 1);
median_selected_iterations = zeros(n_rows, 1);
maximum_selected_iterations = zeros(n_rows, 1);
minimum_grid_selections = zeros(n_rows, 1);
maximum_grid_selections = zeros(n_rows, 1);

row = 0;
for degree_index = 1:n_degrees
    for method_index = 1:n_methods
        row = row + 1;
        converged = squeeze(result.raw.converged( ...
            degree_index, method_index, :, :));
        iterations = squeeze(result.raw.selected_iterations( ...
            degree_index, method_index, :, :));
        selected = squeeze(result.raw.selected_parameter( ...
            degree_index, method_index, :, :));
        model_converged = all(converged, 2);

        library_degree(row) = degrees(degree_index);
        library_terms(row) = result.library_term_counts(degree_index);
        method_name(row) = methods(method_index);
        model_count(row) = size(converged, 1);
        models_all_states_converged(row) = nnz(model_converged);
        state_equation_fits(row) = numel(converged);
        converged_state_equations(row) = nnz(converged);
        iteration_cap_fits(row) = nnz(~converged & ...
            iterations >= result.config.max_iter);
        median_selected_iterations(row) = median(iterations(:));
        maximum_selected_iterations(row) = max(iterations(:));

        [~, grid] = method_spec(result.config.method_names(method_index), ...
            result.config);
        scale = max(1, max(abs(grid)));
        grid_tolerance = 16 * eps(scale);
        minimum_grid_selections(row) = nnz(abs(selected(:)-grid(1)) ...
            <= grid_tolerance);
        maximum_grid_selections(row) = nnz(abs(selected(:)-grid(end)) ...
            <= grid_tolerance);
    end
end

output = table(library_degree, library_terms, method_name, model_count, ...
    models_all_states_converged, ...
    models_all_states_converged ./ model_count, state_equation_fits, ...
    converged_state_equations, ...
    converged_state_equations ./ state_equation_fits, iteration_cap_fits, ...
    median_selected_iterations, maximum_selected_iterations, ...
    minimum_grid_selections, maximum_grid_selections, ...
    'VariableNames', {'LibraryDegree', 'LibraryTerms', 'Method', 'Models', ...
    'ModelsAllStatesConverged', 'ModelConvergenceRate', ...
    'StateEquationFits', 'ConvergedStateEquations', ...
    'StateEquationConvergenceRate', 'IterationCapFits', ...
    'MedianSelectedIterations', 'MaximumSelectedIterations', ...
    'MinimumGridSelections', 'MaximumGridSelections'});
end

function output = aggregate_table(result)
degrees = result.config.library_degrees;
methods = benchmark_method_display_names( ...
    string(result.config.method_names));
[degree_index, method_index] = ndgrid(1:numel(degrees), 1:numel(methods));
degree_index = degree_index(:); method_index = method_index(:);
output = table(degrees(degree_index).', ...
    result.library_term_counts(degree_index).', methods(method_index).', ...
    result.summary.exact_support.mean(:), ...
    result.summary.exact_support.lower(:), ...
    result.summary.exact_support.upper(:), result.summary.f1.mean(:), ...
    result.summary.f1.ci95(:), result.summary.false_positives.mean(:), ...
    result.summary.false_positives.ci95(:), ...
    result.summary.coefficient_error.mean(:), ...
    result.summary.coefficient_error.ci95(:), ...
    'VariableNames', {'LibraryDegree', 'LibraryTerms', 'Method', ...
    'ExactSupportMean', 'ExactSupportCI95Lower', 'ExactSupportCI95Upper', ...
    'F1Mean', 'F1CI95', 'FalsePositivesMean', 'FalsePositivesCI95', ...
    'CoefficientErrorMean', 'CoefficientErrorCI95'});
end

function output = paired_contrast_table(result)
methods = benchmark_method_display_names( ...
    string(result.config.method_names));
methods = methods(:);
n_methods = numel(methods);
f1_change = zeros(n_methods, 1); f1_ci = zeros(n_methods, 1);
fp_change = zeros(n_methods, 1); fp_ci = zeros(n_methods, 1);
error_change = zeros(n_methods, 1); error_ci = zeros(n_methods, 1);
for index = 1:n_methods
    [f1_change(index), f1_ci(index)] = paired_mean_ci( ...
        squeeze(result.raw.f1(2,index,:)-result.raw.f1(1,index,:)));
    [fp_change(index), fp_ci(index)] = paired_mean_ci(squeeze( ...
        result.raw.false_positives(2,index,:)- ...
        result.raw.false_positives(1,index,:)));
    [error_change(index), error_ci(index)] = paired_mean_ci(squeeze( ...
        result.raw.coefficient_error(2,index,:)- ...
        result.raw.coefficient_error(1,index,:)));
end
output = table(methods, repmat(result.config.num_trials,n_methods,1), ...
    f1_change, f1_change-f1_ci, f1_change+f1_ci, ...
    fp_change, fp_change-fp_ci, fp_change+fp_ci, ...
    error_change, error_change-error_ci, error_change+error_ci, ...
    'VariableNames', {'Method', 'N', 'F1ChangeMean', 'F1ChangeCI95Lower', ...
    'F1ChangeCI95Upper', 'FalsePositiveIncreaseMean', ...
    'FalsePositiveIncreaseCI95Lower', 'FalsePositiveIncreaseCI95Upper', ...
    'CoefficientErrorChangeMean', 'CoefficientErrorChangeCI95Lower', ...
    'CoefficientErrorChangeCI95Upper'});
end

function [average, ci95] = paired_mean_ci(values)
values = values(:);
average = mean(values);
ci95 = tinv(0.975, numel(values) - 1) * ...
    std(values, 0) / sqrt(numel(values));
end
