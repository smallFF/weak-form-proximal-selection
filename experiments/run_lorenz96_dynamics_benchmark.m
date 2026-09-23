function result = run_lorenz96_dynamics_benchmark(config, options)
%RUN_LORENZ96_DYNAMICS_BENCHMARK Paired model-level dynamics validation.

arguments
    config (1,1) struct
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

config = apply_defaults(config);
validate_config(config);
artifact_targets = struct();
if options.WriteArtifacts
    artifact_targets = artifact_paths(config, options.OutputRoot);
    assert_artifacts_writable(artifact_targets, options.Overwrite);
end
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(project_root);
addpath(fullfile(project_root, 'src'));
addpath(fileparts(mfilename('fullpath')));

methods = string(config.method_names);
n_trials = config.num_trials;
n_methods = numel(methods);
n_states = config.state_dimension;
n_initial_conditions = config.validation_num_initial_conditions;
n_thresholds = numel(config.dynamics_thresholds);
[~, charset] = getLibrary(zeros(2, n_states), config.polynomial_degree);
n_terms = numel(charset);
exponents = library_exponents(charset, n_states);
xi_true = lorenz96_true_coefficients(charset, n_states, config.forcing);

coefficients = nan(n_trials, n_methods, n_terms, n_states);
selected_parameter = nan(n_trials, n_methods, n_states);
converged = false(n_trials, n_methods, n_states);
validation_initial_states = nan(n_trials, n_initial_conditions, n_states);
validation_seed_matrix = nan(n_trials, n_initial_conditions);
forecast_horizon = nan(n_trials, n_methods, n_initial_conditions, n_thresholds);
forecast_success = false(n_trials, n_methods, n_initial_conditions);

long_fields = ["mean_absolute_error", ...
    "standard_deviation_relative_error", ...
    "mean_energy_relative_error", ...
    "adjacent_covariance_absolute_error", "pdf_l1_distance"];
long_time = struct();
for field = long_fields
    long_time.(field) = nan(n_trials, n_methods);
end
long_time.integration_success = false(n_trials, n_methods);

true_rhs = @(~, x) lorenz96_rhs(x, config.forcing);
ode_options = odeset('RelTol', config.ode_relative_tolerance, ...
    'AbsTol', config.ode_absolute_tolerance, ...
    'Events', @(time, state) state_limit_event( ...
    time, state, config.state_magnitude_limit));

for trial = 1:n_trials
    trial_seed = config.trial_seeds(trial);
    fprintf('[Lorenz96 dynamics %s] identification replicate %d/%d (seed %d)\n', ...
        char(config.profile), trial, n_trials, trial_seed);
    [theta_weak, derivative_weak] = identification_problem( ...
        config, trial_seed, true_rhs);
    row_seed = trial_seed + 100000 * config.recovery_noise_index + ...
        config.recovery_row_index;
    weak_rows = paired_row_indices(size(theta_weak, 1), ...
        config.row_count, row_seed);
    A = theta_weak(weak_rows, :);
    B = derivative_weak(weak_rows, :);

    for method_index = 1:n_methods
        [method, parameter_grid] = method_spec(methods(method_index), config);
        for state_index = 1:n_states
            path = solve_sparse_path(A, B(:, state_index), method, ...
                parameter_grid, max_iter=config.max_iter, ...
                rel_tol=config.relative_tolerance, ...
                step_safety=config.step_safety, debias=true, ...
                zero_tolerance=config.support_tolerance);
            coefficients(trial, method_index, :, state_index) = path.xi;
            selected_parameter(trial, method_index, state_index) = ...
                path.selected_parameter;
            converged(trial, method_index, state_index) = ...
                path.converged(path.selected_index);
        end
    end

    for initial_index = 1:n_initial_conditions
        validation_seed = config.validation_seeds(trial) + ...
            10000 * (initial_index - 1);
        validation_seed_matrix(trial, initial_index) = validation_seed;
        validation_stream = RandStream('mt19937ar', 'Seed', validation_seed);
        perturbed_state = config.initial_state + ...
            config.initial_perturbation_std * ...
            randn(validation_stream, n_states, 1);
        burn_in_grid = [0, config.validation_burn_in_time];
        [burn_in_state, burn_in_success] = integrate_paired_grid( ...
            true_rhs, burn_in_grid, perturbed_state, ode_options);
        if burn_in_success
            validation_state = burn_in_state(end, :).';
        else
            validation_state = nan(n_states, 1);
        end
        validation_initial_states(trial, initial_index, :) = validation_state;

        [truth_forecast, truth_forecast_success] = integrate_paired_grid( ...
            true_rhs, config.forecast_time_grid, validation_state, ode_options);
        for method_index = 1:n_methods
            xi = squeeze(coefficients(trial, method_index, :, :));
            identified_rhs = @(~, x) identified_polynomial_rhs( ...
                x, xi, exponents);
            [estimate_forecast, estimate_forecast_success] = ...
                integrate_paired_grid(identified_rhs, ...
                config.forecast_time_grid, validation_state, ode_options);
            forecast_metrics = lorenz96_dynamics_metrics( ...
                config.forecast_time_grid(:), truth_forecast, ...
                estimate_forecast, Thresholds=config.dynamics_thresholds, ...
                StatisticsStartTime=config.forecast_time_grid(1), ...
                PdfEdges=config.pdf_edges);
            forecast_metrics.integration_success = ...
                truth_forecast_success && estimate_forecast_success && ...
                forecast_metrics.integration_success;
            forecast_horizon(trial, method_index, initial_index, :) = ...
                forecast_metrics.prediction_horizon;
            forecast_success(trial, method_index, initial_index) = ...
                forecast_metrics.integration_success;
        end

        if initial_index ~= 1
            continue;
        end
        [truth_long, truth_long_success] = integrate_paired_grid( ...
            true_rhs, config.long_time_grid, validation_state, ode_options);
        for method_index = 1:n_methods
            xi = squeeze(coefficients(trial, method_index, :, :));
            identified_rhs = @(~, x) identified_polynomial_rhs( ...
                x, xi, exponents);
            [estimate_long, estimate_long_success] = integrate_paired_grid( ...
                identified_rhs, config.long_time_grid, validation_state, ...
                ode_options);
            metrics = lorenz96_dynamics_metrics( ...
                config.long_time_grid(:), truth_long, estimate_long, ...
                Thresholds=config.dynamics_thresholds, ...
                StatisticsStartTime=config.long_statistics_start_time, ...
                PdfEdges=config.pdf_edges);
            metrics.integration_success = truth_long_success && ...
                estimate_long_success && metrics.integration_success;
            for field = long_fields
                long_time.(field)(trial, method_index) = metrics.(field);
            end
            long_time.integration_success(trial, method_index) = ...
                metrics.integration_success;
        end
    end
end

forecast = struct('prediction_horizon', forecast_horizon, ...
    'integration_success', forecast_success);
result = struct('config', config, 'charset', {charset}, ...
    'xi_true', xi_true, 'coefficients', coefficients, ...
    'selected_parameter', selected_parameter, 'converged', converged, ...
    'validation_seed_matrix', validation_seed_matrix, ...
    'validation_initial_states', validation_initial_states, ...
    'forecast', forecast, 'long_time', long_time, 'artifacts', struct());
result.integrity = integrity_check(result);
if config.strict_validation && ~result.integrity.passed
    error('run_lorenz96_dynamics_benchmark:ValidationFailed', ...
        'The full dynamics matrix failed the configured validation checks.');
end

if options.WriteArtifacts
    result.artifacts = write_artifacts(result, artifact_targets, ...
        options.Overwrite);
end
end

function validate_config(config)
required = {'profile', 'state_dimension', 'forcing', 'polynomial_degree', ...
    'time_grid', 'initial_state', 'initial_perturbation_std', ...
    'weak_tau', 'weak_num_centers', 'weak_phi_power', ...
    'weak_overlap_fraction', 'method_names', 'stls_parameter_grid', ...
    'pg_parameter_grid', 'sr3_parameter_grid', 'sr3_relaxation', ...
    'max_iter', 'relative_tolerance', 'step_safety', ...
    'support_tolerance', 'noise_fraction', 'row_count', 'num_trials', ...
    'trial_seeds', 'validation_num_initial_conditions', ...
    'validation_seeds', 'validation_burn_in_time', ...
    'forecast_time_grid', 'long_time_grid', ...
    'long_statistics_start_time', 'dynamics_thresholds', 'pdf_edges', ...
    'ode_relative_tolerance', 'ode_absolute_tolerance'};
missing = required(~isfield(config, required));
if ~isempty(missing)
    error('run_lorenz96_dynamics_benchmark:MissingConfig', ...
        'Missing configuration fields: %s.', strjoin(missing, ', '));
end
if config.num_trials < 2 || numel(config.trial_seeds) ~= config.num_trials || ...
        numel(config.validation_seeds) ~= config.num_trials
    error('run_lorenz96_dynamics_benchmark:InvalidTrials', ...
        'Two or more identification and validation seeds are required.');
end
if numel(unique(config.trial_seeds)) ~= config.num_trials || ...
        numel(unique(config.validation_seeds)) ~= config.num_trials
    error('run_lorenz96_dynamics_benchmark:RepeatedSeed', ...
        'Identification and validation seed vectors must be unique.');
end
end

function config = apply_defaults(config)
if ~isfield(config, 'recovery_noise_index')
    config.recovery_noise_index = 3;
end
if ~isfield(config, 'recovery_row_index')
    config.recovery_row_index = 4;
end
if ~isfield(config, 'state_magnitude_limit')
    config.state_magnitude_limit = 1e6;
end
end

function [A, B] = identification_problem(config, trial_seed, rhs)
trajectory_stream = RandStream('mt19937ar', 'Seed', trial_seed);
initial_state = config.initial_state + config.initial_perturbation_std * ...
    randn(trajectory_stream, config.state_dimension, 1);
[time, clean_state] = ode45(rhs, config.time_grid, initial_state);
if numel(time) ~= numel(config.time_grid) || ...
        any(~isfinite(clean_state), 'all')
    error('run_lorenz96_dynamics_benchmark:TruthIntegrationFailed', ...
        'The reference identification trajectory did not integrate.');
end
noise_stream = RandStream('mt19937ar', ...
    'Seed', trial_seed + 1000 * config.recovery_noise_index);
noisy_state = clean_state + config.noise_fraction * std(clean_state(:)) * ...
    randn(noise_stream, size(clean_state));
weak_model = SparseIdentification_IntegralForm(time, noisy_state);
weak_options = struct('tau', config.weak_tau, ...
    'num_centers', config.weak_num_centers, ...
    'phi_power', config.weak_phi_power, ...
    'overlap_frac', config.weak_overlap_fraction);
weak_model.getLibrary_WeakFormConv(config.polynomial_degree, weak_options);
A = weak_model.A;
B = weak_model.b;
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
        error('run_lorenz96_dynamics_benchmark:UnknownMethod', ...
            'Unknown dynamics-validation method "%s".', name);
end
end

function derivative = lorenz96_rhs(state, forcing)
n_states = numel(state);
wrapped = @(index) mod(index - 1, n_states) + 1;
derivative = zeros(n_states, 1);
for index = 1:n_states
    derivative(index) = ...
        (state(wrapped(index + 1)) - state(wrapped(index - 2))) * ...
        state(wrapped(index - 1)) - state(index) + forcing;
end
end

function derivative = identified_polynomial_rhs(state, coefficients, exponents)
monomials = prod(state(:).'.^exponents, 2);
derivative = coefficients.' * monomials;
end

function exponents = library_exponents(charset, n_states)
exponents = zeros(numel(charset), n_states);
for term_index = 1:numel(charset)
    tokens = regexp(charset{term_index}, 'x(\d+)', 'tokens');
    for token_index = 1:numel(tokens)
        state_index = str2double(tokens{token_index}{1});
        exponents(term_index, state_index) = ...
            exponents(term_index, state_index) + 1;
    end
end
end

function [state, success] = integrate_paired_grid(rhs, time_grid, initial_state, options)
state = nan(numel(time_grid), numel(initial_state));
success = false;
if any(~isfinite(initial_state))
    return;
end
try
    [time, integrated] = ode45(rhs, time_grid, initial_state, options);
    tolerance = 10 * eps(max(1, abs(time_grid(end))));
    reached_end = abs(time(end) - time_grid(end)) <= tolerance;
    available = time_grid <= time(end) + tolerance;
    if isscalar(time)
        state(available, :) = repmat(integrated(1, :), nnz(available), 1);
    else
        state(available, :) = interp1(time, integrated, ...
            time_grid(available), 'linear');
    end
    success = reached_end && all(isfinite(state), 'all');
catch
    success = false;
end
end

function [value, is_terminal, direction] = state_limit_event(~, state, limit)
value = limit - max(abs(state));
is_terminal = 1;
direction = -1;
end

function integrity = integrity_check(result)
config = result.config;
n_trials = config.num_trials;
n_methods = numel(config.method_names);
n_initial_conditions = config.validation_num_initial_conditions;
n_thresholds = numel(config.dynamics_thresholds);
n_terms = numel(result.charset);
n_states = config.state_dimension;
checks = struct();
checks.coefficient_shape = isequal(size(result.coefficients), ...
    [n_trials, n_methods, n_terms, n_states]);
checks.coefficients_finite = all(isfinite(result.coefficients), 'all');
checks.selected_parameters_finite = ...
    all(isfinite(result.selected_parameter), 'all');
checks.validation_state_shape = isequal(size(result.validation_initial_states), ...
    [n_trials, n_initial_conditions, n_states]);
checks.validation_states_finite = ...
    all(isfinite(result.validation_initial_states), 'all');
checks.forecast_horizon_shape = isequal( ...
    size(result.forecast.prediction_horizon), ...
    [n_trials, n_methods, n_initial_conditions, n_thresholds]);
checks.forecast_horizons_recorded = ...
    all(isfinite(result.forecast.prediction_horizon), 'all');
checks.forecast_success_shape = isequal( ...
    size(result.forecast.integration_success), ...
    [n_trials, n_methods, n_initial_conditions]);
checks.long_success_shape = isequal(size(result.long_time.integration_success), ...
    [n_trials, n_methods]);
long_fields = ["mean_absolute_error", ...
    "standard_deviation_relative_error", ...
    "mean_energy_relative_error", ...
    "adjacent_covariance_absolute_error", "pdf_l1_distance"];
successful = result.long_time.integration_success;
successful_metrics_finite = true;
for field = long_fields
    values = result.long_time.(field);
    successful_metrics_finite = successful_metrics_finite && ...
        isequal(size(values), [n_trials, n_methods]) && ...
        all(isfinite(values(successful)));
end
checks.successful_long_metrics_finite = successful_metrics_finite;
checks.identification_seeds_unique = ...
    numel(unique(config.trial_seeds)) == n_trials;
checks.validation_seeds_unique = ...
    numel(unique(result.validation_seed_matrix(:))) == ...
    n_trials * n_initial_conditions;
values = struct2cell(checks);
integrity = struct('passed', all(cellfun(@(value) logical(value), values)), ...
    'checks', checks, 'expected_model_count', n_trials * n_methods, ...
    'expected_forecast_case_count', ...
    n_trials * n_methods * n_initial_conditions);
end

function paths = artifact_paths(config, output_root)
benchmark_dir = fileparts(mfilename('fullpath'));
if strlength(output_root) == 0
    output_root = fullfile(benchmark_dir, 'results', ...
        'lorenz96_dynamics', char(config.profile));
end
root = char(output_root);
publication_dir = fullfile(root, 'figures', 'manuscript', 'full');
preview_dir = fullfile(root, 'figures', 'manuscript', 'preview');
paths = struct('Root', root, ...
    'Mat', fullfile(root, 'benchmark_result.mat'), ...
    'ReplicateCsv', fullfile(root, 'replicate_metrics.csv'), ...
    'AggregateCsv', fullfile(root, 'aggregate_metrics.csv'), ...
    'PairedEffectsCsv', fullfile(root, 'paired_effects.csv'), ...
    'ConfigSeedsJson', fullfile(root, 'config_seeds.json'), ...
    'SourceDataCsv', fullfile(root, 'figure_source_data.csv'), ...
    'Sha256Manifest', fullfile(root, 'SHA256SUMS'), ...
    'FigurePdf', fullfile(publication_dir, ...
    'FIG15_lorenz96_dynamics.pdf'), ...
    'FigureTif', fullfile(publication_dir, ...
    'FIG15_lorenz96_dynamics.tif'), ...
    'FigurePreview', fullfile(preview_dir, ...
    'FIG15_lorenz96_dynamics.png'));
end

function assert_artifacts_writable(paths, overwrite)
fields = setdiff(string(fieldnames(paths)), "Root", 'stable');
existing = false(size(fields));
for index = 1:numel(fields)
    existing(index) = isfile(paths.(fields(index)));
end
if ~overwrite && any(existing)
    error('run_lorenz96_dynamics_benchmark:ArtifactsExist', ...
        'Refusing to overwrite existing dynamics artifacts.');
end
end

function artifacts = write_artifacts(result, targets, overwrite)
if ~exist(targets.Root, 'dir')
    mkdir(targets.Root);
end
replicates = replicate_table(result);
aggregates = aggregate_table(replicates, result.config.method_names);
paired = paired_effect_table(replicates);
source = replicates(:, {'Trial', 'Method', 'MedianT03', ...
    'MeanEnergyRelativeError', 'PdfL1Distance', ...
    'LongIntegrationSuccess'});
save(targets.Mat, 'result', '-v7.3');
writetable(replicates, targets.ReplicateCsv);
writetable(aggregates, targets.AggregateCsv);
writetable(paired, targets.PairedEffectsCsv);
writetable(source, targets.SourceDataCsv);
manifest = struct('config', result.config, ...
    'validation_seed_matrix', result.validation_seed_matrix);
write_text(targets.ConfigSeedsJson, ...
    jsonencode(manifest, PrettyPrint=true));

fig = lorenz96_dynamics_benchmark_figure(result);
figure_paths = paperfig.export(fig, 'FIG15_lorenz96_dynamics', ...
    Root=fullfile(targets.Root, 'figures'), Kind="mixed", ...
    Overwrite=overwrite);
close(fig);
if ~strcmp(figure_paths.Pdf, targets.FigurePdf) || ...
        ~strcmp(figure_paths.Tiff, targets.FigureTif) || ...
        ~strcmp(figure_paths.Preview, targets.FigurePreview)
    error('run_lorenz96_dynamics_benchmark:UnexpectedFigurePath', ...
        'Figure export paths differ from the dynamics artifact contract.');
end

hash_fields = ["Mat", "ReplicateCsv", "AggregateCsv", ...
    "PairedEffectsCsv", "ConfigSeedsJson", "SourceDataCsv", ...
    "FigurePdf", "FigureTif", "FigurePreview"];
lines = strings(numel(hash_fields), 1);
for index = 1:numel(hash_fields)
    path_value = targets.(hash_fields(index));
    relative = erase(string(path_value), string(targets.Root) + filesep);
    lines(index) = sha256_file(path_value) + "  " + relative;
end
write_text(targets.Sha256Manifest, join(lines, newline));
artifacts = rmfield(targets, 'Root');
end

function output = replicate_table(result)
config = result.config;
n_trials = config.num_trials;
n_methods = numel(config.method_names);
[trial, method_index] = ndgrid(1:n_trials, 1:n_methods);
method = benchmark_method_display_names(config.method_names);
method = method(method_index(:)).';
noise_seed = config.trial_seeds(trial(:)).';
validation_seed = config.validation_seeds(trial(:)).';
f1 = nan(n_trials, n_methods);
coefficient_error = nan(n_trials, n_methods);
for trial_index = 1:n_trials
    for current_method = 1:n_methods
        xi = squeeze(result.coefficients( ...
            trial_index, current_method, :, :));
        metrics = evaluate_sparse_model( ...
            xi, result.xi_true, config.support_tolerance);
        f1(trial_index, current_method) = metrics.f1;
        coefficient_error(trial_index, current_method) = ...
            metrics.coefficient_error;
    end
end
horizons = median(result.forecast.prediction_horizon, 3, 'omitnan');
forecast_success = mean(result.forecast.integration_success, 3);
output = table(trial(:), noise_seed, validation_seed, method, ...
    f1(:), coefficient_error(:), ...
    reshape(horizons(:, :, threshold_index(config, 0.1)), [], 1), ...
    reshape(horizons(:, :, threshold_index(config, 0.3)), [], 1), ...
    reshape(horizons(:, :, threshold_index(config, 0.5)), [], 1), ...
    forecast_success(:), ...
    result.long_time.mean_absolute_error(:), ...
    result.long_time.standard_deviation_relative_error(:), ...
    result.long_time.mean_energy_relative_error(:), ...
    result.long_time.adjacent_covariance_absolute_error(:), ...
    result.long_time.pdf_l1_distance(:), ...
    result.long_time.integration_success(:), ...
    'VariableNames', {'Trial', 'NoiseSeed', 'ValidationSeed', 'Method', ...
    'F1', 'CoefficientError', 'MedianT01', 'MedianT03', 'MedianT05', ...
    'ForecastSuccessFraction', 'MeanAbsoluteError', ...
    'StandardDeviationRelativeError', 'MeanEnergyRelativeError', ...
    'AdjacentCovarianceAbsoluteError', 'PdfL1Distance', ...
    'LongIntegrationSuccess'});
end

function index = threshold_index(config, threshold)
[distance, index] = min(abs(config.dynamics_thresholds - threshold));
if distance > 10 * eps(max(1, threshold))
    error('run_lorenz96_dynamics_benchmark:MissingThreshold', ...
        'Required dynamics threshold %.1f is absent.', threshold);
end
end

function output = aggregate_table(replicates, raw_method_names)
methods = benchmark_method_display_names(raw_method_names).';
n_methods = numel(methods);
n = zeros(n_methods, 1);
t03_mean = nan(n_methods, 1);
t03_half = nan(n_methods, 1);
energy_mean = nan(n_methods, 1);
energy_half = nan(n_methods, 1);
pdf_mean = nan(n_methods, 1);
pdf_half = nan(n_methods, 1);
long_success = nan(n_methods, 1);
long_valid = zeros(n_methods, 1);
for index = 1:n_methods
    rows = replicates.Method == methods(index);
    [t03_mean(index), t03_half(index), n(index)] = ...
        interval_summary(replicates.MedianT03(rows));
    [energy_mean(index), energy_half(index), long_valid(index)] = ...
        interval_summary(replicates.MeanEnergyRelativeError(rows));
    [pdf_mean(index), pdf_half(index)] = ...
        interval_summary(replicates.PdfL1Distance(rows));
    long_success(index) = mean(replicates.LongIntegrationSuccess(rows));
end
output = table(methods, n, t03_mean, t03_half, energy_mean, ...
    energy_half, pdf_mean, pdf_half, long_success, long_valid, ...
    'VariableNames', {'Method', 'NModels', 'MedianT03Mean', ...
    'MedianT03CI95', 'MeanEnergyRelativeErrorMean', ...
    'MeanEnergyRelativeErrorCI95', 'PdfL1DistanceMean', ...
    'PdfL1DistanceCI95', 'LongIntegrationSuccessFraction', ...
    'NValidLongIntegrations'});
end

function output = paired_effect_table(replicates)
candidate = benchmark_method_display_names("ArcTan");
references = benchmark_method_display_names( ...
    ["L1", "Weak SINDy", "SR3-L0"]);
metrics = ["MedianT03", "MeanEnergyRelativeError", "PdfL1Distance"];
rows = cell(0, 8);
if ~any(replicates.Method == candidate)
    output = empty_paired_table();
    return;
end
for reference = references
    if ~any(replicates.Method == reference)
        continue;
    end
    candidate_rows = sortrows(replicates(replicates.Method == candidate, :), ...
        'Trial');
    reference_rows = sortrows(replicates(replicates.Method == reference, :), ...
        'Trial');
    for metric = metrics
        if metric == "MedianT03"
            difference = candidate_rows.(metric) - reference_rows.(metric);
            direction = "candidate_minus_reference";
        else
            difference = reference_rows.(metric) - candidate_rows.(metric);
            direction = "reference_minus_candidate";
        end
        [mean_value, half_width, n] = interval_summary(difference);
        rows(end+1, :) = {reference, candidate, metric, direction, n, ...
            mean_value, mean_value - half_width, ...
            mean_value + half_width}; %#ok<AGROW>
    end
end
if isempty(rows)
    output = empty_paired_table();
    return;
end
output = cell2table(rows, ...
    'VariableNames', {'ReferenceMethod', 'CandidateMethod', 'Metric', ...
    'DifferenceDirection', 'N', 'MeanDifference', ...
    'CI95Lower', 'CI95Upper'});
end

function output = empty_paired_table()
output = table(strings(0, 1), strings(0, 1), strings(0, 1), ...
    strings(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), 'VariableNames', {'ReferenceMethod', ...
    'CandidateMethod', 'Metric', 'DifferenceDirection', 'N', ...
    'MeanDifference', 'CI95Lower', 'CI95Upper'});
end

function [mean_value, half_width, n] = interval_summary(values)
values = values(isfinite(values));
n = numel(values);
if n == 0
    mean_value = NaN;
    half_width = NaN;
elseif n == 1
    mean_value = values;
    half_width = NaN;
else
    mean_value = mean(values);
    half_width = tinv(0.975, n - 1) * std(values, 0) / sqrt(n);
end
end

function write_text(path_value, value)
file_id = fopen(path_value, 'w');
if file_id < 0
    error('run_lorenz96_dynamics_benchmark:FileOpenFailed', ...
        'Cannot write %s.', path_value);
end
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id, '%s\n', char(value));
end

function hash = sha256_file(path_value)
file_id = fopen(path_value, 'rb');
if file_id < 0
    error('run_lorenz96_dynamics_benchmark:FileOpenFailed', ...
        'Cannot read %s.', path_value);
end
cleanup = onCleanup(@() fclose(file_id));
digest = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(file_id, 8 * 1024 * 1024, '*uint8');
    if isempty(bytes)
        break;
    end
    digest.update(typecast(bytes, 'int8'));
end
raw = typecast(digest.digest(), 'uint8');
hash = lower(join(compose("%02x", raw), ""));
end
