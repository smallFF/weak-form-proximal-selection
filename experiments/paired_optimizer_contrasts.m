function contrasts = paired_optimizer_contrasts(result, options)
%PAIRED_OPTIMIZER_CONTRASTS Compare optimizers on identical weak problems.

arguments
    result (1,1) struct
    options.ReferenceMethod (1,1) string = "L1"
    options.CandidateMethod (1,1) string = "ArcTan"
end

config = result.config;
methods = string(config.method_names);
reference_index = find(methods == options.ReferenceMethod, 1);
candidate_index = find(methods == options.CandidateMethod, 1);
if isempty(reference_index) || isempty(candidate_index)
    error('paired_optimizer_contrasts:MissingMethod', ...
        'Both reference and candidate methods must be present.');
end

row_index = numel(config.row_counts);
noise_indices = find(config.noise_levels > 0 & ...
    config.condition_mask(:, row_index).');
n_rows = numel(noise_indices);
noise_fraction = nan(n_rows, 1);
weak_rows = repmat(config.row_counts(row_index), n_rows, 1);
n = zeros(n_rows, 1);
f1_mean = nan(n_rows, 1);
f1_lower = nan(n_rows, 1);
f1_upper = nan(n_rows, 1);
error_mean = nan(n_rows, 1);
error_lower = nan(n_rows, 1);
error_upper = nan(n_rows, 1);

for output_index = 1:n_rows
    noise_index = noise_indices(output_index);
    noise_fraction(output_index) = config.noise_levels(noise_index);
    f1_gain = squeeze(result.raw.f1(noise_index, row_index, ...
        candidate_index, :) - result.raw.f1(noise_index, row_index, ...
        reference_index, :));
    error_reduction = squeeze(result.raw.coefficient_error( ...
        noise_index, row_index, reference_index, :) - ...
        result.raw.coefficient_error(noise_index, row_index, ...
        candidate_index, :));
    valid = isfinite(f1_gain) & isfinite(error_reduction);
    f1_gain = f1_gain(valid);
    error_reduction = error_reduction(valid);
    n(output_index) = numel(f1_gain);
    [f1_mean(output_index), f1_lower(output_index), ...
        f1_upper(output_index)] = paired_interval(f1_gain);
    [error_mean(output_index), error_lower(output_index), ...
        error_upper(output_index)] = paired_interval(error_reduction);
end

reference_label = benchmark_method_display_names(options.ReferenceMethod);
candidate_label = benchmark_method_display_names(options.CandidateMethod);
contrasts = table(noise_fraction, weak_rows, ...
    repmat(reference_label, n_rows, 1), ...
    repmat(candidate_label, n_rows, 1), n, ...
    f1_mean, f1_lower, f1_upper, ...
    error_mean, error_lower, error_upper, ...
    'VariableNames', {'NoiseFraction', 'WeakRows', 'ReferenceMethod', ...
    'CandidateMethod', 'N', 'F1GainMean', 'F1GainCI95Lower', ...
    'F1GainCI95Upper', 'CoefficientErrorReductionMean', ...
    'CoefficientErrorReductionCI95Lower', ...
    'CoefficientErrorReductionCI95Upper'});
end

function [mean_value, lower, upper] = paired_interval(values)
n = numel(values);
if n < 2
    mean_value = NaN;
    lower = NaN;
    upper = NaN;
    return;
end
mean_value = mean(values);
half_width = tinv(0.975, n - 1) * std(values, 0) / sqrt(n);
lower = mean_value - half_width;
upper = mean_value + half_width;
end
