function output = penalty_family_summary_table(result)
%PENALTY_FAMILY_SUMMARY_TABLE Assemble the paired Table 1 penalty analysis.

config = result.config;
summary_names = string(config.penalty_summary_methods);
all_names = string(config.method_names);
method_index = arrayfun(@(name) find(all_names == name, 1), summary_names);
if any(isempty(method_index))
    error('penalty_family_summary_table:MissingMethod', ...
        'Every penalty_summary_methods entry must appear in method_names.');
end

max_row_index = numel(config.row_counts);
noise_curve_index = find(config.condition_mask(:, max_row_index));
noise_curve_rows = repmat(max_row_index, size(noise_curve_index));
[~, noise_ten_index] = min(abs(config.noise_levels - 0.10));
row_curve_index = find(config.condition_mask(noise_ten_index, :));
row_curve_index(row_curve_index == max_row_index) = [];

condition_noise_index = [noise_curve_index(:); ...
    repmat(noise_ten_index, numel(row_curve_index), 1)];
condition_row_index = [noise_curve_rows(:); row_curve_index(:)];
n_conditions = numel(condition_noise_index);
n_methods = numel(method_index);
condition_slot = repelem((1:n_conditions).', n_methods);
method_slot = repmat((1:n_methods).', n_conditions, 1);

n_rows = numel(condition_slot);
exact_support = nan(n_rows, 1);
f1 = nan(n_rows, 1);
coefficient_error = nan(n_rows, 1);
solver_time = nan(n_rows, 1);
for row = 1:n_rows
    noise_index = condition_noise_index(condition_slot(row));
    weak_row_index = condition_row_index(condition_slot(row));
    benchmark_method_index = method_index(method_slot(row));
    exact_support(row) = result.summary.exact_support.mean( ...
        noise_index, weak_row_index, benchmark_method_index, 1);
    f1(row) = result.summary.f1.mean( ...
        noise_index, weak_row_index, benchmark_method_index, 1);
    coefficient_error(row) = result.summary.coefficient_error.mean( ...
        noise_index, weak_row_index, benchmark_method_index, 1);
    solver_time(row) = result.summary.solver_time.mean( ...
        noise_index, weak_row_index, benchmark_method_index, 1);
end

condition_labels = string(arrayfun(@(noise_fraction, weak_rows) ...
    sprintf('%.0f%% | %d rows', 100 * noise_fraction, weak_rows), ...
    config.noise_levels(condition_noise_index), ...
    config.row_counts(condition_row_index), 'UniformOutput', false));
display_names = benchmark_method_display_names(summary_names);

output = table(reshape(condition_labels(condition_slot), [], 1), ...
    reshape(display_names(method_slot), [], 1), exact_support, f1, ...
    coefficient_error, solver_time, ...
    'VariableNames', {'Condition', 'Method', 'ExactSupportMean', ...
    'F1Mean', 'CoefficientErrorMean', 'SolverTimeMean'});
end
