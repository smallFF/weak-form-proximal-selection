function metrics = lorenz96_dynamics_metrics(time, truth, estimate, options)
%LORENZ96_DYNAMICS_METRICS Paired finite-time and statistical diagnostics.

arguments
    time (:,1) double
    truth double
    estimate double
    options.Thresholds (1,:) double = [0.1, 0.3, 0.5]
    options.StatisticsStartTime (1,1) double = time(1)
    options.PdfEdges (1,:) double = linspace(-20, 20, 161)
end

if ~isequal(size(truth), size(estimate)) || size(truth, 1) ~= numel(time)
    error('lorenz96_dynamics_metrics:SizeMismatch', ...
        'Truth and estimate must have one identically sized row per time.');
end
if numel(time) < 2 || any(diff(time) <= 0)
    error('lorenz96_dynamics_metrics:InvalidTime', ...
        'Time must contain at least two strictly increasing samples.');
end
if any(options.Thresholds <= 0) || any(diff(options.PdfEdges) <= 0)
    error('lorenz96_dynamics_metrics:InvalidOptions', ...
        'Thresholds must be positive and PDF edges strictly increasing.');
end

truth_norm = vecnorm(truth, 2, 2);
truth_norm(truth_norm <= eps) = eps;
relative_error = vecnorm(estimate - truth, 2, 2) ./ truth_norm;
relative_error(~isfinite(relative_error)) = Inf;

prediction_horizon = repmat(time(end), size(options.Thresholds));
for index = 1:numel(options.Thresholds)
    crossing = find(relative_error > options.Thresholds(index), 1);
    if ~isempty(crossing)
        prediction_horizon(index) = time(crossing);
    end
end

integration_success = all(isfinite(estimate), 'all');
metrics = struct();
metrics.integration_success = integration_success;
metrics.relative_state_error = relative_error;
metrics.thresholds = options.Thresholds;
metrics.prediction_horizon = prediction_horizon;
metrics.mean_absolute_error = NaN;
metrics.standard_deviation_relative_error = NaN;
metrics.mean_energy_relative_error = NaN;
metrics.adjacent_covariance_absolute_error = NaN;
metrics.pdf_l1_distance = NaN;

statistics_rows = time >= options.StatisticsStartTime;
if ~integration_success || ~any(statistics_rows)
    return;
end

truth_statistics = truth(statistics_rows, :);
estimate_statistics = estimate(statistics_rows, :);
truth_mean = mean(truth_statistics, 'all');
estimate_mean = mean(estimate_statistics, 'all');
metrics.mean_absolute_error = abs(estimate_mean - truth_mean);

truth_std = std(truth_statistics, 0, 'all');
estimate_std = std(estimate_statistics, 0, 'all');
metrics.standard_deviation_relative_error = ...
    abs(estimate_std - truth_std) / max(abs(truth_std), eps);

truth_energy = mean(0.5 * mean(truth_statistics.^2, 2));
estimate_energy = mean(0.5 * mean(estimate_statistics.^2, 2));
metrics.mean_energy_relative_error = ...
    abs(estimate_energy - truth_energy) / max(abs(truth_energy), eps);

truth_covariance = adjacent_covariance(truth_statistics);
estimate_covariance = adjacent_covariance(estimate_statistics);
metrics.adjacent_covariance_absolute_error = ...
    abs(estimate_covariance - truth_covariance);

truth_pdf = histcounts(truth_statistics(:), options.PdfEdges, ...
    'Normalization', 'pdf');
estimate_pdf = histcounts(estimate_statistics(:), options.PdfEdges, ...
    'Normalization', 'pdf');
metrics.pdf_l1_distance = sum(abs(estimate_pdf - truth_pdf) .* ...
    diff(options.PdfEdges));
end

function value = adjacent_covariance(state)
centered = state - mean(state, 'all');
neighbor = circshift(centered, [0, -1]);
value = mean(centered .* neighbor, 'all');
end
