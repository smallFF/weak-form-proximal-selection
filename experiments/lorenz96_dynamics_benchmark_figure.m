function fig = lorenz96_dynamics_benchmark_figure(result)
%LORENZ96_DYNAMICS_BENCHMARK_FIGURE Model-level dynamics comparisons.

config = result.config;
methods = string(config.method_names);
labels = benchmark_method_display_names(methods);
n_methods = numel(methods);
t03_index = find(abs(config.dynamics_thresholds - 0.3) <= ...
    10 * eps, 1);
if isempty(t03_index)
    error('lorenz96_dynamics_benchmark_figure:MissingThreshold', ...
        'The dynamics figure requires the configured 0.3 threshold.');
end
t03 = squeeze(median(result.forecast.prediction_horizon( ...
    :, :, :, t03_index), 3, 'omitnan'));

fig = paperfig.create('double', 'HeightMm', 132, ...
    'Name', 'Lorenz-96 dynamics validation');
layout = tiledlayout(fig, 2, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
axes_handles = [nexttile(layout), nexttile(layout), ...
    nexttile(layout), nexttile(layout)];

plot_models(axes_handles(1), t03, methods, ...
    'Median prediction horizon, T_{0.3}');
plot_models(axes_handles(2), ...
    result.long_time.mean_energy_relative_error, methods, ...
    'Mean-energy relative error');
plot_models(axes_handles(3), result.long_time.pdf_l1_distance, ...
    methods, 'State PDF L_1 distance');
plot_models(axes_handles(4), double(result.long_time.integration_success), ...
    methods, 'Long-integration success');
ylim(axes_handles(4), [-0.05, 1.05]);
yticks(axes_handles(4), [0, 0.5, 1]);

for index = 1:numel(axes_handles)
    xlim(axes_handles(index), [0.5, n_methods + 0.5]);
    xticks(axes_handles(index), 1:n_methods);
    xticklabels(axes_handles(index), labels);
    xtickangle(axes_handles(index), 18);
end
paperfig.applyAxes(axes_handles, 'Grid', true);
paperfig.labelPanels(axes_handles);
end

function plot_models(target, values, methods, y_label)
n_trials = size(values, 1);
hold(target, 'on');
for method_index = 1:numel(methods)
    style = paperfig.methodStyle(methods(method_index));
    valid = isfinite(values(:, method_index));
    if n_trials == 1
        offset = 0;
    else
        offset = linspace(-0.11, 0.11, n_trials).';
    end
    scatter(target, method_index + offset(valid), ...
        values(valid, method_index), 18, style.Marker, ...
        'MarkerEdgeColor', style.Color, ...
        'MarkerFaceColor', style.Color, ...
        'MarkerFaceAlpha', 0.38, 'LineWidth', 0.7);
    sample = values(valid, method_index);
    if isempty(sample)
        continue;
    end
    center = mean(sample);
    if numel(sample) > 1
        half_width = tinv(0.975, numel(sample) - 1) * ...
            std(sample, 0) / sqrt(numel(sample));
    else
        half_width = 0;
    end
    errorbar(target, method_index, center, half_width, ...
        style.Marker, 'Color', style.Color, ...
        'MarkerFaceColor', 'w', 'LineStyle', 'none', ...
        'LineWidth', 1.2, 'CapSize', 5);
end
ylabel(target, y_label);
set(target, 'Tag', matlab.lang.makeValidName(y_label));
end
