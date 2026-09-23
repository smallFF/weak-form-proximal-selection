function fig = lorenz96_overcomplete_figure(result)
%LORENZ96_OVERCOMPLETE_FIGURE Paired inactive-library stress summary.

fig = paperfig.create('double', 'HeightMm', 150, ...
    'Name', 'Lorenz-96 overcomplete weak-library stress test');
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
ax = [nexttile(layout), nexttile(layout), nexttile(layout), ...
    nexttile(layout)];
handles = plot_metric(ax(1), result, result.summary.f1, ...
    'Support F_1', [0, 1.03], false);
plot_metric(ax(2), result, result.summary.false_positives, ...
    'False-positive terms', [0.1, 2000], true);
plot_metric(ax(3), result, result.summary.coefficient_error, ...
    'Relative coefficient error', [1e-3, 200], true);
plot_convergence(ax(4), result);
paperfig.applyAxes(ax, Grid=true);
paperfig.labelPanels(ax);
lgd = legend(ax(1), handles, ...
    arrayfun(@(degree, terms) sprintf('Degree %d (%d terms)', ...
    degree, terms), result.config.library_degrees, ...
    result.library_term_counts, 'UniformOutput', false), ...
    'Box', 'off', 'FontSize', 7, 'NumColumns', 2);
lgd.Layout.Tile = 'north';
end

function handles = plot_metric(target, result, summary, label, limits, log_scale)
raw_methods = string(result.config.method_names);
methods = benchmark_method_display_names(raw_methods);
n_methods = numel(methods);
x = 1:n_methods;
offset = [-0.12, 0.12];
colors = {'#0072B2', '#D55E00'};
markers = {'o', 'd'};
hold(target, 'on');
handles = gobjects(1, 2);
for degree_index = 1:2
    average = summary.mean(degree_index,:);
    ci95 = summary.ci95(degree_index,:);
    if log_scale
        lower = max(average-ci95, limits(1));
        upper = max(average+ci95, average);
        negative = average-lower;
        positive = upper-average;
    else
        negative = ci95;
        positive = ci95;
    end
    handles(degree_index) = errorbar(target, ...
        x+offset(degree_index), average, negative, positive, ...
        markers{degree_index}, 'Color', colors{degree_index}, ...
        'MarkerFaceColor', 'w', 'LineStyle', 'none', ...
        'LineWidth', 1.1, 'CapSize', 4, ...
        'DisplayName', sprintf('Degree %d (%d terms)', ...
        result.config.library_degrees(degree_index), ...
        result.library_term_counts(degree_index)));

    rates = stopping_criterion_rates(result, degree_index, raw_methods);
    incomplete = isfinite(rates) & rates < 1;
    plot(target, x(incomplete)+offset(degree_index), average(incomplete), ...
        'x', 'Color', [0.15, 0.15, 0.15], 'LineWidth', 1.2, ...
        'MarkerSize', 7, 'HandleVisibility', 'off');
end
xlim(target, [0.55, n_methods+0.45]);
xticks(target, x);
xticklabels(target, short_method_labels(methods));
xtickangle(target, 12);
ylabel(target, label);
if ~isempty(limits), ylim(target, limits); end
if log_scale, set(target, 'YScale', 'log'); end
end

function plot_convergence(target, result)
raw_methods = string(result.config.method_names);
methods = benchmark_method_display_names(raw_methods);
n_methods = numel(methods);
x = 1:n_methods;
offset = [-0.12, 0.12];
colors = {'#0072B2', '#D55E00'};
markers = {'o', 'd'};
hold(target, 'on');
for degree_index = 1:2
    rates = stopping_criterion_rates(result, degree_index, raw_methods);
    applicable = isfinite(rates);
    plot(target, x(applicable)+offset(degree_index), rates(applicable), markers{degree_index}, ...
        'Color', colors{degree_index}, 'MarkerFaceColor', 'w', ...
        'LineStyle', 'none', 'LineWidth', 1.1, 'MarkerSize', 6, ...
        'HandleVisibility', 'off');
end
stls = find(raw_methods == "Weak SINDy", 1);
if ~isempty(stls)
    text(target, stls, 0.08, 'N/A', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Arial', 'FontSize', 7);
end
yline(target, 1, ':', 'Color', [0.35, 0.35, 0.35], ...
    'HandleVisibility', 'off');
xlim(target, [0.55, n_methods+0.45]);
ylim(target, [0, 1.05]);
xticks(target, x);
xticklabels(target, short_method_labels(methods));
xtickangle(target, 12);
ylabel(target, 'Fraction meeting stopping criterion');
end

function rates = stopping_criterion_rates(result, degree_index, raw_methods)
degree = result.config.library_degrees(degree_index);
rows = result.convergence.LibraryDegree == degree;
rates = result.convergence.StateEquationConvergenceRate(rows).';
rates(raw_methods == "Weak SINDy") = NaN;
end

function labels = short_method_labels(methods)
labels = cellstr(methods);
for index = 1:numel(labels)
    labels{index} = strrep(labels{index}, 'WSINDy-', '');
end
end
