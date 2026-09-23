function fig = penalty_family_summary_figure(result)
%PENALTY_FAMILY_SUMMARY_FIGURE Compact analysis of the Table 1 penalty family.

analysis = penalty_family_summary_table(result);
config = result.config;
n_methods = numel(config.penalty_summary_methods);
n_conditions = nnz(config.condition_mask);
support_f1 = reshape(analysis.F1Mean, n_methods, n_conditions);
coefficient_error = reshape( ...
    analysis.CoefficientErrorMean, n_methods, n_conditions);
log_error = log10(max(coefficient_error, 1e-12));

condition_labels = reshape(analysis.Condition(1:n_methods:end), 1, []);
method_labels = "PG-" + string(config.penalty_summary_methods);

fig = paperfig.create('double', 'HeightMm', 102, ...
    'Name', 'Paired nonconvex penalty-family analysis');
layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
axes_list = [nexttile(layout), nexttile(layout)];

imagesc(axes_list(1), support_f1, [0, 1]);
colormap(axes_list(1), paperfig.sequentialMap(256, "field"));
support_bar = colorbar(axes_list(1));
support_bar.Label.String = 'Support F1';
support_bar.Label.FontName = 'Arial';
support_bar.Label.FontSize = 7;

imagesc(axes_list(2), log_error);
colormap(axes_list(2), paperfig.sequentialMap(256, "error"));
error_bar = colorbar(axes_list(2));
error_bar.Label.String = 'log_{10} relative coefficient error';
error_bar.Label.FontName = 'Arial';
error_bar.Label.FontSize = 7;

for target = axes_list
    xticks(target, 1:n_conditions);
    xticklabels(target, condition_labels);
    xtickangle(target, 35);
    yticks(target, 1:n_methods);
    yticklabels(target, method_labels);
    xlabel(target, 'Noise level | weak rows');
    xlim(target, [0.5, n_conditions + 0.5]);
    ylim(target, [0.5, n_methods + 0.5]);
end
ylabel(axes_list(1), 'Penalty');
yticklabels(axes_list(2), []);

annotate_cells(axes_list(1), support_f1, "percent");
annotate_cells(axes_list(2), log_error, "log-error");
paperfig.applyAxes(axes_list, 'Grid', false);
panel_labels = paperfig.labelPanels(axes_list);
for index = 1:numel(panel_labels)
    panel_labels(index).Position = [0.01, 1.06, 0];
end
end

function annotate_cells(target, values, kind)
limits = [min(values, [], 'all'), max(values, [], 'all')];
span = max(limits(2) - limits(1), eps);
for row = 1:size(values, 1)
    for column = 1:size(values, 2)
        normalized = (values(row, column) - limits(1)) / span;
        color = [1, 1, 1];
        if normalized > 0.48
            color = [0.08, 0.08, 0.08];
        end
        if kind == "percent"
            label = sprintf('%.0f', 100 * values(row, column));
        else
            label = sprintf('%.2f', values(row, column));
        end
        text(target, column, row, label, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontName', 'Arial', 'FontSize', 6, 'Color', color);
    end
end
end
