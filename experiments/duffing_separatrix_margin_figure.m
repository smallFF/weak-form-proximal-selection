function fig = duffing_separatrix_margin_figure(analysis)
%DUFFING_SEPARATRIX_MARGIN_FIGURE Initial-condition margin analysis.

fig = paperfig.create('double', 'HeightMm', 92, ...
    'Name', 'Duffing separatrix-margin analysis');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
ax = [nexttile(layout), nexttile(layout)];
plot_geometry(ax(1), analysis);
plot_margin_rates(ax(2), analysis);
paperfig.applyAxes(ax, Grid=true);
grid(ax(1), 'off');
paperfig.labelPanels(ax);
end

function plot_geometry(target, analysis)
config = analysis.config;
imagesc(target, config.basin_x_grid, config.basin_v_grid, ...
    analysis.exact_grid, [-1, 1]);
set(target, 'YDir', 'normal');
style = paperfig.style();
colormap(target, [hex_to_rgb(style.Colors.Blue); 0.9,0.9,0.9; ...
    hex_to_rgb(style.Colors.Vermillion)]);
hold(target, 'on');
plot(target, analysis.boundary_points(:,1), analysis.boundary_points(:,2), ...
    '.', 'Color', '#1A1A1A', 'MarkerSize', 5, ...
    'DisplayName', 'Grid separatrix');
states = analysis.double_well.ensemble_initial_states;
scatter(target, states(1,:), states(2,:), 9, 'o', ...
    'MarkerEdgeColor', '#E6E6E6', 'MarkerFaceColor', 'none', ...
    'LineWidth', 0.45, 'DisplayName', 'Randomized ICs');
mismatch_by_state = accumarray(analysis.source.InitialConditionId, ...
    analysis.source.Mismatch, [size(states,2),1], @any, false);
if any(mismatch_by_state)
    scatter(target, states(1,mismatch_by_state), states(2,mismatch_by_state), ...
        30, 'x', 'MarkerEdgeColor', '#E69F00', 'LineWidth', 1.2, ...
        'DisplayName', 'Mismatch in any trial');
end
xlabel(target, 'Initial displacement, x_0');
ylabel(target, 'Initial velocity, v_0');
legend(target, 'Location', 'southoutside', 'Box', 'off', ...
    'FontSize', 7, 'NumColumns', 3);
end

function plot_margin_rates(target, analysis)
summary = analysis.summary;
valid_bins = summary.StatesPerTrial > 0;
bin_ids = find(valid_bins);
hold(target, 'on');
n_trials = max(analysis.source.Trial);
for output_index = 1:numel(bin_ids)
    bin = bin_ids(output_index);
    rates = nan(n_trials, 1);
    for trial = 1:n_trials
        selected = analysis.source.Trial == trial & ...
            analysis.source.MarginBin == bin & analysis.source.Classified;
        if any(selected)
            rates(trial) = mean(analysis.source.Mismatch(selected));
        end
    end
    finite = isfinite(rates);
    offsets = linspace(-0.09, 0.09, nnz(finite));
    scatter(target, output_index+offsets, rates(finite), 13, ...
        'MarkerFaceColor', '#56B4E9', 'MarkerFaceAlpha', 0.35, ...
        'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
    errorbar(target, output_index, summary.MismatchRateMean(bin), ...
        summary.MismatchRateCI95(bin), 'o', 'Color', '#0072B2', ...
        'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'CapSize', 5, ...
        'HandleVisibility', 'off');
end
xlim(target, [0.55, numel(bin_ids)+0.45]);
xticks(target, 1:numel(bin_ids));
xticklabels(target, summary.BinLabel(bin_ids));
xtickangle(target, 15);
ylabel(target, 'Terminal-well mismatch fraction');
xlabel(target, 'Approximate separatrix margin');
upper = max(summary.MismatchRateMean(valid_bins) + ...
    summary.MismatchRateCI95(valid_bins));
ylim(target, [0, max(0.01, 1.12*upper)]);
if analysis.total_mismatches > 0
    maximum_mismatch_margin = max( ...
        analysis.source.SeparatrixMargin(analysis.source.Mismatch));
    note = sprintf('Maximum mismatch margin = %.3g', ...
        maximum_mismatch_margin);
else
    note = 'No terminal-well mismatches';
end
text(target, 0.98, 0.96, note, ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', 'FontName', 'Arial', 'FontSize', 7);
end

function rgb = hex_to_rgb(value)
value = char(value);
rgb = [hex2dec(value(2:3)), hex2dec(value(4:5)), ...
    hex2dec(value(6:7))] / 255;
end
