function artifacts = reproduce_ks_figure(outputRoot)
%REPRODUCE_KS_FIGURE Render the retained fitting-interval KS field assessment.
% Uses the archived fields, errors, coefficients, spectra and densities.
% No fitting, integration, noise generation or statistical refitting is done.
arguments
    outputRoot (1,1) string
end
packageRoot = setup_paths();
if strlength(outputRoot) == 0 || isfolder(outputRoot) || isfile(outputRoot)
    error('reproduce_ks_figure:NewOutputRequired', ...
        'Choose a new, nonempty output directory.');
end
source = fullfile(packageRoot, 'reference_results', 'pde_examples', ...
    'kuramoto_sivashinsky_source_data.mat');
data = load(source);
required = {'x','t','U_exact','U_id','feature_names','coefficientTruth', ...
    'Xi_final','rel_err_t','k_plot','E_exact','E_id','x_pdf','h_ex','h_id', ...
    'metrics'};
assert(all(isfield(data, required)), 'The KS source data are incomplete.');
assert(isequal(size(data.U_exact), size(data.U_id)) && ...
    all(isfinite(data.U_exact), 'all') && all(isfinite(data.U_id), 'all'), ...
    'KS fields must be finite and use the same grid.');
fig = draw_ks(data);
cleanupFigure = onCleanup(@() close(fig));
report = paperfig.validate(fig);
assert(report.Valid, strjoin(report.Issues, '; '));
mkdir(outputRoot);
artifacts.Pdf = fullfile(outputRoot, 'kuramoto_sivashinsky_reconstruction.pdf');
artifacts.Preview = fullfile(outputRoot, 'kuramoto_sivashinsky_reconstruction.png');
exportgraphics(fig, artifacts.Pdf, 'ContentType', 'vector', ...
    'BackgroundColor', 'white');
exportgraphics(fig, artifacts.Preview, 'Resolution', 180, ...
    'BackgroundColor', 'white');
end

function f = draw_ks(d)
% Exact field mapping from the retained source-data cache, without fitting.
x = d.x; t = d.t;
U_exact_plot = d.U_exact; U_plot = d.U_id;
fieldLimit = max(abs([U_exact_plot(:); U_plot(:)]));
assert(isfinite(fieldLimit) && fieldLimit > 0, 'Invalid field color scale.');
fieldLim = [-fieldLimit, fieldLimit];
fieldMap = paperfig.divergingMap(257);
errorMap = paperfig.sequentialMap(256, 'error');
errorVisual = errorMap(round(0.75 * size(errorMap, 1)), :);
referenceStyle = paperfig.methodStyle("Ground truth");
identifiedStyle = paperfig.methodStyle("Weak SINDy");
f = paperfig.create('double', 'HeightMm', 125, ...
    'Name', 'KS weak-form reintegration', 'Visible', 'off');
layout = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'loose');
ax = gobjects(1, 6);

ax(1) = nexttile(layout);
imagesc(ax(1), t, x, U_exact_plot.');
title(ax(1), 'Reference'); xlabel(ax(1), 'Time'); ylabel(ax(1), 'Space');
clim(ax(1), fieldLim); colormap(ax(1), fieldMap);
ax(2) = nexttile(layout);
imagesc(ax(2), t, x, U_plot.');
title(ax(2), ['Identified (' num2str(d.metrics.NoiseFraction*100) '% noise)']);
xlabel(ax(2), 'Time'); ylabel(ax(2), 'Space');
clim(ax(2), fieldLim); colormap(ax(2), fieldMap);
cb = colorbar(ax(2)); cb.Label.String = 'u'; cb.Label.FontSize = 8;
set(cb, 'FontName', 'Arial', 'FontSize', 7);

ax(3) = nexttile(layout);
plot(ax(3), t, d.rel_err_t, 'Color', errorVisual, ...
    'LineWidth', identifiedStyle.LineWidth);
hold(ax(3), 'on');
yline(ax(3), 0.5, '--', '50% error', 'Color', [0.3 0.3 0.3], ...
    'LineWidth', 1, 'FontSize', 7, 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom');
title(ax(3), 'Relative reintegration error');
xlabel(ax(3), 'Time'); ylabel(ax(3), 'L_2 relative error');
xlim(ax(3), [t(1), t(end)]);
ylim(ax(3), [0, max(0.55, 1.05*max(d.rel_err_t))]);

ax(4) = nexttile(layout);
termIndex = 1:numel(d.feature_names);
plot(ax(4), d.coefficientTruth, termIndex, 'o', ...
    'Color', referenceStyle.Color, 'MarkerFaceColor', 'white', ...
    'MarkerSize', 4.5, 'LineStyle', 'none', 'DisplayName', 'Reference');
hold(ax(4), 'on');
plot(ax(4), d.Xi_final, termIndex, identifiedStyle.Marker, ...
    'Color', identifiedStyle.Color, 'MarkerFaceColor', identifiedStyle.Color, ...
    'MarkerSize', 4.5, 'LineStyle', 'none', 'DisplayName', 'Identified');
xline(ax(4), 0, ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8, ...
    'HandleVisibility', 'off');
title(ax(4), 'Recovered PDE coefficients'); xlabel(ax(4), 'Coefficient');
yticks(ax(4), termIndex); yticklabels(ax(4), d.feature_names);
set(ax(4), 'YDir', 'reverse');
xlim(ax(4), [-1.15, 0.15]); ylim(ax(4), [0.5, 10]);
legend(ax(4), 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);

ax(5) = nexttile(layout);
spectrumFloor = 1e-12 * max([d.E_exact, d.E_id], [], 'all');
referenceMask = isfinite(d.E_exact) & d.E_exact > spectrumFloor;
identifiedMask = isfinite(d.E_id) & d.E_id > spectrumFloor;
% Retain the original relative display floor for log-spectrum visibility.
semilogy(ax(5), d.k_plot(referenceMask), d.E_exact(referenceMask), ...
    'Color', referenceStyle.Color, 'LineStyle', referenceStyle.LineStyle, ...
    'LineWidth', referenceStyle.LineWidth, 'DisplayName', 'Reference');
hold(ax(5), 'on');
semilogy(ax(5), d.k_plot(identifiedMask), d.E_id(identifiedMask), ...
    'Color', identifiedStyle.Color, 'LineStyle', identifiedStyle.LineStyle, ...
    'LineWidth', identifiedStyle.LineWidth, 'DisplayName', 'Identified');
title(ax(5), 'Energy spectrum'); xlabel(ax(5), 'Wavenumber, k');
ylabel(ax(5), 'Energy');
legend(ax(5), 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);
xlim(ax(5), [-numel(x)/4, numel(x)/4]);

ax(6) = nexttile(layout);
plot(ax(6), d.x_pdf, d.h_ex, 'Color', referenceStyle.Color, ...
    'LineStyle', referenceStyle.LineStyle, 'LineWidth', referenceStyle.LineWidth);
hold(ax(6), 'on');
plot(ax(6), d.x_pdf, d.h_id, 'Color', identifiedStyle.Color, ...
    'LineStyle', identifiedStyle.LineStyle, 'LineWidth', identifiedStyle.LineWidth);
title(ax(6), 'Probability density'); xlabel(ax(6), 'u');
ylabel(ax(6), 'Probability density');

paperfig.applyAxes(ax); grid(ax(3:6), 'on');
paperfig.labelPanels(ax, 'XPosition', -0.08, ...
    'YPositions', [1.08, 1.08, 1.08, 1.08, 1.08, 1.08]);
drawnow;
end
