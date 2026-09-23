function result = penalty_proximal_map_figures(options)
%PENALTY_PROXIMAL_MAP_FIGURES Reproduce the supplementary scalar-map figures.

arguments
    options.WriteArtifacts (1,1) logical = false
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
    options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "on"
end

input = linspace(-8, 8, 1601).';
eta = 1;
groups = {{'L0','L1','L1/2'}, {'L0','L1','Log'}, ...
    {'L0','L1','Rat'}, {'L0','L1','ArcTan','S-ArcTan'}};
labels = {{'$\ell_0$','$\ell_1$','$\ell_{1/2}$'}, ...
    {'$\ell_0$','$\ell_1$','Log'}, ...
    {'$\ell_0$','$\ell_1$','Rat'}, ...
    {'$\ell_0$','$\ell_1$','ArcTan','S-ArcTan'}};

penaltyFigure = createFigure("Scalar penalty functions", options.Visible);
proximalFigure = createFigure("Scalar proximal maps", options.Visible);
penaltyAxesAll = gobjects(1, numel(groups));
proximalAxesAll = gobjects(1, numel(groups));
for panel = 1:numel(groups)
    penaltyAxes = nexttile(penaltyFigure.Children, panel);
    proximalAxes = nexttile(proximalFigure.Children, panel);
    penaltyAxesAll(panel) = penaltyAxes;
    proximalAxesAll(panel) = proximalAxes;
    hold(penaltyAxes, 'on');
    hold(proximalAxes, 'on');
    for methodIndex = 1:numel(groups{panel})
        penalty = groups{panel}{methodIndex};
        style = paperfig.methodStyle(string(penalty));
        penaltyValues = arrayfun(@(value) ...
            nonconvex_penalty_value(value, penalty), input);
        plot(penaltyAxes, input, penaltyValues, ...
            'Color', style.Color, 'LineStyle', style.LineStyle, ...
            'LineWidth', style.LineWidth, ...
            'DisplayName', labels{panel}{methodIndex});
        plot(proximalAxes, input, prox_nonconvex_global(input, eta, penalty), ...
            'Color', style.Color, 'LineStyle', style.LineStyle, ...
            'LineWidth', style.LineWidth, ...
            'DisplayName', labels{panel}{methodIndex});
    end
    formatAxes(penaltyAxes, [-8, 8], [0, 8], 'Scalar penalty');
    formatAxes(proximalAxes, [-8, 8], [-10, 10], 'Proximal map');
    legend(penaltyAxes, 'Location', 'north', 'Interpreter', 'latex');
    legend(proximalAxes, 'Location', 'northwest', 'Interpreter', 'latex');
end
paperfig.labelPanels(penaltyAxesAll);
paperfig.labelPanels(proximalAxesAll);

result = struct('input', input, 'eta', eta, ...
    'penalty_figure', penaltyFigure, 'proximal_figure', proximalFigure, ...
    'artifacts', struct());
if options.WriteArtifacts
    result.artifacts = writeArtifacts(result, options.OutputRoot, ...
        options.Overwrite);
end
end

function figureHandle = createFigure(name, visible)
figureHandle = paperfig.create("double", HeightMm=143, Name=name, ...
    Visible=visible);
tiledlayout(figureHandle, 2, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
end

function formatAxes(axesHandle, xLimits, yLimits, yLabel)
paperfig.applyAxes(axesHandle);
xlim(axesHandle, xLimits);
ylim(axesHandle, yLimits);
xlabel(axesHandle, '$x$', 'Interpreter', 'latex');
ylabel(axesHandle, yLabel);
box(axesHandle, 'on');
end

function artifacts = writeArtifacts(result, outputRoot, overwrite)
if strlength(outputRoot) == 0
    error('penalty_proximal_map_figures:OutputRootRequired', ...
        'Select a new output directory when WriteArtifacts is true.');
end
if ~isfolder(outputRoot)
    mkdir(outputRoot);
end
artifacts = struct( ...
    'PenaltyPdf', fullfile(outputRoot, ...
    'comparison-of-different-univariate-penalties.pdf'), ...
    'PenaltyPreview', fullfile(outputRoot, ...
    'comparison-of-different-univariate-penalties.png'), ...
    'ProximalPdf', fullfile(outputRoot, ...
    'proximal-operator-of-different-penalties.pdf'), ...
    'ProximalPreview', fullfile(outputRoot, ...
    'proximal-operator-of-different-penalties.png'));
targets = struct2cell(artifacts);
if ~overwrite && any(cellfun(@isfile, targets))
    error('penalty_proximal_map_figures:ArtifactsExist', ...
        'Refusing to overwrite existing supplementary figures.');
end
penaltyReport = paperfig.validate(result.penalty_figure);
proximalReport = paperfig.validate(result.proximal_figure);
if ~penaltyReport.Valid || ~proximalReport.Valid
    error('penalty_proximal_map_figures:InvalidFigure', ...
        'The supplementary figures do not satisfy the figure checks.');
end
exportgraphics(result.penalty_figure, artifacts.PenaltyPdf, ...
    'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(result.penalty_figure, artifacts.PenaltyPreview, ...
    'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(result.proximal_figure, artifacts.ProximalPdf, ...
    'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(result.proximal_figure, artifacts.ProximalPreview, ...
    'Resolution', 300, 'BackgroundColor', 'white');
end
