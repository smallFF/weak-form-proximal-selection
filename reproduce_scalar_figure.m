function artifacts = reproduce_scalar_figure(outputRoot)
%REPRODUCE_SCALAR_FIGURE Render manuscript Fig. 1 from retained CSV values.
% Example: reproduce_scalar_figure("local_runs/scalar_figure")
% The complete stored grids are displayed without a new minimization run.

arguments
    outputRoot (1,1) string
end

if strlength(outputRoot) == 0 || isfolder(outputRoot) || isfile(outputRoot)
    error('reproduce_scalar_figure:OutputRootRequired', ...
        'Select a new output directory for the PDF and preview.');
end
artifacts.Pdf = fullfile(outputRoot, 'FIG06_scalar_prox_ambiguity.pdf');
artifacts.Preview = fullfile(outputRoot, 'scalar_prox_ambiguity.png');
if isfile(artifacts.Pdf) || isfile(artifacts.Preview)
    error('reproduce_scalar_figure:ArtifactsExist', ...
        'Refusing to overwrite an existing figure or preview.');
end
packageRoot = fileparts(mfilename('fullpath'));
oldPath = path;
pathCleanup = onCleanup(@() path(oldPath));
setup_paths();
sourceDir = fullfile(packageRoot, 'reference_results', 'scalar_proximal_selection');
points = readtable(fullfile(sourceDir, 'scalar_prox_source_data.csv'), ...
    'TextType', 'string');
summary = readtable(fullfile(sourceDir, 'scalar_prox_summary.csv'), ...
    'TextType', 'string');
penalties = ["Log", "Rat", "ArcTan", "S-ArcTan"];
rho = unique(points.Rho).';
eta = unique(points.Eta).';
expectedEta = [linspace(0.01, 0.95, 32), 1, linspace(1.05, 3, 48)];
assert(numel(rho) == 121 && numel(eta) == 81 && ...
    max(abs(rho - linspace(0, 4, 121))) < 1e-13 && ...
    max(abs(eta - expectedEta)) < 1e-13, 'Unexpected retained scalar grid.');
assert(all(points.NormalizedObjectiveGap(points.Eta <= 1 | ...
    points.Rho > points.Eta) == 0), 'The retained agreement regime is inconsistent.');
for penalty = penalties
    p = points(points.Penalty == penalty, :);
    s = summary(summary.Penalty == penalty, :);
    assert(height(s) == 1 && sum(p.Eta <= 1) == s.ConvexRegimePointCount && ...
        sum(p.Disagreement(p.Eta > 1)) == s.OutsideRegimeDisagreementCount && ...
        abs(max(p.NormalizedObjectiveGap) - s.MaximumNormalizedGap) < 1e-13, ...
        'Retained scalar observations and summary disagree.');
end
result = struct('penalties', penalties, 'rho_grid', rho, ...
    'eta_grid', eta, 'points', points);
fig = scalar_prox_ambiguity_figure(result);
figureCleanup = onCleanup(@() close(fig));
fig.Visible = 'off';
drawnow;
report = paperfig.validate(fig);
assert(report.Valid, strjoin(report.Issues, '; '));
if ~isfolder(outputRoot), mkdir(outputRoot); end
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [19, 12.6], ...
    'PaperPosition', [0, 0, 19, 12.6], 'PaperPositionMode', 'manual');
print(fig, artifacts.Pdf, '-dpdf', '-vector');
exportgraphics(fig, artifacts.Preview, 'Resolution', 200, ...
    'BackgroundColor', 'white');
artifacts.PointCount = height(points);
artifacts.MaximumNormalizedGap = max(points.NormalizedObjectiveGap);
artifacts.Source = fullfile('reference_results', 'scalar_proximal_selection');
end
