function output = run_duffing_basin_refinement(result, options)
%RUN_DUFFING_BASIN_REFINEMENT Create derived high-resolution basin figures.
%
% This postprocessing step reuses the reference coefficient fits and paired
% randomized initial-state outcomes.  It recomputes only the representative
% exact and identified phase-plane basins and the distance to their exact
% separatrix on a denser grid.

arguments
    result (1,1) struct
    options.XCount (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.XCount,3)} = 161
    options.VCount (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.VCount,3)} = 201
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

refined = refine_duffing_basin_result(result, ...
    XCount=options.XCount, VCount=options.VCount);
analysis = duffing_separatrix_margin_analysis(refined, WriteArtifacts=false);
artifacts = struct();
if options.WriteArtifacts
    artifacts = write_artifacts(refined, analysis, ...
        options.OutputRoot, options.Overwrite);
end
output = struct('refined_result', refined, 'analysis', analysis, ...
    'artifacts', artifacts);
end

function artifacts = write_artifacts(refined, analysis, outputRoot, overwrite)
benchmarkDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(benchmarkDir);
if strlength(outputRoot) == 0
    outputRoot = fullfile(projectRoot, 'output', ...
        'duffing_basin_refinement');
end
outputRoot = char(outputRoot);
if ~exist(outputRoot, 'dir'), mkdir(outputRoot); end
matPath = fullfile(outputRoot, 'refined_basin_result.mat');
basinPath = fullfile(outputRoot, 'refined_basin_source_data.csv');
marginPath = fullfile(outputRoot, 'refined_margin_source_data.csv');
summaryPath = fullfile(outputRoot, 'refined_margin_summary.csv');
targets = {matPath, basinPath, marginPath, summaryPath};
if ~overwrite && any(isfile(targets))
    error('run_duffing_basin_refinement:ArtifactsExist', ...
        'Refusing to overwrite existing basin-refinement artifacts.');
end

config = refined.config;
double_well = refined.double_well;
basin_refinement = refined.basin_refinement;
save(matPath, 'config', 'double_well', 'basin_refinement', '-v7.3');
writetable(basin_source_table(refined), basinPath);
writetable(analysis.source, marginPath);
writetable(analysis.summary, summaryPath);

figureRoot = fullfile(outputRoot, 'figures');
mechanicsFigure = duffing_mechanics_benchmark_figure(refined);
mechanicsPaths = paperfig.export(mechanicsFigure, ...
    'FIG14_duffing_mechanics_refined', Root=figureRoot, Kind="mixed", ...
    Overwrite=overwrite);
close(mechanicsFigure);
marginFigure = duffing_separatrix_margin_figure(analysis);
marginPaths = paperfig.export(marginFigure, ...
    'FIG08_duffing_separatrix_margin_refined', Root=figureRoot, ...
    Kind="mixed", Overwrite=overwrite);
close(marginFigure);

artifacts = struct('Mat', matPath, 'BasinSourceCsv', basinPath, ...
    'MarginSourceCsv', marginPath, 'MarginSummaryCsv', summaryPath, ...
    'MechanicsFigurePdf', mechanicsPaths.Pdf, ...
    'MechanicsFigurePreview', mechanicsPaths.Preview, ...
    'MechanicsFigureTiff', mechanicsPaths.Tiff, ...
    'MarginFigurePdf', marginPaths.Pdf, ...
    'MarginFigurePreview', marginPaths.Preview, ...
    'MarginFigureTiff', marginPaths.Tiff);
end

function output = basin_source_table(result)
states = result.double_well.basin_initial_states;
exact = result.double_well.representative.exact_terminal_well(:);
identified = result.double_well.representative.identified_terminal_well(:);
nStates = size(states, 2);
output = table((1:nStates).', states(1,:).', states(2,:).', ...
    exact, identified, exact ~= identified, ...
    'VariableNames', {'InitialConditionId','InitialDisplacement', ...
    'InitialVelocity','ExactTerminalWell','IdentifiedTerminalWell', ...
    'Mismatch'});
end
