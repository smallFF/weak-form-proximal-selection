function result = scalar_prox_candidate_analysis(options)
%SCALAR_PROX_CANDIDATE_ANALYSIS Analysis threshold-screened nonconvex prox rules.
%
% The complete rule compares zero with every feasible nonnegative
% stationary point.  The threshold-screened diagnostic returns zero when
% |x| <= eta and otherwise searches only positive stationary points.  A
% positive objective gap therefore records a case in which that diagnostic
% rule discards the global minimizer.  No published-baseline status is
% implied by this diagnostic definition.

arguments
    options.Penalties (1,:) string = ["Log", "Rat", "ArcTan", "S-ArcTan"]
    options.EtaGrid (1,:) double {mustBePositive} = ...
        [linspace(0.01, 0.95, 32), 1, linspace(1.05, 3, 48)]
    options.RhoGrid (1,:) double {mustBeNonnegative} = linspace(0, 4, 121)
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

supported = ["Log", "Rat", "ArcTan", "S-ArcTan"];
if any(~ismember(options.Penalties, supported))
    error('scalar_prox_candidate_analysis:UnsupportedPenalty', ...
        'Penalties must be selected from %s.', strjoin(supported, ', '));
end

penalties = options.Penalties;
eta_grid = unique(options.EtaGrid, 'stable');
rho_grid = unique(options.RhoGrid, 'stable');
n_points = numel(penalties) * numel(eta_grid) * numel(rho_grid);

penalty_column = strings(n_points, 1);
eta_column = zeros(n_points, 1);
rho_column = zeros(n_points, 1);
global_update = zeros(n_points, 1);
screened_update = zeros(n_points, 1);
global_objective = zeros(n_points, 1);
screened_objective = zeros(n_points, 1);

row = 0;
for penalty_index = 1:numel(penalties)
    penalty = penalties(penalty_index);
    for eta = eta_grid
        for rho = rho_grid
            row = row + 1;
            complete = prox_nonconvex_global(rho, eta, char(penalty));
            screened = prox_nonconvex_screened_diagnostic( ...
                rho, eta, char(penalty));
            penalty_column(row) = penalty;
            eta_column(row) = eta;
            rho_column(row) = rho;
            global_update(row) = complete;
            screened_update(row) = screened;
            global_objective(row) = scalar_objective(complete, rho, eta, penalty);
            screened_objective(row) = scalar_objective(screened, rho, eta, penalty);
        end
    end
end

objective_gap = screened_objective - global_objective;
roundoff = 5e-12 * (1 + abs(global_objective));
objective_gap(abs(objective_gap) <= roundoff) = 0;
disagreement = abs(global_update - screened_update) > ...
    1e-9 * (1 + abs(global_update));
normalized_gap = max(objective_gap, 0) ./ (1 + abs(global_objective));

points = table(penalty_column, eta_column, rho_column, global_update, ...
    screened_update, global_objective, screened_objective, objective_gap, ...
    normalized_gap, disagreement, ...
    'VariableNames', {'Penalty', 'Eta', 'Rho', 'GlobalUpdate', ...
    'ScreenedUpdate', 'GlobalObjective', 'ScreenedObjective', ...
    'ObjectiveGap', 'NormalizedObjectiveGap', 'Disagreement'});

summary = summary_table(points, penalties);
result = struct('penalties', penalties, 'eta_grid', eta_grid, ...
    'rho_grid', rho_grid, 'points', points, 'summary', summary, ...
    'artifacts', struct());
if options.WriteArtifacts
    result.artifacts = write_artifacts(result, options.OutputRoot, ...
        options.Overwrite);
end
end

function value = scalar_objective(update, rho, eta, penalty)
value = 0.5 * (update-rho)^2 + eta * ...
    nonconvex_penalty_value(update, char(penalty));
end

function output = summary_table(points, penalties)
n_penalties = numel(penalties);
count = zeros(n_penalties, 1);
rate = zeros(n_penalties, 1);
maximum_gap = zeros(n_penalties, 1);
median_positive_gap = zeros(n_penalties, 1);
convex_point_count = zeros(n_penalties, 1);
convex_disagreement_count = zeros(n_penalties, 1);
convex_disagreement_rate = zeros(n_penalties, 1);
convex_maximum_gap = zeros(n_penalties, 1);
outside_point_count = zeros(n_penalties, 1);
outside_disagreement_count = zeros(n_penalties, 1);
outside_disagreement_rate = zeros(n_penalties, 1);
outside_maximum_gap = zeros(n_penalties, 1);
for index = 1:n_penalties
    selected = points.Penalty == penalties(index);
    gap = points.NormalizedObjectiveGap(selected);
    positive = gap(gap > 0);
    count(index) = nnz(points.Disagreement(selected));
    rate(index) = mean(points.Disagreement(selected));
    maximum_gap(index) = max(gap);
    if isempty(positive)
        median_positive_gap(index) = 0;
    else
        median_positive_gap(index) = median(positive);
    end
    selected_convex = selected & points.Eta <= 1;
    selected_outside = selected & points.Eta > 1;
    convex_point_count(index) = nnz(selected_convex);
    convex_disagreement_count(index) = nnz(points.Disagreement(selected_convex));
    if convex_point_count(index) == 0
        convex_disagreement_rate(index) = NaN;
        convex_maximum_gap(index) = NaN;
    else
        convex_disagreement_rate(index) = ...
            mean(points.Disagreement(selected_convex));
        convex_maximum_gap(index) = ...
            max(points.NormalizedObjectiveGap(selected_convex));
    end
    outside_point_count(index) = nnz(selected_outside);
    outside_disagreement_count(index) = nnz(points.Disagreement(selected_outside));
    if outside_point_count(index) == 0
        outside_disagreement_rate(index) = NaN;
        outside_maximum_gap(index) = NaN;
    else
        outside_disagreement_rate(index) = ...
            mean(points.Disagreement(selected_outside));
        outside_maximum_gap(index) = ...
            max(points.NormalizedObjectiveGap(selected_outside));
    end
end
output = table(penalties(:), count, rate, maximum_gap, ...
    median_positive_gap, convex_point_count, convex_disagreement_count, ...
    convex_disagreement_rate, convex_maximum_gap, outside_point_count, ...
    outside_disagreement_count, outside_disagreement_rate, ...
    outside_maximum_gap, 'VariableNames', {'Penalty', ...
    'DisagreementCount', 'DisagreementRate', 'MaximumNormalizedGap', ...
    'MedianPositiveNormalizedGap', 'ConvexRegimePointCount', ...
    'ConvexRegimeDisagreementCount', 'ConvexRegimeDisagreementRate', ...
    'ConvexRegimeMaximumNormalizedGap', 'OutsideRegimePointCount', ...
    'OutsideRegimeDisagreementCount', 'OutsideRegimeDisagreementRate', ...
    'OutsideRegimeMaximumNormalizedGap'});
end

function artifacts = write_artifacts(result, output_root, overwrite)
benchmark_dir = fileparts(mfilename('fullpath'));
if strlength(output_root) == 0
    output_root = fullfile(benchmark_dir, 'results', ...
        'scalar_proximal_selection', 'full');
end
output_root = char(output_root);
if ~exist(output_root, 'dir'), mkdir(output_root); end
points_path = fullfile(output_root, 'scalar_prox_source_data.csv');
summary_path = fullfile(output_root, 'scalar_prox_summary.csv');
if ~overwrite && (isfile(points_path) || isfile(summary_path))
    error('scalar_prox_candidate_analysis:ArtifactsExist', ...
        'Refusing to overwrite existing scalar analysis artifacts.');
end
writetable(result.points, points_path);
writetable(result.summary, summary_path);
fig = scalar_prox_ambiguity_figure(result);
paths = paperfig.export(fig, 'FIG06_scalar_prox_ambiguity', ...
    Root=fullfile(output_root, 'figures'), Kind="mixed", ...
    Overwrite=overwrite);
close(fig);
artifacts = struct('PointsCsv', points_path, 'SummaryCsv', summary_path, ...
    'FigurePdf', paths.Pdf, 'FigurePreview', paths.Preview, ...
    'FigureTiff', paths.Tiff);
end
