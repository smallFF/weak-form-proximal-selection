function analysis = duffing_separatrix_margin_analysis(result, options)
%DUFFING_SEPARATRIX_MARGIN_ANALYSIS Condition basin agreement on IC margin.
%
% The randomized initial conditions are fixed across identified models, so
% the independent sensor-noise trial remains the unit of replication.

arguments
    result (1,1) struct
    options.BinEdges (1,:) double = [0, 0.075, 0.15, 0.30, 0.60, Inf]
    options.NearMargin (1,1) double {mustBeNonnegative} = 0.15
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end
if numel(options.BinEdges) < 2 || options.BinEdges(1) ~= 0 || ...
        any(diff(options.BinEdges) <= 0)
    error('duffing_separatrix_margin_analysis:InvalidBins', ...
        'BinEdges must begin at zero and increase strictly.');
end

config = result.config;
double_well = result.double_well;
n_x = numel(config.basin_x_grid);
n_v = numel(config.basin_v_grid);
exact_grid = reshape( ...
    double_well.representative.exact_terminal_well, n_x, n_v).';
[margin, boundary_points] = separatrix_distance_from_grid( ...
    config.basin_x_grid, config.basin_v_grid, exact_grid, ...
    double_well.ensemble_initial_states);

n_trials = size(double_well.exact_terminal_well, 1);
n_states = size(double_well.ensemble_initial_states, 2);
[trial_index, state_index] = ndgrid(1:n_trials, 1:n_states);
trial_index = trial_index(:);
state_index = state_index(:);
exact = double_well.exact_terminal_well(:);
identified = double_well.identified_terminal_well(:);
classified = exact ~= 0 & identified ~= 0;
mismatch = classified & exact ~= identified;
margin_long = margin(state_index).';
bin_index = discretize(margin_long, options.BinEdges);
states = double_well.ensemble_initial_states;

source = table(trial_index, state_index, ...
    config.trial_seeds(trial_index).', states(1,state_index).', ...
    states(2,state_index).', margin_long, bin_index, exact, identified, ...
    classified, mismatch, 'VariableNames', {'Trial', 'InitialConditionId', ...
    'NoiseSeed', 'InitialDisplacement', 'InitialVelocity', ...
    'SeparatrixMargin', 'MarginBin', 'ExactTerminalWell', ...
    'IdentifiedTerminalWell', 'Classified', 'Mismatch'});

summary = margin_summary(source, options.BinEdges, n_trials);
total_mismatches = nnz(mismatch);
near_mismatches = nnz(mismatch & margin_long <= options.NearMargin);
if total_mismatches == 0
    near_fraction = NaN;
else
    near_fraction = near_mismatches / total_mismatches;
end
analysis = struct('source', source, 'summary', summary, ...
    'boundary_points', boundary_points, 'exact_grid', exact_grid, ...
    'margin', margin, 'bin_edges', options.BinEdges, ...
    'near_margin', options.NearMargin, ...
    'total_mismatches', total_mismatches, ...
    'near_mismatches', near_mismatches, ...
    'near_mismatch_fraction', near_fraction, 'artifacts', struct(), ...
    'config', config, 'double_well', double_well);
if options.WriteArtifacts
    analysis.artifacts = write_artifacts(analysis, options.OutputRoot, ...
        options.Overwrite);
end
end

function output = margin_summary(source, edges, n_trials)
n_bins = numel(edges)-1;
lower = edges(1:end-1).';
upper = edges(2:end).';
label = strings(n_bins, 1);
center = zeros(n_bins, 1);
states_per_trial = zeros(n_bins, 1);
trials = zeros(n_bins, 1);
mean_rate = nan(n_bins, 1);
ci95 = nan(n_bins, 1);
total_mismatches = zeros(n_bins, 1);
for bin = 1:n_bins
    if isinf(upper(bin))
        width = lower(bin)-lower(max(bin-1,1));
        center(bin) = lower(bin) + max(width, lower(bin)/2);
        label(bin) = sprintf('>= %.3g', lower(bin));
    else
        center(bin) = mean([lower(bin), upper(bin)]);
        label(bin) = sprintf('%.3g--%.3g', lower(bin), upper(bin));
    end
    rates = nan(n_trials, 1);
    counts = zeros(n_trials, 1);
    for trial = 1:n_trials
        selected = source.Trial == trial & source.MarginBin == bin & ...
            source.Classified;
        counts(trial) = nnz(selected);
        if counts(trial) > 0
            rates(trial) = mean(source.Mismatch(selected));
        end
    end
    valid = isfinite(rates);
    trials(bin) = nnz(valid);
    states_per_trial(bin) = round(median(counts(valid)));
    if any(valid)
        mean_rate(bin) = mean(rates(valid));
        if nnz(valid) >= 2
            ci95(bin) = tinv(0.975, nnz(valid) - 1) * ...
                std(rates(valid), 0) / sqrt(nnz(valid));
        end
    end
    total_mismatches(bin) = nnz(source.Mismatch & source.MarginBin == bin);
end
output = table(lower, upper, center, label, states_per_trial, trials, ...
    mean_rate, ci95, total_mismatches, 'VariableNames', {'BinLower', ...
    'BinUpper', 'BinCenter', 'BinLabel', 'StatesPerTrial', 'Trials', ...
    'MismatchRateMean', 'MismatchRateCI95', 'TotalMismatches'});
end

function artifacts = write_artifacts(analysis, output_root, overwrite)
benchmark_dir = fileparts(mfilename('fullpath'));
if strlength(output_root) == 0
    output_root = fullfile(benchmark_dir, 'results', ...
        'duffing_separatrix', 'full');
end
output_root = char(output_root);
if ~exist(output_root, 'dir'), mkdir(output_root); end
source_path = fullfile(output_root, 'margin_source_data.csv');
summary_path = fullfile(output_root, 'margin_summary.csv');
if ~overwrite && (isfile(source_path) || isfile(summary_path))
    error('duffing_separatrix_margin_analysis:ArtifactsExist', ...
        'Refusing to overwrite existing separatrix-margin artifacts.');
end
writetable(analysis.source, source_path);
writetable(analysis.summary, summary_path);
fig = duffing_separatrix_margin_figure(analysis);
paths = paperfig.export(fig, 'FIG08_duffing_separatrix_margin', ...
    Root=fullfile(output_root, 'figures'), Kind="mixed", ...
    Overwrite=overwrite);
close(fig);
artifacts = struct('SourceCsv', source_path, 'SummaryCsv', summary_path, ...
    'FigurePdf', paths.Pdf, 'FigurePreview', paths.Preview, ...
    'FigureTiff', paths.Tiff);
end
