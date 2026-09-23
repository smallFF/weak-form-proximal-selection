function refined = refine_duffing_basin_result(result, options)
%REFINE_DUFFING_BASIN_RESULT Recompute only the representative basin grid.
%
% The independent sensor-noise fits and the paired randomized initial-state
% outcomes are reused.  Only the exact and representative identified basin
% geometry is recomputed on a denser phase-plane grid for visualization and
% separatrix-distance evaluation.

arguments
    result (1,1) struct
    options.XCount (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.XCount,3)} = 161
    options.VCount (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.VCount,3)} = 201
end

if mod(options.XCount, 2) == 0 || mod(options.VCount, 2) == 0
    error('refine_duffing_basin_result:EvenGridCount', ...
        'XCount and VCount must be odd so that zero lies on both grids.');
end
required = {'config','representative','double_well'};
missing = required(~isfield(result, required));
if ~isempty(missing)
    error('refine_duffing_basin_result:MissingResultField', ...
        'Missing result fields: %s.', strjoin(missing, ', '));
end
if ~isfield(result.representative, 'xi') || ...
        ~isfield(result.representative, 'charset')
    error('refine_duffing_basin_result:MissingRepresentativeModel', ...
        'The representative coefficient matrix and candidate terms are required.');
end

sourceX = result.config.basin_x_grid;
sourceV = result.config.basin_v_grid;
refined = result;
refined.config.basin_x_grid = linspace( ...
    min(sourceX), max(sourceX), options.XCount);
refined.config.basin_v_grid = linspace( ...
    min(sourceV), max(sourceV), options.VCount);
[x0, v0] = ndgrid(refined.config.basin_x_grid, ...
    refined.config.basin_v_grid);
states = [x0(:).'; v0(:).'];
diagnostic = duffing_double_well_metrics(refined.config, ...
    result.representative.xi, result.representative.charset, states);

refined.double_well.basin_initial_states = states;
refined.double_well.representative = diagnostic;
refined.basin_refinement = struct( ...
    'source_grid_size', [numel(sourceX), numel(sourceV)], ...
    'refined_grid_size', [options.XCount, options.VCount], ...
    'source_x_limits', [min(sourceX), max(sourceX)], ...
    'source_v_limits', [min(sourceV), max(sourceV)], ...
    'replicate_outcomes_reused', true, ...
    'representative_geometry_recomputed', true);
end
