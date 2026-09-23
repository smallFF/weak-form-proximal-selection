function [distance, boundary_points] = separatrix_distance_from_grid( ...
    x_grid, v_grid, labels, states)
%SEPARATRIX_DISTANCE_FROM_GRID Distance to opposite-label grid edges.
%
% labels is numel(v_grid)-by-numel(x_grid).  Boundary points are midpoints
% of horizontal or vertical grid edges whose endpoints are assigned to
% opposite nonzero terminal wells.  The distance is consequently an
% explicitly grid-resolution-limited separatrix margin.

arguments
    x_grid (1,:) double
    v_grid (1,:) double
    labels double
    states (2,:) double
end
if ~isequal(size(labels), [numel(v_grid), numel(x_grid)])
    error('separatrix_distance_from_grid:SizeMismatch', ...
        'labels must be numel(v_grid)-by-numel(x_grid).');
end

maximum_edges = numel(v_grid)*(numel(x_grid)-1) + ...
    (numel(v_grid)-1)*numel(x_grid);
boundary_points = zeros(maximum_edges, 2);
boundary_count = 0;
for v_index = 1:numel(v_grid)
    for x_index = 1:numel(x_grid)-1
        if labels(v_index,x_index) * labels(v_index,x_index+1) == -1
            boundary_count = boundary_count + 1;
            boundary_points(boundary_count,:) = [ ...
                mean(x_grid(x_index:x_index+1)), v_grid(v_index)];
        end
    end
end
for v_index = 1:numel(v_grid)-1
    for x_index = 1:numel(x_grid)
        if labels(v_index,x_index) * labels(v_index+1,x_index) == -1
            boundary_count = boundary_count + 1;
            boundary_points(boundary_count,:) = [ ...
                x_grid(x_index), mean(v_grid(v_index:v_index+1))];
        end
    end
end
boundary_points = boundary_points(1:boundary_count,:);
boundary_points = unique(boundary_points, 'rows', 'stable');
if isempty(boundary_points)
    error('separatrix_distance_from_grid:NoBoundary', ...
        'No grid edge connects opposite classified terminal wells.');
end

distance = zeros(1, size(states, 2));
for state_index = 1:size(states, 2)
    offset = boundary_points - states(:,state_index).';
    distance(state_index) = min(hypot(offset(:,1), offset(:,2)));
end
end
