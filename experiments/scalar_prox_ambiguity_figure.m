function fig = scalar_prox_ambiguity_figure(result)
%SCALAR_PROX_AMBIGUITY_FIGURE Objective loss from threshold screening.
% Every observation fills its midpoint-bounded cell, clipped to the sampled
% domain. Explicit vector faces preserve nonuniform grid spacing and avoid
% image tiling in PDF readers. No losses are interpolated or recomputed.

penalties = string(result.penalties);
supported = ["Log", "Rat", "ArcTan", "S-ArcTan"];
if numel(penalties) ~= 4 || ~isequal(sort(penalties(:)), sort(supported(:)))
    error('scalar_prox_ambiguity_figure:FourPenaltiesRequired', ...
        'The publication figure requires all four smooth concave penalties.');
end
rho = result.rho_grid(:).';
eta = result.eta_grid(:).';
rhoEdges = cell_edges(rho);
etaEdges = cell_edges(eta);
points = result.points;
pointPenalties = string(points.Penalty);
gridSize = [numel(eta), numel(rho)];
if height(points) ~= 4*prod(gridSize) || ...
        any(~ismember(pointPenalties, penalties)) || ...
        any(~isfinite(points.NormalizedObjectiveGap)) || ...
        any(points.NormalizedObjectiveGap < 0)
    error('scalar_prox_ambiguity_figure:InvalidPoints', ...
        'Four complete grids with finite nonnegative losses are required.');
end
losses = cell(1, 4);
for index = 1:4
    p = points(pointPenalties == penalties(index), :);
    [presentEta, row] = ismember(p.Eta, eta);
    [presentRho, column] = ismember(p.Rho, rho);
    if height(p) ~= prod(gridSize) || ~all(presentEta & presentRho)
        error('scalar_prox_ambiguity_figure:IncompleteGrid', ...
            'Each penalty must contain every declared coordinate pair.');
    end
    slot = sub2ind(gridSize, row, column);
    if numel(unique(slot)) ~= prod(gridSize)
        error('scalar_prox_ambiguity_figure:IncompleteGrid', ...
            'Duplicate or missing scalar observations were found.');
    end
    loss = nan(gridSize);
    loss(slot) = p.NormalizedObjectiveGap;
    losses{index} = loss;
end

[left, bottom] = meshgrid(rhoEdges(1:end-1), etaEdges(1:end-1));
[right, top] = meshgrid(rhoEdges(2:end), etaEdges(2:end));
x = [left(:), right(:), right(:), left(:)].';
y = [bottom(:), bottom(:), top(:), top(:)].';
maximum = max(max(points.NormalizedObjectiveGap), eps);
map = parula(256);
fig = paperfig.create('double', 'HeightMm', 126, ...
    'Name', 'Scalar objective loss from screening');
positions = [0.085, 0.59, 0.355, 0.35; ...
             0.525, 0.59, 0.355, 0.35; ...
             0.085, 0.115, 0.355, 0.35; ...
             0.525, 0.115, 0.355, 0.35];
ax = gobjects(1, 4);
for index = 1:4
    ax(index) = axes(fig, 'Position', positions(index, :), 'Color', map(1, :));
    vertexLoss = repmat(losses{index}(:).', 4, 1);
    patch(ax(index), x, y, vertexLoss, 'FaceColor', 'flat', ...
        'EdgeColor', 'flat', 'LineWidth', 0.3, 'CDataMapping', 'scaled', ...
        'Tag', 'scalar-loss-cells', 'UserData', penalties(index));
    % Same-color subpixel edges close antialiasing seams between faces.
    hold(ax(index), 'on');
    diagonal = [max(rho(1), eta(1)), min(rho(end), eta(end))];
    if diagonal(1) <= diagonal(2)
        plot(ax(index), diagonal, diagonal, '--', ...
            'Color', [0.15, 0.15, 0.15], 'LineWidth', 0.8);
    end
    yline(ax(index), 1, '-.', 'Color', [0.85, 0.85, 0.85], ...
        'LineWidth', 0.8, 'Tag', 'convexity-boundary');
    if index == 1 && eta(1) <= 1 && eta(end) > 1.055
        text(ax(index), rho(1) + 0.02*(rho(end)-rho(1)), 1.055, ...
            '\eta=1: sufficient bound', 'Color', [0.92, 0.92, 0.92], ...
            'FontSize', 6.5, 'VerticalAlignment', 'bottom');
    end
    xlabel(ax(index), 'Input magnitude, \rho=|r|');
    ylabel(ax(index), 'Proximal scale, \eta');
    title(ax(index), penalties(index), 'FontWeight', 'normal', 'FontSize', 8);
    xlim(ax(index), [rho(1), rho(end)]);
    ylim(ax(index), [eta(1), eta(end)]);
    if rho(1) == 0 && rho(end) == 4, xticks(ax(index), 0:0.5:4); end
    if eta(1) == 0.01 && eta(end) == 3, yticks(ax(index), 0.5:0.5:3); end
    clim(ax(index), [0, maximum]);
end
colormap(fig, map);
paperfig.applyAxes(ax, Grid=false);
paperfig.labelPanels(ax, 'XPosition', -0.02, 'YPositions', 1.02);

% A shared scale constructed from vector faces rather than an image colorbar.
barAxes = axes(fig, 'Position', [0.912, 0.115, 0.022, 0.825]);
levelEdges = linspace(0, maximum, size(map, 1) + 1);
bx = repmat([0; 1; 1; 0], 1, size(map, 1));
by = [levelEdges(1:end-1); levelEdges(1:end-1); ...
    levelEdges(2:end); levelEdges(2:end)];
patch(barAxes, bx, by, repmat(permute(map, [3, 1, 2]), 4, 1, 1), ...
    'FaceColor', 'flat', 'EdgeColor', 'flat', 'LineWidth', 0.3);
set(barAxes, 'XLim', [0, 1], 'YLim', [0, maximum], 'XTick', [], ...
    'YAxisLocation', 'right', 'Box', 'on', 'TickDir', 'out', ...
    'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.75, 'Layer', 'top');
if maximum > 0.4 && maximum < 0.5, yticks(barAxes, 0:0.1:0.4); end
ylabel(barAxes, 'Normalized objective loss', 'FontName', 'Arial', 'FontSize', 8);
end

function edges = cell_edges(coordinates)
if numel(coordinates) < 2 || any(~isfinite(coordinates)) || ...
        any(diff(coordinates) <= 0)
    error('scalar_prox_ambiguity_figure:InvalidGrid', ...
        'Each coordinate grid must have at least two finite increasing values.');
end
edges = [coordinates(1), ...
    (coordinates(1:end-1) + coordinates(2:end))/2, coordinates(end)];
end
