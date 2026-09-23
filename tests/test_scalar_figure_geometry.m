function tests = test_scalar_figure_geometry
%TEST_SCALAR_FIGURE_GEOMETRY Preserve nonuniform coordinates in vector cells.
tests = functiontests(localfunctions);
end

function setupOnce(~)
packageRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(packageRoot);
setup_paths();
end

function testNonuniformCellsUseActualCoordinatesAndUnsortedRows(testCase)
result = geometryFixture();
fig = scalar_prox_ambiguity_figure(result);
testCase.addTeardown(@() close(fig));
verifyEmpty(testCase, findall(fig, 'Type', 'image'));
cells = findall(fig, 'Tag', 'scalar-loss-cells');
verifyNumElements(testCase, cells, 4);
for index = 1:numel(cells)
    cellPatch = cells(index);
    % Explicit expected boundaries for rho=[0,.2,2,4], eta=[.5,1,2].
    % These asymmetric cells cannot be represented by uniformly spaced imagesc.
    verifyEqual(testCase, cellPatch.XData(:, 1), [0; .1; .1; 0], ...
        'AbsTol', 1e-14);
    verifyEqual(testCase, cellPatch.YData(:, 1), [.5; .5; .75; .75], ...
        'AbsTol', 1e-14);
    verifyEqual(testCase, cellPatch.XData(:, 5), [.1; 1.1; 1.1; .1], ...
        'AbsTol', 1e-14);
    verifyEqual(testCase, cellPatch.YData(:, 5), [.75; .75; 1.5; 1.5], ...
        'AbsTol', 1e-14);
    verifyEqual(testCase, cellPatch.XData(:, end), [3; 4; 4; 3]);
    verifyEqual(testCase, cellPatch.YData(:, end), [1.5; 1.5; 2; 2]);
    penaltyIndex = find(result.penalties == cellPatch.UserData);
    verifyEqual(testCase, cellPatch.CData(:, 5), ...
        repmat(penaltyIndex + 1.2, 4, 1), 'AbsTol', 1e-14);
    verifyEqual(testCase, cellPatch.CData(:, end), repmat(penaltyIndex + 6, 4, 1));
    verifyEqual(testCase, cellPatch.Parent.CLim, [0, 10]);
    verifyTrue(testCase, contains(cellPatch.Parent.XLabel.String, '|r|'));
end
verifyNumElements(testCase, findall(fig, 'Tag', 'convexity-boundary'), 4);
end

function testDuplicateCoordinateCannotSilentlyReplaceMissingCell(testCase)
result = geometryFixture();
result.points(1, :) = result.points(2, :);
verifyError(testCase, @() scalar_prox_ambiguity_figure(result), ...
    'scalar_prox_ambiguity_figure:IncompleteGrid');
end

function result = geometryFixture()
penalties = ["Log", "Rat", "ArcTan", "S-ArcTan"];
[eta, rho] = ndgrid([.5, 1, 2], [0, .2, 2, 4]);
points = table();
for index = 1:4
    block = table(repmat(penalties(index), numel(eta), 1), eta(:), rho(:), ...
        index + eta(:) + rho(:), 'VariableNames', ...
        {'Penalty', 'Eta', 'Rho', 'NormalizedObjectiveGap'});
    points = [points; block]; %#ok<AGROW>
end
result = struct('penalties', penalties, 'rho_grid', [0, .2, 2, 4], ...
    'eta_grid', [.5, 1, 2], 'points', points(end:-1:1, :));
end
