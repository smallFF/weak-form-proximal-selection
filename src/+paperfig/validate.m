function report = validate(fig)
%VALIDATE Check full-relevant publication figure properties.

arguments
    fig (1,1) matlab.ui.Figure
end

s = paperfig.style();
issues = strings(0, 1);
if ~strcmp(fig.ToolBar, 'none') || ~strcmp(fig.MenuBar, 'none')
    issues(end+1) = "figure toolbar or menu is enabled";
end

widthMm = figureWidthMm(fig);
allowed = [s.Sizes.single.WidthMm, s.Sizes.onehalf.WidthMm, ...
    s.Sizes.double.WidthMm];
if all(abs(widthMm - allowed) > s.Export.WidthToleranceMm)
    issues(end+1) = "figure width is not 90, 140, or 190 mm";
end

fontHandles = findall(fig, '-property', 'FontSize');
for k = 1:numel(fontHandles)
    if fontSizeInPoints(fontHandles(k)) < s.Font.Minimum
        issues(end+1) = sprintf('%s %d font is smaller than 6 pt', ...
            graphicsType(fontHandles(k)), k); %#ok<AGROW>
    end
end

axesHandles = findall(fig, 'Type', 'axes');
for k = 1:numel(axesHandles)
    if strcmp(axesHandles(k).XMinorGrid, 'on') || ...
            strcmp(axesHandles(k).YMinorGrid, 'on') || ...
            strcmp(axesHandles(k).ZMinorGrid, 'on')
        issues(end+1) = "minor grid is enabled"; %#ok<AGROW>
    end
    if isprop(axesHandles(k), 'Colormap')
        currentMap = get(axesHandles(k), 'Colormap');
    else
        currentMap = get(fig, 'Colormap');
    end
    if isequal(round(currentMap, 8), round(jet(size(currentMap, 1)), 8))
        issues(end+1) = "jet colormap is not allowed"; %#ok<AGROW>
    end
end

report = struct('Valid', isempty(issues), ...
    'Issues', unique(issues, 'stable'), 'WidthMm', widthMm);

function value = figureWidthMm(handle)
oldUnits = handle.Units;
cleanup = onCleanup(@() set(handle, 'Units', oldUnits));
handle.Units = 'centimeters';
value = handle.Position(3) * 10;
end

function value = fontSizeInPoints(handle)
if isprop(handle, 'FontUnits')
    oldUnits = handle.FontUnits;
    if ~strcmp(oldUnits, 'points')
        cleanup = onCleanup(@() set(handle, 'FontUnits', oldUnits));
        handle.FontUnits = 'points';
    end
end
value = handle.FontSize;
end

function value = graphicsType(handle)
if isprop(handle, 'Type')
    value = lower(string(handle.Type));
else
    value = lower(string(class(handle)));
end
end
end
