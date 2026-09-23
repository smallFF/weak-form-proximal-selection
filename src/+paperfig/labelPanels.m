function labels = labelPanels(ax, opts)
%LABELPANELS Add stable lowercase manuscript panel labels.

arguments
    ax (1,:) matlab.graphics.axis.Axes
    opts.XPosition (1,1) double = -0.02
    opts.YPositions (1,:) double = 1.02
end

if isscalar(opts.YPositions)
    yPositions = repmat(opts.YPositions, size(ax));
elseif numel(opts.YPositions) == numel(ax)
    yPositions = reshape(opts.YPositions, size(ax));
else
    error('paperfig:labelPanels:InvalidYPositions', ...
        'YPositions must be scalar or match the number of axes.');
end

s = paperfig.style();
letters = char('a' + (0:numel(ax)-1));
labels = gobjects(size(ax));
for k = 1:numel(ax)
    labels(k) = text(ax(k), opts.XPosition, yPositions(k), ...
        ['(' letters(k) ')'], ...
        'Units', 'normalized', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom', 'FontName', s.Font.Name, ...
        'FontSize', s.Font.Panel, 'FontWeight', 'bold', ...
        'Interpreter', 'none', 'Clipping', 'off', ...
        'Tag', 'PaperPanelLabel');
end
end
