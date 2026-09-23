function applyAxes(ax, options)
%APPLYAXES Apply publication typography and axis styling.

arguments
    ax (1,:) matlab.graphics.axis.Axes
    options.Grid (1,1) logical = false
    options.Box (1,1) logical = false
end

s = paperfig.style();
for k = 1:numel(ax)
    set(ax(k), 'FontName', s.Font.Name, 'FontSize', s.Font.Tick, ...
        'LineWidth', s.Line.Axes, 'TickDir', 'out', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', ...
        'GridColor', [0.82, 0.82, 0.82], 'GridAlpha', 0.35, ...
        'Layer', 'top', 'Box', onOff(options.Box));
    grid(ax(k), onOff(options.Grid));
    ax(k).XLabel.FontName = s.Font.Name;
    ax(k).YLabel.FontName = s.Font.Name;
    ax(k).XLabel.FontSize = s.Font.Label;
    ax(k).YLabel.FontSize = s.Font.Label;
end

function value = onOff(tf)
value = 'off';
if tf
    value = 'on';
end
end
end
