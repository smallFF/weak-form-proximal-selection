function spec = methodStyle(name)
%METHODSTYLE Return a stable visual encoding for a named method.

arguments
    name (1,1) string
end

key = lower(regexprep(name, '[^a-zA-Z0-9]+', ''));
styles = containers.Map('KeyType', 'char', 'ValueType', 'any');
styles('groundtruth') = make('#1A1A1A', '-', 'none');
styles('true') = make('#1A1A1A', '-', 'none');
styles('observation') = make('#8C8C8C', 'none', 'o');
styles('standardsindy') = make('#0072B2', '-', 'o');
styles('fdstls') = make('#0072B2', '-', 'o');
styles('l0') = make('#0072B2', '-', 'o');
styles('weaksindy') = make('#E69F00', '--', 's');
styles('wsindystls') = make('#E69F00', '--', 's');
styles('sr3l0') = make('#7E57C2', ':', 'p');
styles('wsindysr3l0') = make('#7E57C2', ':', 'p');
styles('l1') = make('#D55E00', '-.', 'v');
styles('wsindypgl1') = make('#D55E00', '-.', 'v');
styles('reweightedl1') = make('#666666', '-.', 'd');
styles('elasticnet') = make('#999999', ':', '^');
styles('reweightedelasticnet') = make('#4D4D4D', '--', 'v');
styles('proposedlog') = make('#CC79A7', '--', '^');
styles('log') = make('#CC79A7', '--', '^');
styles('wsindypglog') = make('#CC79A7', '--', '^');
styles('proposedrat') = make('#56B4E9', '-.', 'v');
styles('rat') = make('#56B4E9', '-.', 'v');
styles('proposedarctan') = make('#009E73', '-', 'd');
styles('arctan') = make('#009E73', '-', 'd');
styles('wsindypgarctan') = make('#009E73', '-', 'd');
styles('proposedsimparctan') = make('#D55E00', ':', '>');
styles('proposedsimplifiedarctan') = make('#D55E00', ':', '>');
styles('simplifiedarctan') = make('#D55E00', ':', '>');
styles('proposedl12') = make('#332288', '-', 'p');
styles('l12') = make('#332288', '-', 'p');
styles('wsindypgl12') = styles('l12');
styles('wsindypgrat') = styles('rat');
styles('sarctan') = styles('simplifiedarctan');
styles('wsindypgsarctan') = styles('simplifiedarctan');

if isKey(styles, char(key))
    spec = styles(char(key));
else
    warning('paperfig:UnknownMethod', ...
        'Unknown method "%s"; using the deterministic fallback style.', name);
    spec = make('#4D4D4D', '-.', 'x');
end

function value = make(color, lineStyle, marker)
value = struct('Color', color, 'LineStyle', lineStyle, ...
    'Marker', marker, 'LineWidth', paperfig.style().Line.Data, ...
    'MarkerSize', paperfig.style().Line.Marker);
end
end
