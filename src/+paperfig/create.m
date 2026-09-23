function fig = create(sizeName, varargin)
%CREATE Create a publication-sized figure without application chrome.

if ~(ischar(sizeName) || (isstring(sizeName) && isscalar(sizeName)))
    error('paperfig:InvalidSizeName', ...
        'sizeName must be single, onehalf, or double.');
end
sizeName = string(sizeName);
if ~ismember(sizeName, ["single", "onehalf", "double"])
    error('paperfig:InvalidSizeName', ...
        'sizeName must be single, onehalf, or double.');
end

parser = inputParser;
addParameter(parser, 'HeightMm', NaN);
addParameter(parser, 'Name', "Manuscript Figure");
addParameter(parser, 'Visible', "on");
parse(parser, varargin{:});
options = parser.Results;

s = paperfig.style();
sizeSpec = s.Sizes.(char(sizeName));
if ismember('HeightMm', parser.UsingDefaults)
    heightMm = sizeSpec.HeightMm;
else
    heightMm = options.HeightMm;
end
if ~isscalar(heightMm) || ~isnumeric(heightMm) || ...
        ~isfinite(heightMm) || heightMm <= 0
    error('paperfig:InvalidHeightMm', ...
        'HeightMm must be a finite positive scalar.');
end
visible = validatestring(options.Visible, {'on', 'off'}, mfilename, 'Visible');
fig = figure('Name', char(options.Name), 'Color', 'w', ...
    'Units', 'centimeters', ...
    'Position', [2, 2, sizeSpec.WidthMm / 10, heightMm / 10], ...
    'PaperPositionMode', 'auto', 'MenuBar', 'none', 'ToolBar', 'none', ...
    'NumberTitle', 'off', 'Visible', visible);
end
