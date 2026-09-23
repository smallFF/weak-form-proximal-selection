function map = sequentialMap(n, kind)
%SEQUENTIALMAP Return a field or absolute-error sequential palette.

arguments
    n (1,1) double {mustBeInteger, mustBePositive} = 256
    kind (1,1) string {mustBeMember(kind, ["field", "error"])} = "field"
end

switch kind
    case "field"
        anchors = [0.0000 0.1262 0.3015; 0.1636 0.2588 0.4288; ...
            0.3250 0.3776 0.4619; 0.4887 0.4853 0.4710; ...
            0.6503 0.5907 0.4544; 0.8047 0.6990 0.3978; ...
            0.9297 0.8205 0.3138; 0.9957 0.9093 0.2178];
    case "error"
        anchors = [0.0015 0.0005 0.0139; 0.1584 0.0446 0.3290; ...
            0.4204 0.1180 0.5053; 0.6742 0.2039 0.4840; ...
            0.9020 0.3645 0.3965; 0.9867 0.6038 0.4013; ...
            0.9871 0.8570 0.6300; 0.9871 0.9914 0.7495];
end
map = interp1(linspace(0, 1, size(anchors, 1)), anchors, ...
    linspace(0, 1, n), 'pchip');
map = min(max(map, 0), 1);
end
