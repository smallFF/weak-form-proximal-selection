function map = divergingMap(n)
%DIVERGINGMAP Return a blue-white-vermillion map centered on zero.

arguments
    n (1,1) double {mustBeInteger, mustBePositive} = 257
end

anchors = [0.085 0.326 0.588; 0.322 0.573 0.784; ...
    0.728 0.845 0.918; 1.000 1.000 1.000; ...
    0.956 0.793 0.678; 0.850 0.430 0.270; 0.651 0.176 0.149];
map = interp1(linspace(0, 1, size(anchors, 1)), anchors, ...
    linspace(0, 1, n), 'pchip');
map = min(max(map, 0), 1);
if mod(n, 2) == 1
    map((n + 1) / 2, :) = [1, 1, 1];
end
end
