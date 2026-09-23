function [phi, derivatives] = compactPolynomialTestFunction( ...
        grid, halfWidth, spacing, degree, maxOrder)
%COMPACTPOLYNOMIALTESTFUNCTION Exact derivatives of (1-s^2)^degree.
%   The dimensionless coordinate is s = grid/(halfWidth*spacing). Values
%   outside |s| <= 1 are zero. Row k+1 of DERIVATIVES contains the exact
%   physical-coordinate derivative of order k.

if ~isnumeric(grid) || ~isvector(grid) || isempty(grid) || ...
        any(~isfinite(grid), 'all')
    error('compactPolynomialTestFunction:InvalidGrid', ...
        'grid must be a nonempty finite numeric vector.');
end
if ~isnumeric(halfWidth) || ~isscalar(halfWidth) || ...
        ~isfinite(halfWidth) || halfWidth <= 0
    error('compactPolynomialTestFunction:InvalidHalfWidth', ...
        'halfWidth must be a positive finite scalar.');
end
if ~isnumeric(spacing) || ~isscalar(spacing) || ...
        ~isfinite(spacing) || spacing <= 0
    error('compactPolynomialTestFunction:InvalidSpacing', ...
        'spacing must be a positive finite scalar.');
end
if ~isnumeric(degree) || ~isscalar(degree) || ~isfinite(degree) || ...
        degree < 1 || degree ~= floor(degree)
    error('compactPolynomialTestFunction:InvalidDegree', ...
        'degree must be a positive integer.');
end
if ~isnumeric(maxOrder) || ~isscalar(maxOrder) || ...
        ~isfinite(maxOrder) || maxOrder < 0 || ...
        maxOrder ~= floor(maxOrder) || maxOrder > 2 * degree
    error('compactPolynomialTestFunction:InvalidMaxOrder', ...
        'maxOrder must be an integer from zero through 2*degree.');
end

radius = halfWidth * spacing;
scaledGrid = double(grid(:).') / radius;
inside = abs(scaledGrid) <= 1 + 32 * eps;
atBoundary = abs(abs(scaledGrid) - 1) <= 32 * eps;

coefficients = 1;
for factorIndex = 1:degree
    coefficients = conv(coefficients, [-1, 0, 1]);
end

derivatives = zeros(maxOrder + 1, numel(scaledGrid));
derivativeCoefficients = coefficients;
for order = 0:maxOrder
    derivatives(order + 1, inside) = polyval( ...
        derivativeCoefficients, scaledGrid(inside)) / radius^order;
    if order < degree
        derivatives(order + 1, atBoundary) = 0;
    end
    if order < maxOrder
        derivativeCoefficients = polyder(derivativeCoefficients);
    end
end

phi = derivatives(1, :);
end
