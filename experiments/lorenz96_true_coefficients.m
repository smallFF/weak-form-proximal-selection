function xi_true = lorenz96_true_coefficients(charset, state_dimension, forcing)
%LORENZ96_TRUE_COEFFICIENTS Coefficients in the repository polynomial basis.

arguments
    charset cell
    state_dimension (1,1) double {mustBeInteger, mustBePositive}
    forcing (1,1) double
end

xi_true = zeros(numel(charset), state_dimension);
wrapped = @(k) mod(k - 1, state_dimension) + 1;

constant_row = find(strcmp(charset, '1'), 1);
if isempty(constant_row)
    error('lorenz96_true_coefficients:MissingConstant', ...
        'Polynomial library does not contain the constant term.');
end

for equation = 1:state_dimension
    xi_true(constant_row, equation) = forcing;
    xi_true(require_term(charset, sprintf('x%d', equation)), equation) = -1;

    plus_pair = sort([wrapped(equation + 1), wrapped(equation - 1)]);
    minus_pair = sort([wrapped(equation - 2), wrapped(equation - 1)]);
    plus_name = sprintf('x%dx%d', plus_pair(1), plus_pair(2));
    minus_name = sprintf('x%dx%d', minus_pair(1), minus_pair(2));

    xi_true(require_term(charset, plus_name), equation) = ...
        xi_true(require_term(charset, plus_name), equation) + 1;
    xi_true(require_term(charset, minus_name), equation) = ...
        xi_true(require_term(charset, minus_name), equation) - 1;
end
end

function row = require_term(charset, name)
row = find(strcmp(charset, name), 1);
if isempty(row)
    error('lorenz96_true_coefficients:MissingTerm', ...
        'Polynomial library does not contain required term "%s".', name);
end
end
