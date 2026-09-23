function summary = summarize_binary_replicates(values, trial_dimension)
%SUMMARIZE_BINARY_REPLICATES Wilson interval over independent Bernoulli trials.

arguments
    values double
    trial_dimension (1,1) double {mustBeInteger, mustBePositive}
end

if trial_dimension > ndims(values)
    error('summarize_binary_replicates:InvalidDimension', ...
        'Trial dimension exceeds the number of array dimensions.');
end
finite_values = values(isfinite(values));
if any(finite_values ~= 0 & finite_values ~= 1)
    error('summarize_binary_replicates:NonBinaryInput', ...
        'Finite entries must be zero or one.');
end

n = sum(isfinite(values), trial_dimension);
if any(n(:) ~= 0 & n(:) < 2)
    error('summarize_binary_replicates:TooFewReplicates', ...
        'Every active condition requires at least two independent trials.');
end
p = mean(values, trial_dimension, 'omitnan');
z = 1.96;
denominator = 1 + z^2./n;
center = (p + z^2./(2*n))./denominator;
half_width = z*sqrt(p.*(1-p)./n + z^2./(4*n.^2))./denominator;
lower = max(0, center-half_width);
upper = min(1, center+half_width);
lower(n == 0) = NaN;
upper(n == 0) = NaN;
p(n == 0) = NaN;

summary = struct('n', max(n(:)), 'mean', p, ...
    'lower', lower, 'upper', upper);
end
