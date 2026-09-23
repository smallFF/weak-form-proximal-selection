function summary = summarize_replicates(values, trial_dimension)
%SUMMARIZE_REPLICATES Mean and Student-t CI across true replicates.

arguments
    values double
    trial_dimension (1,1) double {mustBeInteger, mustBePositive}
end

if trial_dimension > ndims(values)
    error('summarize_replicates:InvalidDimension', ...
        'Trial dimension exceeds the number of array dimensions.');
end

n = size(values, trial_dimension);
if n < 2
    error('summarize_replicates:TooFewReplicates', ...
        'At least two independent replicates are required.');
end

summary = struct();
summary.n = n;
summary.mean = mean(values, trial_dimension, 'omitnan');
summary.standard_deviation = std(values, 0, trial_dimension, 'omitnan');
summary.standard_error = summary.standard_deviation / sqrt(n);
summary.ci95 = tinv(0.975, n - 1) * summary.standard_error;
end
