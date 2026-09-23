function indices = paired_row_indices(total_rows, requested_rows, seed)
%PAIRED_ROW_INDICES Reproducible row subset shared by every compared method.

arguments
    total_rows (1,1) double {mustBeInteger, mustBePositive}
    requested_rows (1,1) double {mustBeInteger, mustBePositive}
    seed (1,1) double {mustBeInteger, mustBeNonnegative}
end

if requested_rows > total_rows
    error('paired_row_indices:TooManyRows', ...
        'Requested rows cannot exceed available rows.');
end

stream = RandStream('mt19937ar', 'Seed', seed);
indices = sort(randperm(stream, total_rows, requested_rows)).';
end
