function [estimate, bic, selectedIndex, models] = ...
        refit_sparse_path_by_tolerance(A, b, pathModels, tolerance)
%REFIT_SPARSE_PATH_BY_TOLERANCE Refit and score one stored solver path.

arguments
    A double
    b (:,1) double
    pathModels double
    tolerance (1,1) double {mustBeNonnegative}
end


if size(A, 1) ~= numel(b) || size(A, 2) ~= size(pathModels, 1)
    error('refit_sparse_path_by_tolerance:SizeMismatch', ...
        'A, b, and pathModels must have compatible dimensions.');
end

nParameters = size(pathModels, 2);
models = zeros(size(pathModels));
bic = inf(nParameters, 1);
for parameterIndex = 1:nParameters
    support = abs(pathModels(:, parameterIndex)) > tolerance;
    if any(support)
        models(support, parameterIndex) = A(:, support)\b;
    end
    residual = A*models(:, parameterIndex)-b;
    rss = residual'*residual;
    bic(parameterIndex) = size(A,1)*log(rss/size(A,1)+eps) + ...
        nnz(support)*log(size(A,1));
end
[~, selectedIndex] = min(bic);
estimate = models(:, selectedIndex);
end
