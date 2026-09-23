function metrics = evaluate_sparse_model(xi, xi_true, support_tolerance)
%EVALUATE_SPARSE_MODEL Common coefficient and support-recovery metrics.

if nargin < 3 || isempty(support_tolerance)
    support_tolerance = 1e-3 * max(1, max(abs(xi_true(:))));
end

if ~isequal(size(xi), size(xi_true))
    error('evaluate_sparse_model:SizeMismatch', ...
        'Estimated and reference coefficient arrays must have identical sizes.');
end
if any(~isfinite(xi(:))) || any(~isfinite(xi_true(:)))
    error('evaluate_sparse_model:NonfiniteInput', ...
        'Coefficient arrays must contain only finite values.');
end

truth = abs(xi_true) > support_tolerance;
estimate = abs(xi) > support_tolerance;
tp = nnz(truth & estimate);
fp = nnz(~truth & estimate);
fn = nnz(truth & ~estimate);
tn = nnz(~truth & ~estimate);

precision = tp/max(tp+fp,1);
recall = tp/max(tp+fn,1);
if precision+recall == 0
    f1 = 0;
else
    f1 = 2*precision*recall/(precision+recall);
end

metrics = struct();
metrics.tp = tp;
metrics.fp = fp;
metrics.fn = fn;
metrics.tn = tn;
metrics.precision = precision;
metrics.recall = recall;
metrics.f1 = f1;
metrics.exact_support = isequal(truth, estimate);
metrics.coefficient_error = norm(xi-xi_true, 'fro') / ...
    max(norm(xi_true, 'fro'), eps);
metrics.support_tolerance = support_tolerance;
end
