function [u, info] = SR3_L0(A, b, lambda, options)
%SR3_L0 Sparse relaxed regularized regression with an L0 penalty.
%
% Solves the alternating-minimization problem
%   0.5*||A*w-b||_2^2 + lambda*||u||_0
%       + 0.5/nu*||w-u||_2^2.
% The returned sparse coefficients are u. This implementation follows the
% standard SR3 splitting and is an external non-convex baseline, not part of
% the convergence claim for PG_Nonconvex_Certified.

arguments
    A double
    b double
    lambda (1,1) double {mustBeNonnegative}
    options.relaxation (1,1) double {mustBePositive} = 1
    options.max_iter (1,1) double {mustBeInteger,mustBePositive} = 1000
    options.rel_tol (1,1) double {mustBePositive} = 1e-8
    options.store_history (1,1) logical = false
end

if size(b,2) ~= 1 || size(A,1) ~= size(b,1)
    error('SR3_L0:DimensionMismatch', ...
        'A and b must define a single compatible regression problem.');
end

nu = options.relaxation;
n_features = size(A,2);
system_matrix = A' * A + eye(n_features) / nu;
rhs_data = A' * b;
decomposition_matrix = decomposition(system_matrix, 'chol');

w = decomposition_matrix \ rhs_data;
u = hard_threshold(w, sqrt(2 * lambda * nu));
if options.store_history
    objective_history = nan(options.max_iter,1);
else
    objective_history = [];
end

converged = false;
relative_change = Inf;
for iteration = 1:options.max_iter
    w_previous = w;
    u_previous = u;
    w = decomposition_matrix \ (rhs_data + u / nu);
    u = hard_threshold(w, sqrt(2 * lambda * nu));

    if options.store_history
        objective_history(iteration) = 0.5 * norm(A*w-b)^2 + ...
            lambda * nnz(u) + 0.5 / nu * norm(w-u)^2;
    end

    relative_change = norm([w-w_previous; u-u_previous]) / ...
        max(1, norm([w_previous; u_previous]));
    if relative_change <= options.rel_tol
        converged = true;
        break;
    end
end

if options.store_history
    objective_history = objective_history(1:iteration);
end
info = struct('iterations', iteration, 'converged', converged, ...
    'relative_change', relative_change, 'dense_coefficients', w, ...
    'objective_history', objective_history, 'relaxation', nu, ...
    'threshold', sqrt(2 * lambda * nu));
end

function value = hard_threshold(value, threshold)
value(abs(value) <= threshold) = 0;
end
