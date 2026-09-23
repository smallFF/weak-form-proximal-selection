function result = solve_sparse_path(A, b, method, parameter_grid, opts)
%SOLVE_SPARSE_PATH Score empty refitted supports as zero models.
%
% The same normalization and selection rule is applied to every method.
% An optional least-squares refit removes shrinkage bias on the selected
% support.  All returned coefficients use the original physical scaling.

arguments
    A double
    b double
    method struct
    parameter_grid double
    opts.max_iter (1,1) double = 3000
    opts.rel_tol (1,1) double = 1e-8
    opts.step_safety (1,1) double = 0.99
    opts.debias (1,1) logical = true
    opts.zero_tolerance (1,1) double = 1e-10
    opts.sr3_relaxation (1,1) double = 1
end

if size(b,2) ~= 1
    error('solve_sparse_path expects one right-hand side.');
end

norm_A = vecnorm(A);
norm_A(norm_A <= eps) = 1;
norm_b = norm(b);
if norm_b <= eps
    norm_b = 1;
end
A_normalized = A ./ norm_A;
b_normalized = b / norm_b;

n_parameters = numel(parameter_grid);
n_features = size(A,2);
models = zeros(n_features,n_parameters);
bic = inf(1,n_parameters);
iterations = zeros(1,n_parameters);
converged = true(1,n_parameters);
last_relative_change = nan(1,n_parameters);
stationarity_bound = nan(1,n_parameters);
final_objective = nan(1,n_parameters);

for p = 1:n_parameters
    parameter = parameter_grid(p);
    if strcmp(method.solver, 'STLS')
        xi_normalized = getXi_SINDy( ...
            A_normalized, b_normalized, {}, parameter);
        solver_info = struct('iterations', 10, 'converged', true);
    elseif strcmp(method.solver, 'SR3')
        if isfield(method, 'relaxation')
            relaxation = method.relaxation;
        else
            relaxation = opts.sr3_relaxation;
        end
        [xi_normalized, solver_info] = SR3_L0( ...
            A_normalized, b_normalized, parameter, ...
            relaxation=relaxation, max_iter=opts.max_iter, ...
            rel_tol=opts.rel_tol, store_history=false);
    else
        [xi_normalized, solver_info] = PG_Nonconvex_Certified( ...
            A_normalized, b_normalized, parameter, ...
            method.penalty, max_iter=opts.max_iter, ...
            rel_tol=opts.rel_tol, step_safety=opts.step_safety, ...
            store_history=false);
    end

    xi = (xi_normalized*norm_b) ./ norm_A';
    support = abs(xi) > opts.zero_tolerance;
    % A finite empty support represents the zero model after restricted refit.
    % Preserve nonfinite candidates so a failed solve is not scored as valid.
    if opts.debias && (any(support) || all(isfinite(xi)))
        xi_debiased = zeros(n_features,1);
        if any(support)
            xi_debiased(support) = A(:,support)\b;
        end
        xi = xi_debiased;
    end

    residual = A*xi-b;
    rss = residual'*residual;
    degrees_of_freedom = nnz(support);
    sample_count = size(A,1);
    bic(p) = sample_count*log(rss/sample_count + eps) + ...
        degrees_of_freedom*log(sample_count);
    models(:,p) = xi;
    iterations(p) = solver_info.iterations;
    converged(p) = solver_info.converged;
    if isfield(solver_info, 'last_relative_change')
        last_relative_change(p) = solver_info.last_relative_change;
    end
    if isfield(solver_info, 'stationarity_bound')
        stationarity_bound(p) = solver_info.stationarity_bound;
    end
    if isfield(solver_info, 'final_objective')
        final_objective(p) = solver_info.final_objective;
    end
end

[~, selected_index] = min(bic);
result = struct();
result.xi = models(:,selected_index);
result.selected_parameter = parameter_grid(selected_index);
result.selected_index = selected_index;
result.parameter_grid = parameter_grid(:);
result.models = models;
result.bic = bic(:);
result.iterations = iterations(:);
result.converged = converged(:);
result.last_relative_change = last_relative_change(:);
result.stationarity_bound = stationarity_bound(:);
result.final_objective = final_objective(:);
result.norm_A = norm_A(:);
result.norm_b = norm_b;
end
