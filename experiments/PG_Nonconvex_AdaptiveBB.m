function [x, info] = PG_Nonconvex_AdaptiveBB(A, b, mu, penalty, opts)
%PG_NONCONVEX_ADAPTIVEBB Proximal gradient with safeguarded BB steps.
%
% Uses the same complete scalar candidate-comparison rule as
% PG_Nonconvex_Certified for each step-dependent proximal subproblem. The
% Barzilai--Borwein inverse step is clipped to
% a fixed interval around the initial Lipschitz-based value. This adaptive
% sequence is a numerical comparison and is not covered by the fixed-step
% convergence result.

arguments
    A double
    b double
    mu (1,1) double {mustBeNonnegative}
    penalty (1,:) char
    opts.max_iter (1,1) double = 3000
    opts.rel_tol (1,1) double = 1e-8
    opts.step_safety (1,1) double = 0.99
    opts.safeguard_ratio (1,1) double = 20
    opts.x0 double = []
    opts.store_history (1,1) logical = true
end

if size(b,2) ~= 1
    error('PG_Nonconvex_AdaptiveBB expects one right-hand side.');
end
if ~(opts.step_safety > 0 && opts.step_safety < 1)
    error('step_safety must lie strictly between zero and one.');
end
if opts.safeguard_ratio <= 1
    error('safeguard_ratio must be greater than one.');
end

n = size(A,2);
if isempty(opts.x0)
    x = zeros(n,1);
else
    x = opts.x0(:);
end

AtA = A' * A;
Atb = A' * b;
L = norm(A,2)^2;
if L == 0
    x = zeros(n,1);
    info = struct('iterations', 0, 'converged', true, 'L', 0, ...
        'objective', objective_value(A,b,x,mu,penalty), ...
        'relative_change', zeros(0,1), 'step_history', zeros(0,1));
    return;
end

inverse_step = L / opts.step_safety;
inverse_step_min = inverse_step / opts.safeguard_ratio;
inverse_step_max = inverse_step * opts.safeguard_ratio;

if opts.store_history
    objective_history = nan(opts.max_iter+1,1);
    objective_history(1) = objective_value(A,b,x,mu,penalty);
    relative_change_history = nan(opts.max_iter,1);
    step_history = nan(opts.max_iter,1);
else
    objective_history = [];
    relative_change_history = [];
    step_history = [];
end

previous_x = [];
converged = false;
for k = 1:opts.max_iter
    if ~isempty(previous_x)
        displacement = x - previous_x;
        gradient_change = AtA * displacement;
        curvature = displacement' * gradient_change;
        displacement_norm_squared = displacement' * displacement;
        gradient_change_norm_squared = gradient_change' * gradient_change;
        scale = sqrt(displacement_norm_squared * gradient_change_norm_squared);
        if curvature > eps * max(1, scale) && ...
                displacement_norm_squared > 0
            bb1 = gradient_change_norm_squared / curvature;
            bb2 = curvature / displacement_norm_squared;
            if isfinite(bb1) && isfinite(bb2) && bb1 > 0 && bb2 > 0
                inverse_step = max(inverse_step_min, ...
                    min([bb1, bb2, inverse_step_max]));
            end
        end
    end

    previous_x = x;
    gradient = AtA * x - Atb;
    step = 1 / inverse_step;
    x_new = prox_nonconvex_global(x-step*gradient, step*mu, penalty);
    relative_change = norm(x_new-x) / max(1, norm(x));
    x = x_new;

    if opts.store_history
        objective_history(k+1) = objective_value(A,b,x,mu,penalty);
        relative_change_history(k) = relative_change;
        step_history(k) = step;
    end
    if relative_change <= opts.rel_tol
        converged = true;
        break;
    end
end

if opts.store_history
    objective_history = objective_history(1:k+1);
    relative_change_history = relative_change_history(1:k);
    step_history = step_history(1:k);
end
info = struct('iterations', k, 'converged', converged, 'L', L, ...
    'objective', objective_history, ...
    'relative_change', relative_change_history, ...
    'step_history', step_history);
end

function value = objective_value(A,b,x,mu,penalty)
residual = A*x-b;
value = 0.5*(residual'*residual) + ...
    mu*nonconvex_penalty_value(x, penalty);
end
