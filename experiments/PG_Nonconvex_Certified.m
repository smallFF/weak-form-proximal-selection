function [x, info] = PG_Nonconvex_Certified(A, b, mu, penalty, opts)
%PG_NONCONVEX_CERTIFIED Monotone proximal gradient for sparse regression.
%
% Solves
%   min_x 0.5*||A*x-b||_2^2 + mu*P(x)
% with a fixed step t=step_safety/L, L=||A||_2^2 and the globally selected
% separable proximal point.  Choosing 0 < step_safety < 1 yields the descent
% inequality stated in the associated manuscript.

arguments
    A double
    b double
    mu (1,1) double {mustBeNonnegative}
    penalty (1,:) char
    opts.max_iter (1,1) double = 3000
    opts.rel_tol (1,1) double = 1e-8
    opts.step_safety (1,1) double = 0.99
    opts.x0 double = []
    opts.store_history (1,1) logical = true
end

if size(b,2) ~= 1
    error('PG_Nonconvex_Certified expects one right-hand side.');
end
if ~(opts.step_safety > 0 && opts.step_safety < 1)
    error('step_safety must lie strictly between zero and one.');
end

n = size(A,2);
if isempty(opts.x0)
    x = zeros(n,1);
else
    x = opts.x0(:);
end

L = norm(A,2)^2;
if L == 0
    % The data-fit term is constant when A is zero.  Every supported
    % nonnegative penalty is minimized at the zero vector, whereas applying
    % a proximal map to x0 would solve a different auxiliary problem.
    x = zeros(n,1);
    info = struct('iterations', 0, 'converged', true, 'L', 0, ...
        'step', NaN, 'objective', objective_value(A,b,x,mu,penalty), ...
        'relative_change', zeros(0,1), 'last_relative_change', 0, ...
        'last_step_norm', 0, 'stationarity_bound', 0, ...
        'final_objective', objective_value(A,b,x,mu,penalty));
    return;
end
step = opts.step_safety/L;

if opts.store_history
    history = nan(opts.max_iter+1,1);
    history(1) = objective_value(A,b,x,mu,penalty);
    relative_change_history = nan(opts.max_iter,1);
else
    history = [];
    relative_change_history = [];
end

converged = false;
last_relative_change = NaN;
last_step_norm = NaN;
for k = 1:opts.max_iter
    gradient = A'*(A*x-b);
    x_new = prox_nonconvex_global(x-step*gradient, step*mu, penalty);

    last_step_norm = norm(x_new-x);
    relative_change = last_step_norm / max(1, norm(x));
    last_relative_change = relative_change;
    x = x_new;
    if opts.store_history
        history(k+1) = objective_value(A,b,x,mu,penalty);
        relative_change_history(k) = relative_change;
    end
    if relative_change <= opts.rel_tol
        converged = true;
        break;
    end
end

if opts.store_history
    history = history(1:k+1);
    relative_change_history = relative_change_history(1:k);
end
info = struct('iterations', k, 'converged', converged, 'L', L, ...
    'step', step, 'objective', history, ...
    'relative_change', relative_change_history, ...
    'last_relative_change', last_relative_change, ...
    'last_step_norm', last_step_norm, ...
    'stationarity_bound', (L+1/step)*last_step_norm, ...
    'final_objective', objective_value(A,b,x,mu,penalty));
end

function value = objective_value(A,b,x,mu,penalty)
residual = A*x-b;
value = 0.5*(residual'*residual) + ...
    mu*nonconvex_penalty_value(x, penalty);
end
