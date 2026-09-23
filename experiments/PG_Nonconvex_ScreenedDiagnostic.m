function [x, info] = PG_Nonconvex_ScreenedDiagnostic(A, b, mu, penalty, opts)
%PG_NONCONVEX_SCREENEDDIAGNOSTIC Fixed-step threshold-screened diagnostic.
%
% This routine mirrors the fixed-step experiment while replacing the exact
% proximal point by prox_nonconvex_screened_diagnostic.  Outside the
% guaranteed convex scalar regime this update need not be a proximal point;
% consequently the routine does not report a stationarity certificate.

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
    error('PG_Nonconvex_ScreenedDiagnostic expects one right-hand side.');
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
    x = zeros(n,1);
    finalObjective = objective_value(A, b, x, mu, penalty);
    info = struct('iterations', 0, 'converged', true, 'L', 0, ...
        'step', NaN, 'objective', finalObjective, ...
        'relative_change', zeros(0,1), 'last_relative_change', 0, ...
        'last_step_norm', 0, 'final_objective', finalObjective, ...
        'objective_monotone', true, ...
        'stationarity_certificate_available', false);
    return
end
step = opts.step_safety/L;

if opts.store_history
    history = nan(opts.max_iter+1,1);
    history(1) = objective_value(A, b, x, mu, penalty);
    relativeChangeHistory = nan(opts.max_iter,1);
else
    history = [];
    relativeChangeHistory = [];
end

converged = false;
lastRelativeChange = NaN;
lastStepNorm = NaN;
for k = 1:opts.max_iter
    gradient = A'*(A*x-b);
    xNew = prox_nonconvex_screened_diagnostic( ...
        x-step*gradient, step*mu, penalty);
    lastStepNorm = norm(xNew-x);
    lastRelativeChange = lastStepNorm/max(1, norm(x));
    x = xNew;
    if opts.store_history
        history(k+1) = objective_value(A, b, x, mu, penalty);
        relativeChangeHistory(k) = lastRelativeChange;
    end
    if lastRelativeChange <= opts.rel_tol
        converged = true;
        break
    end
end

if opts.store_history
    history = history(1:k+1);
    relativeChangeHistory = relativeChangeHistory(1:k);
    monotonicityTolerance = 1e-11*max(1, max(abs(history)));
    objectiveMonotone = all(diff(history) <= monotonicityTolerance);
else
    objectiveMonotone = NaN;
end
info = struct('iterations', k, 'converged', converged, 'L', L, ...
    'step', step, 'objective', history, ...
    'relative_change', relativeChangeHistory, ...
    'last_relative_change', lastRelativeChange, ...
    'last_step_norm', lastStepNorm, ...
    'final_objective', objective_value(A, b, x, mu, penalty), ...
    'objective_monotone', objectiveMonotone, ...
    'stationarity_certificate_available', false);
end

function value = objective_value(A, b, x, mu, penalty)
residual = A*x-b;
value = 0.5*(residual'*residual) + ...
    mu*nonconvex_penalty_value(x, penalty);
end
