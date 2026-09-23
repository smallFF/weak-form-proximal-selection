function y = prox_nonconvex_screened_diagnostic(v, eta, penalty)
%PROX_NONCONVEX_SCREENED_DIAGNOSTIC Threshold-screened diagnostic update.
%
% This function implements the diagnostic rule
%
%   T_scr(rho,eta) = 0,                                      rho <= eta,
%                    argmin q_eta,rho(s) over positive
%                    stationary candidates only,            rho > eta.
%
% It is intentionally separate from the complete proximal map used for
% manuscript results.  The rule is included only for controlled comparisons
% with complete candidate selection.

if eta < 0
    error('eta must be nonnegative.');
end
supported = {'Log', 'Rat', 'ArcTan', 'S-ArcTan'};
if ~ismember(penalty, supported)
    error('Unsupported diagnostic penalty "%s".', penalty);
end

input_size = size(v);
r = abs(v(:));
y_magnitude = zeros(size(r));
active = r > eta;
if ~any(active)
    y = zeros(input_size);
    return
end

rho = r(active);
switch penalty
    case 'Log'
        discriminant = (rho+1).^2 - 4*eta;
        square_root = sqrt(max(discriminant, 0));
        candidates = [(rho-1+square_root)/2, ...
            (rho-1-square_root)/2];
        candidates(repmat(discriminant < -1e-12, 1, 2)) = NaN;
    case 'Rat'
        candidates = real_cubic_roots( ...
            4-rho, 4*(1-rho), 4*(eta-rho));
    case 'ArcTan'
        candidates = real_cubic_roots( ...
            1-rho, 1-rho, eta-rho);
    case 'S-ArcTan'
        candidates = real_cubic_roots( ...
            -rho, ones(size(rho)), eta-rho);
end

candidates(candidates <= 1e-10) = NaN;
candidates = sort(candidates, 2, 'ascend', 'MissingPlacement', 'last');
objective = 0.5*(candidates-rho).^2 + ...
    eta*penalty_terms(candidates, penalty);
objective(~isfinite(candidates)) = Inf;
[minimum, best_index] = min(objective, [], 2);
if any(~isfinite(minimum))
    error('prox_nonconvex_screened_diagnostic:MissingStationaryPoint', ...
        'The screened rule did not recover a positive stationary point.');
end

tie_tolerance = 1e-12*(1+abs(minimum));
for column = 1:size(candidates, 2)
    tied = abs(objective(:,column)-minimum) <= tie_tolerance;
    best_index(tied) = min(best_index(tied), column);
end
linear_index = sub2ind(size(candidates), ...
    (1:numel(rho))', best_index);
y_magnitude(active) = candidates(linear_index);
y = reshape(sign(v(:)).*y_magnitude, input_size);
end

function roots_out = real_cubic_roots(a, b, c)
% Roots of x^3+a*x^2+b*x+c=0, vectorized over coefficient rows.
a = a(:);
b = b(:);
c = c(:);
p = b-a.^2/3;
q = 2*a.^3/27-a.*b/3+c;
discriminant = (q/2).^2 + (p/3).^3;
scale = 1 + abs(q).^2 + abs(p).^3;
tolerance = 1e-14*scale;
roots_out = nan(numel(a), 3);

one_real = discriminant > tolerance;
sqrt_discriminant = sqrt(max(discriminant(one_real), 0));
roots_out(one_real,1) = ...
    real_cuberoot(-q(one_real)/2 + sqrt_discriminant) + ...
    real_cuberoot(-q(one_real)/2 - sqrt_discriminant) - a(one_real)/3;

three_real = ~one_real & p < -sqrt(eps)*scale.^(1/3);
radius = 2*sqrt(-p(three_real)/3);
argument = -q(three_real) ./ (2*sqrt(-(p(three_real)/3).^3));
angle = acos(max(-1, min(1, argument)));
for root_index = 0:2
    roots_out(three_real,root_index+1) = radius.*cos( ...
        (angle+2*pi*root_index)/3) - a(three_real)/3;
end

degenerate = ~one_real & ~three_real;
roots_out(degenerate,1) = real_cuberoot(-q(degenerate)) - a(degenerate)/3;
end

function value = real_cuberoot(value)
value = sign(value).*abs(value).^(1/3);
end

function terms = penalty_terms(x, penalty)
switch penalty
    case 'Log'
        terms = log1p(x);
    case 'Rat'
        terms = 2*x./(2+x);
    case 'ArcTan'
        terms = (2/sqrt(3))*(atan((2*x+1)/sqrt(3))-pi/6);
    case 'S-ArcTan'
        terms = atan(x);
end
end
