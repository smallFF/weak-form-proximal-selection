function y = prox_nonconvex_global(v, eta, penalty)
%PROX_NONCONVEX_GLOBAL Global scalar proximal map for supported penalties.
%
% Computes
%   argmin_y 0.5*|y-v|^2 + eta*phi(|y|)
% componentwise.  For nonconvex penalties every nonnegative stationary
% candidate and the boundary point zero are compared by objective value.
%
% A deterministic smallest-magnitude rule is used when minimizers tie.

if eta < 0
    error('eta must be nonnegative.');
end

r = abs(v(:));
if eta == 0
    y = v;
    return;
end

switch penalty
    case 'L0'
        candidates = [zeros(size(r)), r];
    case 'L1'
        candidates = max(r-eta, 0);
    case 'L1/2'
        z = real_cubic_roots(zeros(size(r)), -r, ...
            repmat(eta/2, size(r)));
        % The substitution s=u^2 is derived with u=sqrt(s)>0.  Negative
        % cubic roots are not stationary candidates for the original
        % scalar problem and must be removed before squaring.
        z(z <= 1e-10) = NaN;
        candidates = [zeros(size(r)), z.^2];
    case 'Log'
        discriminant = (r+1).^2 - 4*eta;
        square_root = sqrt(max(discriminant, 0));
        roots_log = [(r-1+square_root)/2, (r-1-square_root)/2];
        roots_log(repmat(discriminant < -1e-12, 1, 2)) = NaN;
        candidates = [zeros(size(r)), roots_log];
    case 'Rat'
        candidates = [zeros(size(r)), real_cubic_roots( ...
            4-r, 4*(1-r), 4*(eta-r))];
    case 'ArcTan'
        candidates = [zeros(size(r)), real_cubic_roots( ...
            1-r, 1-r, eta-r)];
    case 'S-ArcTan'
        candidates = [zeros(size(r)), real_cubic_roots( ...
            -r, ones(size(r)), eta-r)];
    otherwise
        error('Unknown penalty "%s".', penalty);
end

candidates(candidates < -1e-10) = NaN;
candidates(abs(candidates) <= 1e-10) = 0;
candidates = max(candidates, 0);
candidates = sort(candidates, 2, 'ascend', 'MissingPlacement', 'last');
objective = 0.5*(candidates-r).^2 + eta*penalty_terms(candidates, penalty);
objective(~isfinite(candidates)) = Inf;
[minimum, best_index] = min(objective, [], 2);

% Match the documented deterministic rule at objective ties.
tie_tolerance = 1e-12*(1+abs(minimum));
for column = 1:size(candidates, 2)
    tied = abs(objective(:,column)-minimum) <= tie_tolerance;
    best_index(tied) = min(best_index(tied), column);
end
linear_index = sub2ind(size(candidates), (1:numel(r))', best_index);
best = candidates(linear_index);
y = reshape(sign(v(:)).*best, size(v));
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
roots_out(one_real,1) = real_cuberoot(-q(one_real)/2 + sqrt_discriminant) + ...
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
s = abs(x);
switch penalty
    case 'L0'
        terms = double(s > 0);
    case 'L1'
        terms = s;
    case 'L1/2'
        terms = sqrt(s);
    case 'Log'
        terms = log1p(s);
    case 'Rat'
        terms = 2*s./(2+s);
    case 'ArcTan'
        terms = (2/sqrt(3))*(atan((2*s+1)/sqrt(3))-pi/6);
    case 'S-ArcTan'
        terms = atan(s);
    otherwise
        error('Unknown penalty "%s".', penalty);
end
end
