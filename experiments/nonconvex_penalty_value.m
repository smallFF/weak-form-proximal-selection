function value = nonconvex_penalty_value(x, penalty)
%NONCONVEX_PENALTY_VALUE Evaluate separable sparsity penalties.
%
% Definitions for s >= 0:
%   L0       : 1_{s ~= 0}
%   L1       : s
%   L1/2     : sqrt(s)
%   Log      : log(1+s)
%   Rat      : 2s/(2+s)
%   ArcTan   : integral_0^s 1/(u^2+u+1) du
%   S-ArcTan : atan(s)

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
        terms = 2*s ./ (2+s);
    case 'ArcTan'
        terms = (2/sqrt(3)) * ...
            (atan((2*s+1)/sqrt(3)) - pi/6);
    case 'S-ArcTan'
        terms = atan(s);
    otherwise
        error('Unknown penalty "%s".', penalty);
end
value = sum(terms(:));
end
