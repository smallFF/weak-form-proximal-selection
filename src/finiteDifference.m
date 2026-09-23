function [DX, D2X, T_internal] = finiteDifference(X, T)
%FINITEDIFFERENCE Centered first and second differences on interior samples.

DX = (X(3:end, :) - X(1:end-2, :))./(T(3:end)-T(1:end-2));
D2X = (X(3:end, :) -2*X(2:end-1, :) + X(1:end-2, :)) ./ ((T(3:end)-T(2:end-1)).*(T(2:end-1)-T(1:end-2)));
T_internal = T(2:end-1);
