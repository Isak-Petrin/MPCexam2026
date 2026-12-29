function [y,C] = FourTankMeasurement(x,p)
% Measurement function y = g(x,p) and its Jacobian C = dg/dx.
% The levels of tank 1 and 2 are measured, h_i = m_i/(rho A_i). x may be
% the plant state (4) or the augmented state [m; F3; F4] (6); C is padded
% with zeros to match.

A   = p(5:8);
rho = p(12);

y = x(1:2)./(rho*A(1:2));
C = [diag(1./(rho*A(1:2))), zeros(2,length(x)-2)];
end
