function [xn,Sx,Su] = FourTankRK4(x,u,d,p,Ts,nsub)
% One sampling interval of the nonlinear model with u and d held constant,
% integrated with nsub classical RK4 steps:
%   xn = F(x,u,d)
%   Sx = dF/dx,  Su = dF/du   (exact derivatives of the RK4 map)

h  = Ts/nsub;
nx = length(x);
nu = length(u);

xn = x;
Sx = eye(nx);
Su = zeros(nx,nu);

for i = 1:nsub
    [k1,A1,B] = FourTankDrift(xn,          u,d,p);
    [k2,A2]   = FourTankDrift(xn + h/2*k1, u,d,p);
    [k3,A3]   = FourTankDrift(xn + h/2*k2, u,d,p);
    [k4,A4]   = FourTankDrift(xn + h*k3,   u,d,p);

    % stage derivatives w.r.t. the state at the start of the sub-step
    K1x = A1;                       K1u = B;
    K2x = A2*(eye(nx) + h/2*K1x);   K2u = A2*(h/2*K1u) + B;
    K3x = A3*(eye(nx) + h/2*K2x);   K3u = A3*(h/2*K2u) + B;
    K4x = A4*(eye(nx) + h*K3x);     K4u = A4*(h*K3u)   + B;

    Fx = eye(nx) + h/6*(K1x + 2*K2x + 2*K3x + K4x);
    Fu =           h/6*(K1u + 2*K2u + 2*K3u + K4u);

    xn = xn + h/6*(k1 + 2*k2 + 2*k3 + k4);
    Su = Fx*Su + Fu;                % chain rule over the sub-steps
    Sx = Fx*Sx;
end
end
