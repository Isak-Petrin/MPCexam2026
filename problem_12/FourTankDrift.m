function [f,A,B,E] = FourTankDrift(x,u,d,p)
% Drift of the Modified Four Tank System with its Jacobians.
%   f = f(x,u,d,p)   same model as QuadrupleTankProcess
%   A = df/dx,  B = df/du,  E = df/dd
% x = [m1..m4] [g], u = [F1;F2], d = [F3;F4] [cm^3/s]
% The Jacobians are used by the CD-EKF, by the economic NMPC and to
% linearise the model.

a     = p(1:4);
At    = p(5:8);
gamma = p(9:10);
g     = p(11);
rho   = p(12);

% Levels. The floor keeps sqrt and its derivative finite if an optimizer
% iterate or a noisy estimate empties a tank.
hfloor = 0.1;                              % [cm]
h    = max(x./(rho*At), hfloor);
qout = a.*sqrt(2*g*h);                     % [cm^3/s]

B = rho*[gamma(1)    0;
         0           gamma(2);
         0           1-gamma(2);
         1-gamma(1)  0];
E = rho*[0 0;
         0 0;
         1 0;
         0 1];

f = B*u + E*d + rho*[qout(3)-qout(1);
                     qout(4)-qout(2);
                    -qout(3);
                    -qout(4)];

if nargout > 1
    % d(rho*qout_i)/dm_i = 1/T_i,  T_i = (A_i/a_i)*sqrt(2*h_i/g)
    Tinv = (a./At).*sqrt(g./(2*h));
    Tinv(x./(rho*At) < hfloor) = 0;        % flat below the floor
    A = [-Tinv(1)  0         Tinv(3)  0;
          0       -Tinv(2)   0        Tinv(4);
          0        0        -Tinv(3)  0;
          0        0         0       -Tinv(4)];
end
end
