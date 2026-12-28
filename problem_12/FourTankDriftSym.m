function f = FourTankDriftSym(x,u,d,p)
% Drift f(x,u,d,p) of the Modified Four Tank System written without
% indexed assignment, so it evaluates both on doubles and on CasADi
% symbols (MX/SX). Same equations as QuadrupleTankProcess.
% x = [m1..m4] [g], u = [F1;F2], d = [F3;F4] [cm^3/s]

a     = p(1:4);
A     = p(5:8);
gamma = p(9:10);
g     = p(11);
rho   = p(12);

h    = x./(rho*A);                 % levels [cm]
qout = a.*sqrt(2*g*h);             % outflows [cm^3/s]
qin  = [gamma(1)*u(1)        + qout(3);
        gamma(2)*u(2)        + qout(4);
        (1-gamma(2))*u(2)    + d(1);
        (1-gamma(1))*u(1)    + d(2)];

f = rho*(qin - qout);
end
