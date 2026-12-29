function xs = FourTankSteadyState(u,d,p)
% Steady state of the Modified Four Tank System for constant u, d
% (closed form): the outflow
% of each tank equals its inflow and q_i = a_i sqrt(2 g h_i).

a = p(1:4); A = p(5:8); gamma = p(9:10); g = p(11); rho = p(12);

q    = zeros(4,1);
q(3) = (1-gamma(2))*u(2) + d(1);
q(4) = (1-gamma(1))*u(1) + d(2);
q(1) = gamma(1)*u(1) + q(3);
q(2) = gamma(2)*u(2) + q(4);

h  = (q./a).^2/(2*g);
xs = rho*A.*h;
end
