function nmpc = NMPCDesign(p,Ts,N,M,Q,S,umin,umax)
% Bound-constrained NMPC for the Modified Four Tank System,
% transcribed with direct multiple shooting in CasADi and solved by IPOPT.
%
%   min   1/2 sum_{j=1}^{N} ||z_{k+j} - zbar_{k+j}||_Q^2
%       + 1/2 sum_{j=0}^{N-1} ||u_{k+j} - u_{k+j-1}||_S^2
%   s.t.  x_k = xhat_{k|k}
%         x_{k+j+1} = F(x_{k+j}, u_{k+j}, dhat_{k|k})   RK4, M steps per Ts
%         z_{k+j}   = h(x_{k+j})
%         umin <= u_{k+j} <= umax,   x_{k+j} >= 0
%
% The disturbance estimate dhat_{k|k} from the CD-EKF is held constant over
% the horizon. The problem is built once here; NMPCCompute only updates the
% parameters (xhat, dhat, zbar, u_{k-1}) and the initial guess.
%
% In:  p          model parameters (12)
%      Ts, N, M   sampling time, horizon, RK4 steps per sampling interval
%      Q, S       weights (2x2) on output error and input rate of movement
%      umin, umax input bounds (2)

import casadi.*

nx = 4; nu = 2; nd = 2; nz = 2;

% ---- RK4 integrator over one sampling interval
xs = MX.sym('x',nx); us = MX.sym('u',nu); ds = MX.sym('d',nd);
f  = Function('f',{xs,us,ds},{FourTankDriftSym(xs,us,ds,p)});
dt = Ts/M;
x  = xs;
for j = 1:M
    k1 = f(x,          us, ds);
    k2 = f(x + dt/2*k1, us, ds);
    k3 = f(x + dt/2*k2, us, ds);
    k4 = f(x + dt*k3,   us, ds);
    x  = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end
F = Function('F',{xs,us,ds},{x});

% ---- Multiple-shooting NLP
opti = casadi.Opti();
X    = opti.variable(nx,N+1);       % states x_k .. x_{k+N}
U    = opti.variable(nu,N);         % inputs u_k .. u_{k+N-1}
x0   = opti.parameter(nx,1);        % xhat_{k|k}
d    = opti.parameter(nd,1);        % dhat_{k|k}, constant over the horizon
zbar = opti.parameter(nz,N);        % targets zbar_{k+1} .. zbar_{k+N}
ukm1 = opti.parameter(nu,1);        % previously applied input u_{k-1}

opti.subject_to(X(:,1) == x0);
for j = 1:N
    opti.subject_to(X(:,j+1) == F(X(:,j),U(:,j),d));
end

% ---- Objective
Cz  = [1/(p(12)*p(5)) 0 0 0;
       0 1/(p(12)*p(6)) 0 0];
Z   = Cz*X(:,2:end);
E   = Z - zbar;
DU  = [U(:,1) - ukm1, U(:,2:end) - U(:,1:end-1)];
phi = 0.5*sum(sum(E.*(Q*E))) + 0.5*sum(sum(DU.*(S*DU)));
opti.minimize(phi);

% ---- Bounds
opti.subject_to(repmat(umin,1,N) <= U <= repmat(umax,1,N));
opti.subject_to(X(:) >= 0);

% ---- IPOPT options
p_opts = struct('print_time',false);
s_opts = struct('print_level',0,'sb','yes', ...
                'tol',1e-7,'dual_inf_tol',1e-7,'constr_viol_tol',1e-7, ...
                'acceptable_tol',1e-7,'acceptable_iter',10, ...
                'max_iter',500,'hessian_approximation','exact');
opti.solver('ipopt',p_opts,s_opts);

nmpc = struct('opti',opti,'X',X,'U',U,'x0',x0,'d',d,'zbar',zbar,'ukm1',ukm1, ...
              'F',F,'N',N,'M',M,'Ts',Ts,'Q',Q,'S',S,'umin',umin,'umax',umax, ...
              'nx',nx,'nu',nu);
end
