function [xkp1k,Pkp1k] = CDEKFPredictionERK1(driftFun,diffusionFun,tspan,dt,xkk,Pkk,uk)
% Time update (one-step prediction) of the continuous-discrete extended
% Kalman filter.
%
% For the SDE  dx = f(t,x,u) dt + sigma(t,x,u) dw  with u held constant
% (ZOH) on [t_k, t_k+1], the mean and covariance equations
%   dx/dt = f(t,x,u)
%   dP/dt = A(t) P + P A(t)' + sigma sigma',   A = df/dx
% are integrated from x_{k|k}, P_{k|k} with explicit Euler steps of size dt
% (see the loop for the positive semidefinite form of the covariance step).
%
% In:  driftFun      [f,A]  = driftFun(t,x,u)
%      diffusionFun  sigma  = diffusionFun(t,x,u)
%      tspan         [t_k, t_k+1]
%      dt            Euler step size, (t_k+1 - t_k)/dt must be an integer
%      xkk, Pkk      filtered state and covariance x_{k|k}, P_{k|k}
%      uk            input on [t_k, t_k+1]
% Out: xkp1k, Pkp1k  one-step prediction x_{k+1|k}, P_{k+1|k}

N  = round((tspan(end) - tspan(1))/dt);
tn = tspan(1);
xn = xkk;
Pn = Pkk;

for i = 1:N
    [fn,An] = driftFun(tn,xn,uk);
    Gn      = diffusionFun(tn,xn,uk);

    tn = tn + dt;
    xn = xn + fn*dt;
    % Explicit Euler step of dP/dt, written as Phi*P*Phi' + G*G'*dt with
    % Phi = I + A*dt. It equals P + (A*P + P*A' + G*G')*dt up to the
    % O(dt^2) term A*P*A'*dt^2 and, unlike that form, keeps P positive
    % semidefinite when P is nearly singular (e.g. after the update of a
    % large initial covariance).
    Phi = eye(length(xn)) + An*dt;
    Pn  = Phi*Pn*Phi' + Gn*Gn'*dt;
end

xkp1k = xn;
Pkp1k = (Pn + Pn')/2;
end
