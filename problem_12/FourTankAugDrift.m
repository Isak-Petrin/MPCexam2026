function [f,A] = FourTankAugDrift(~,xa,u,p,lambda,dbar)
% Drift of the control model used by the CD-EKF. The state is augmented
% with the disturbances, xa = [m1..m4; F3; F4], and
%   dm/dt = f(m,u,F3,F4,p)
%   dF_i  = lambda_i (Fbar_i - F_i) dt + sigma_i dw_i,   i = 3,4
% lambda = 0 makes F3, F4 random walks (integrating disturbance model,
% offset-free estimation); lambda > 0 is the mean-reverting form.
%
% In:  xa      [m; d] (6)
%      u       [F1; F2]
%      p       model parameters (12)
%      lambda  reversion rates (2)  [1/s]
%      dbar    mean disturbances (2) [cm^3/s]
% Out: f       drift (6),  A = df/dxa (6x6)

x = xa(1:4);
d = xa(5:6);

[fx,Ax,~,Ex] = FourTankDrift(x,u,d,p);

f = [fx;
     lambda(:).*(dbar(:) - d)];
A = [Ax,          Ex;
     zeros(2,4),  -diag(lambda)];
end
