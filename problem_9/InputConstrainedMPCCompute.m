function [u,U,info] = InputConstrainedMPCCompute(mpc,x,uprev,R,D)
% Online part of the input constrained MPC: solves
%
%   min 1/2 U'HU + g'U   s.t.  Umin <= U <= Umax,  bl <= Lambda U <= bu
%
% Inputs as in UnconstrainedMPCCompute (deviation variables).
% Out: u     input to apply now, u_k (nu x 1)
%      U     optimal input sequence (nu x N), can be used in UnconstrainedMPCPredict
%      info  output from qpsolver

if nargin < 5, D = []; end

[~,~,g] = UnconstrainedMPCCompute(mpc,x,uprev,R,D);    % same gradient as Problem 8
bl = mpc.dUmin + mpc.I0*uprev;
bu = mpc.dUmax + mpc.I0*uprev;

[U,info] = qpsolver(mpc.H,g,mpc.Umin,mpc.Umax,mpc.Lambda,bl,bu,[]);   % Problem 7
if info.exitflag <= 0
    error('InputConstrainedMPCCompute:qp','QP not solved (exitflag %d).',info.exitflag);
end
U = reshape(U, mpc.nu, mpc.N);
u = U(:,1);
end
