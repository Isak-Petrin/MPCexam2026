function [u,Uk,Sk,Tk,info] = SoftConstrainedMPCCompute(mpc,x,uprev,R,D)
% Online part of the MPC with input constraints and soft output constraints.
% Solves the QP of Lecture 7, slide 33, with xbar = [Uk; Sk; Tk].
%
% Inputs as in UnconstrainedMPCCompute (deviation variables), mpc from
% SoftConstrainedMPCDesign.
% Out: u     input to apply now, u_k (nu x 1)
%      Uk    optimal input sequence (nu x N), can be used in UnconstrainedMPCPredict
%      Sk    violation of the lower output limit at k+1..k+N (nz x N)
%      Tk    violation of the upper output limit at k+1..k+N (nz x N)
%      info  output from qpsolver

if nargin < 5 || isempty(D), D = zeros(mpc.nd,1); end
if size(D,2) == 1, D = repmat(D,1,mpc.N); end          % constant over the horizon

%% Part of the QP that changes at every sample
[~,~,g] = UnconstrainedMPCCompute(mpc,x,uprev,R,D);    % same gradient as Problem 8
bk      = mpc.Phi*x + mpc.Gammad*D(:);                 % Zk = Gamma*Uk + bk
infz    = inf(mpc.N*mpc.nz,1);

gbar  = [g; mpc.gs; mpc.gt];
blbar = [mpc.dUmin + mpc.I0*uprev;  mpc.Rmin - bk;  -infz        ];
bubar = [mpc.dUmax + mpc.I0*uprev;  infz;            mpc.Rmax - bk];

%% Solve
[xbar,info] = qpsolver(mpc.Hbar,gbar,mpc.lbar,mpc.ubar,mpc.Abar,blbar,bubar,[]);  % Problem 7
if info.exitflag <= 0
    error('SoftConstrainedMPCCompute:qp','QP not solved (exitflag %d).',info.exitflag);
end

nU = mpc.N*mpc.nu;  n = mpc.N*mpc.nz;
Uk = reshape(xbar(1:nU),        mpc.nu, mpc.N);
Sk = reshape(xbar(nU+(1:n)),    mpc.nz, mpc.N);
Tk = reshape(xbar(nU+n+(1:n)),  mpc.nz, mpc.N);
u  = Uk(:,1);
end
