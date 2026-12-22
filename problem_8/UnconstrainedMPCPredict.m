function Z = UnconstrainedMPCPredict(mpc,x,U,D)
% Output prediction over the horizon,  Z = Phi x + Gamma U + Gammad D.
% All variables are deviation variables.
%
% In:  mpc   design from UnconstrainedMPCDesign
%      x     current state estimate x_{k|k}
%      U     input sequence u_{k..k+N-1}, nu x N (from UnconstrainedMPCCompute)
%      D     disturbances d_{k..k+N-1}, nd x N, or nd x 1 (constant), default 0
% Out: Z     predicted outputs z_{k+1..k+N}, nz x N
%
% With x = x_{k|k} from the Kalman filter this is the conditional mean of the
% outputs. The noise terms are zero because w_k and v_k are independent and
% zero mean, so w_{k|k} = 0.

if nargin < 4 || isempty(D), D = zeros(mpc.nd,1); end
if size(D,2) == 1, D = repmat(D,1,mpc.N); end

Z = mpc.Phi*x + mpc.Gamma*U(:) + mpc.Gammad*D(:);
Z = reshape(Z, mpc.nz, mpc.N);
end
