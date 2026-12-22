function [u,U,g] = UnconstrainedMPCCompute(mpc,x,uprev,R,D,Ubar)
% Online part of the unconstrained MPC: evaluates the optimal control law.
% All variables are deviation variables.
%
% In:  mpc     design from UnconstrainedMPCDesign
%      x       current state estimate x_{k|k}
%      uprev   previous input u_{k-1}
%      R       setpoints r_{k+1..k+N},  nz x N, or nz x 1 (constant over horizon)
%      D       disturbances d_{k..k+N-1}, nd x N, or nd x 1 (constant), default 0
%      Ubar    input targets, nu x N or nu x 1, default 0 (only used if Wu ~= 0)
% Out: u       input to apply now, u_k (nu x 1)
%      U       whole optimal input sequence u_{k..k+N-1} (nu x N)
%      g       gradient of the QP, 1/2 U'HU + g'U
%
% Only the small gains Kx, KR, KD, Ku, Kdu are used for u. The full sequence
% is computed only when it is asked for (for UnconstrainedMPCPredict).

if nargin < 5 || isempty(D),    D    = zeros(mpc.nd,1); end
if nargin < 6 || isempty(Ubar), Ubar = zeros(mpc.nu,1); end

R    = stack(R,   mpc.nz,mpc.N,'R');
D    = stack(D,   mpc.nd,mpc.N,'D');
Ubar = stack(Ubar,mpc.nu,mpc.N,'Ubar');

u = mpc.Kx*x + mpc.KR*R + mpc.KD*D + mpc.Ku*Ubar + mpc.Kdu*uprev;

if nargout > 1
    U = mpc.Lx*x + mpc.LR*R + mpc.LD*D + mpc.Lu*Ubar + mpc.Ldu*uprev;
    U = reshape(U, mpc.nu, mpc.N);
end
if nargout > 2
    g = mpc.Mz*(R - mpc.Phi*x - mpc.Gammad*D) + mpc.Mu*Ubar + mpc.Mdu*uprev;
end
end

function V = stack(V,n,N,name)
% n x 1 (held constant) or n x N  ->  stacked vector (n*N) x 1
if size(V,2) == 1 && N > 1
    V = repmat(V,1,N);
end
if ~isequal(size(V),[n N])
    error('UnconstrainedMPCCompute:size','%s must be %d x 1 or %d x %d.',name,n,n,N);
end
V = V(:);
end
