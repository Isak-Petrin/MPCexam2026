function [u0,info] = elmpcCompute(mpc,x0,uprev,D,R,c,rho,umin,umax,dumin,dumax)
% Compute function of the soft linear economic MPC.
% Solves the linear program
%
%   min   [gu; gv]'*[U; V]
%   s.t.  [Umin; 0]  <= [U; V]                    <= [Umax; inf]
%         [bl; Rbar] <= [Psi 0; Gamu I]*[U; V]    <= [bu; inf]
%
% with the non-constant parameters
%   Rbar = R - Phi*x0 - Gamd*D
%   bl   = [dumin + u_{-1}; dumin; ...],  bu = [dumax + u_{-1}; dumax; ...]
%
% Signals are deviation variables around the linearization point.
%   x0     state estimate                 (nx)
%   uprev  previous decision u_{-1}       (nu)
%   D      predicted disturbances         (nd x N)
%   R      predicted lower limit r_k      (ny x N)
%   c      unit costs c_k                 (nu x N)
%   rho    penalty on the slack v_k       (scalar)
% Returns u0 and, in info, the predicted U, Y, V and the Lagrange
% multipliers pi_k of y_k >= r_k - v_k (marginal cost of the limit).

N = mpc.N; nu = mpc.nu; ny = mpc.ny;
nU = nu*N; nV = ny*N;

g    = [c(:); rho*ones(nV,1)];                         % [gu; gv]

Rbar = R(:) - mpc.Phi*x0 - mpc.Gamd*D(:);
bl   = repmat(dumin,N,1);  bl(1:nu) = bl(1:nu) + uprev;
bu   = repmat(dumax,N,1);  bu(1:nu) = bu(1:nu) + uprev;

lb = [repmat(umin,N,1); zeros(nV,1)];
ub = [repmat(umax,N,1); inf(nV,1)];

% linprog wants A*x <= b; the rows with an infinite bound are left out
Psi0 = mpc.Abar(1:nU,:);
GamI = mpc.Abar(nU+1:end,:);
Ain  = [ Psi0; -Psi0; -GamI];
bin  = [ bu;   -bl;   -Rbar];

opts = optimoptions('linprog','Display','off');
[x,fval,exitflag,~,lambda] = linprog(g,Ain,bin,[],[],lb,ub,opts);

if exitflag ~= 1          % cannot happen for consistent bounds: the slacks keep it feasible
    warning('elmpcCompute: linprog exitflag %d, holding the input',exitflag)
    u0 = uprev; info = struct('exitflag',exitflag); return
end

U  = x(1:nU);
u0 = U(1:nu);

info.U  = reshape(U,nu,N);
info.V  = reshape(x(nU+1:end),ny,N);
info.Y  = reshape(mpc.Phi*x0 + mpc.Gamu*U + mpc.Gamd*D(:),ny,N);
info.pi = reshape(lambda.ineqlin(2*nU+1:end),ny,N);    % d(phi)/d(r_k)
info.fval = fval;
info.exitflag = exitflag;
end
