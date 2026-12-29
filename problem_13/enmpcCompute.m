function [u0,info] = enmpcCompute(nmpc,x0,uprev,d,R,c,rho,umin,umax,dumin,dumax,p,xinit)
% Soft nonlinear economic MPC.
% Same optimal control problem as the linear economic MPC, with the linear
% model replaced by the nonlinear model:
%
%   min   sum_{k=1}^{N} rho*v_k + sum_{k=0}^{N-1} c_k'*u_k
%   s.t.  x_{k+1} = F(x_k,u_k,d)      RK4 of xdot = f(x,u,d,p)
%         y_k = g(x_k,p)
%         umin  <= u_k  <= umax
%         dumin <= du_k <= dumax
%         y_k >= r_k - v_k,   v_k >= 0
%
% Physical variables. The states are eliminated by simulation (single
% shooting), so the decision variables are [U; V] as in the linear case.
% Objective, bounds and rate-of-movement constraints are linear;
% only Y(U) >= R - V is nonlinear. Its gradient comes from
% the RK4 sensitivities (NMPCPredict).
%
% nmpc: N, Ts, nsub, Psi.   xinit: initial guess [U; V] or [].

N  = nmpc.N;
nu = 2; ny = 2;
nU = nu*N; nV = ny*N;

g  = [c(:); rho*ones(nV,1)];                           % [gu; gv]

lb = [repmat(umin,N,1); zeros(nV,1)];
ub = [repmat(umax,N,1); inf(nV,1)];

bl = repmat(dumin,N,1);  bl(1:nu) = bl(1:nu) + uprev;
bu = repmat(dumax,N,1);  bu(1:nu) = bu(1:nu) + uprev;
Ain = [ nmpc.Psi, zeros(nU,nV);
       -nmpc.Psi, zeros(nU,nV)];
bin = [bu; -bl];

if isempty(xinit)
    U0 = repmat(uprev,N,1);
    xinit = [U0; max(R(:) - NMPCPredict(U0,x0,d,p,nmpc), 0)];
end

opts = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'MaxIterations',200,'OptimalityTolerance',1e-6, ...
    'ConstraintTolerance',1e-6,'StepTolerance',1e-9);

obj = @(x) objective(x,g);
con = @(x) outputConstraint(x,x0,d,R(:),p,nmpc);

[x,fval,exitflag,output] = fmincon(obj,xinit,Ain,bin,[],[],lb,ub,con,opts);

U  = x(1:nU);
u0 = U(1:nu);

info.U = reshape(U,nu,N);
info.V = reshape(x(nU+1:end),ny,N);
info.Y = reshape(NMPCPredict(U,x0,d,p,nmpc),ny,N);
info.x = x;
info.fval = fval;
info.exitflag = exitflag;
info.iterations = output.iterations;
end

function [phi,dphi] = objective(x,g)
% phi = [gu; gv]'*[U; V]
    phi  = g'*x;
    dphi = g;
end

function [cin,ceq,dcin,dceq] = outputConstraint(x,x0,d,R,p,nmpc)
% cin = R - V - Y(U) <= 0
    nU = 2*nmpc.N;
    U  = x(1:nU);
    V  = x(nU+1:end);

    if nargout > 2
        [Y,dYdU] = NMPCPredict(U,x0,d,p,nmpc);
        dcin = [-dYdU'; -eye(nU)];       % one column per constraint
        dceq = [];
    else
        Y = NMPCPredict(U,x0,d,p,nmpc);
    end
    cin = R - V - Y;
    ceq = [];
end
