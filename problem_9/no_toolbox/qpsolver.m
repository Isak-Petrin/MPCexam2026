function [x,info] = qpsolver(H,g,l,u,A,bl,bu,xinit) %#ok<INUSD>
% Same interface as problem_7/qpsolver.m, but without the Optimization Toolbox.
% Used by sim_9_input_constrained.m only if quadprog is not installed.
%
%   min 1/2 x'Hx + g'x   s.t.  l <= x <= u,  bl <= Ax <= bu     (H pos. def.)
%
% Primal-dual interior point method (Mehrotra predictor-corrector) for
% G x + s = h, s >= 0, with multipliers z >= 0. xinit is not used.

n = length(g);  I = eye(n);
G = [I; -I; A; -A];   h = [u; -l; bu; -bl];
G = G(isfinite(h),:); h = h(isfinite(h));              % drop infinite bounds
m = length(h);

x = -H\g;  s = max(h-G*x,1);  z = ones(m,1);
step = @(v,dv) min([1; -v(dv<0)./dv(dv<0)]);           % largest step with v >= 0
tol  = 1e-9;  flag = 0;
for it = 1:100
    rd = H*x + g + G'*z;   rp = G*x + s - h;   mu = s'*z/m;
    if norm(rd,inf) < tol*(1+norm(g,inf)) && norm(rp,inf) < tol*(1+norm(h,inf)) && mu < tol
        flag = 1;  break
    end
    R  = chol(H + G'*((z./s).*G));
    dx = @(rc) R\(R'\(-rd - G'*((z.*rp - rc)./s)));    % rc: residual of s.*z

    rc  = s.*z;                                        % predictor
    d   = dx(rc);  ds = -rp - G*d;  dz = -(rc + z.*ds)./s;
    a   = min(step(s,ds),step(z,dz));
    sig = ((s+a*ds)'*(z+a*dz)/m/mu)^3;

    rc  = s.*z + ds.*dz - sig*mu;                      % corrector
    d   = dx(rc);  ds = -rp - G*d;  dz = -(rc + z.*ds)./s;
    a   = 0.995*min(step(s,ds),step(z,dz));
    x = x + a*d;  s = s + a*ds;  z = z + a*dz;
end
info = struct('fval',0.5*x'*H*x+g'*x, 'exitflag',flag, 'output',it, 'lambda',z);
end
