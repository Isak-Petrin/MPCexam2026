function [uk,info] = NMPCCompute(nmpc,xhat,dhat,zbar,ukm1,Xg,Ug)
% Compute function of the CasADi multiple-shooting NMPC.
% Sets the parameters of the NLP built by NMPCDesign, solves it with IPOPT
% from the initial guess (Xg, Ug) and returns the first input. The guess
% for the next sample is the shifted solution.
%
% In:  xhat, dhat  filtered state and disturbance from the CD-EKF
%      zbar        targets zbar_{k+1} .. zbar_{k+N}  (2 x N)
%      ukm1        previously applied input
%      Xg, Ug      initial guess (4 x N+1, 2 x N)
% Out: uk          first input u_k
%      info        X, U (solution), Xg, Ug (shifted guess), status, iter

opti = nmpc.opti;
opti.set_value(nmpc.x0,   xhat);
opti.set_value(nmpc.d,    dhat);
opti.set_value(nmpc.zbar, zbar);
opti.set_value(nmpc.ukm1, ukm1);
opti.set_initial(nmpc.X, Xg);
opti.set_initial(nmpc.U, Ug);

sol = opti.solve_limited();          % returns also if IPOPT does not converge

X  = sol.value(nmpc.X);
U  = sol.value(nmpc.U);
st = sol.stats();

uk = min(max(U(:,1), nmpc.umin), nmpc.umax);

info.X      = X;
info.U      = U;
info.Xg     = [X(:,2:end), X(:,end)];
info.Ug     = [U(:,2:end), U(:,end)];
info.status = char(st.return_status);
info.iter   = double(st.iter_count);
info.ok     = logical(st.success);
end
