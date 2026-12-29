function mpc = InputConstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu,umin,umax,dumin,dumax)
% Design (offline part) of an input constrained MPC. Same objective and model
% as UnconstrainedMPCDesign (Wu = 0), with the constraints (Lecture 7, slide 29)
%
%   umin  <= u_{k+j}              <= umax          j = 0,...,N-1
%   dumin <= u_{k+j} - u_{k+j-1}  <= dumax         j = 0,...,N-1
%
% umin, umax are nu x 1 in DEVIATION variables (physical limit - us).
% dumin, dumax are nu x 1 changes per sample, with dumin <= 0 <= dumax.

mpc = UnconstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu);       % H, Mz, Mdu, Lambda, I0, ...

mpc.Umin  = repmat(umin(:), N,1);   mpc.Umax  = repmat(umax(:), N,1);
mpc.dUmin = repmat(dumin(:),N,1);   mpc.dUmax = repmat(dumax(:),N,1);
end
