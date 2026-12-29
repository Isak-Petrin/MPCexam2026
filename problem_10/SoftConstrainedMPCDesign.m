function mpc = SoftConstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu,umin,umax,dumin,dumax, ...
                                        rmin,rmax,Ws2,Ws1,Wt2,Wt1)
% Design (offline part) of an MPC with input constraints and soft output
% constraints. Notation as in Lecture 7, slides 20-23 and 30-33.
%
%   min  phi = phi_z + phi_du + phi_s + phi_t
%
%   phi_s = 1/2 sum ||Ws2 s_{k+j}||_2^2 + sum ||Ws1 s_{k+j}||_1    j = 1,...,N
%   phi_t = 1/2 sum ||Wt2 t_{k+j}||_2^2 + sum ||Wt1 t_{k+j}||_1    j = 1,...,N
%
%   s.t. umin  <= u_{k+j}             <= umax                      j = 0,...,N-1
%        dumin <= u_{k+j} - u_{k+j-1} <= dumax                     j = 0,...,N-1
%        z_{k+j} >= rmin - s_{k+j},   s_{k+j} >= 0                 j = 1,...,N
%        z_{k+j} <= rmax + t_{k+j},   t_{k+j} >= 0                 j = 1,...,N
%
% phi_z, phi_du and the input constraints are those of Problems 8 and 9.
% With xbar = [Uk; Sk; Tk] this is the QP
%
%   min 1/2 xbar'*Hbar*xbar + gbar'*xbar   s.t.  lbar  <=      xbar <= ubar
%                                                blbar <= Abar*xbar <= bubar
%
% In:  A,...,dumax  as in InputConstrainedMPCDesign (deviation variables)
%      rmin, rmax   nz x 1 output limits in DEVIATION variables (zmin-zs, zmax-zs)
%      Ws2, Ws1     nz x nz weights on the lower slack s (quadratic, linear)
%      Wt2, Wt1     nz x nz weights on the upper slack t (quadratic, linear)
%                   Wx1 diagonal and >= 0. Wx2 nonsingular gives Hbar > 0.
% Out: mpc          design of Problem 9 plus Hs, gs, Ht, gt, Rmin, Rmax and
%                   Hbar, Abar, lbar, ubar (constant over time)

mpc = InputConstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu,umin,umax,dumin,dumax);
n   = N*mpc.nz;                                        % length of Sk and Tk
nU  = N*mpc.nu;                                        % length of Uk

%% Objective of the slack variables (slides 21 and 23)
e  = ones(n,1);
Hs = kron(eye(N),Ws2)'*kron(eye(N),Ws2);   gs = kron(eye(N),Ws1)'*e;
Ht = kron(eye(N),Wt2)'*kron(eye(N),Wt2);   gt = kron(eye(N),Wt1)'*e;

%% Constant part of the QP (slide 33)
I = eye(n);  O = zeros(n);  OU = zeros(nU,n);

mpc.Hbar = [mpc.H  OU  OU;
            OU'    Hs  O ;
            OU'    O   Ht];

mpc.Abar = [mpc.Lambda  OU  OU;
            mpc.Gamma   I   O ;
            mpc.Gamma   O  -I ];

mpc.lbar = [mpc.Umin; zeros(2*n,1)];
mpc.ubar = [mpc.Umax; inf(2*n,1)];

%% Store
mpc.Hs = Hs;  mpc.gs = gs;  mpc.Ht = Ht;  mpc.gt = gt;
mpc.Rmin = repmat(rmin(:),N,1);
mpc.Rmax = repmat(rmax(:),N,1);
end
