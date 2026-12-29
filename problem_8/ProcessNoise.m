function [w,n] = ProcessNoise(D,Nt,Ts)
% Process noise for a design D from sim_8_2_mpc_design.m, by D.noise:
%
%   'piecewise' (Problem 2.2): F3, F4 constant over each sample
%        n = d_k - ds ~ N(0,Rdd), 2 x Nt                    w_k = Ed n_k
%   'sde'       (Problem 2.3): Brownian motion on F3, F4, simulated in substeps
%        n = Brownian increments, 2 x nsub x Nt             w_k ~ N(0,Qd)
%
% w is the noise in the states of D:  x_{k+1} = Ad x_k + Bd u_k + Ed dstep_k + w_k.
% n is used for the nonlinear process in Problem 11.

if strcmp(D.noise,'piecewise')
    n = chol(D.Rdd,'lower')*randn(2,Nt);
    w = D.Ed*n;
else
    nsub = 100;  dt = Ts/nsub;                         % as in Problem 6.3
    n  = sqrt(dt)*randn(2,nsub,Nt);
    Af = expm(D.Ac*dt);
    w  = zeros(size(D.Ac,1),Nt);
    for j = 1:nsub
        w = Af*w + D.Gc*reshape(n(:,j,:),2,Nt);
    end
end
end
