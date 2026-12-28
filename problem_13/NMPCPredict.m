function [Y,dYdU] = NMPCPredict(U,x0,d,p,nmpc)
% Single-shooting prediction for the NMPC of the Modified Four Tank System.
% Outputs y_1..y_N (levels h1, h2) for the input sequence U, with u_k and
% d held constant over each sampling interval, and their Jacobian dY/dU
% (the nonlinear counterpart of Gamma_u) from the exact RK4 sensitivities.
%
% In:  U     [u_0; ...; u_{N-1}]  (2N)
%      x0    initial state x_{k|k} (masses, 4)
%      d     disturbance [F3; F4], held constant over the horizon
%      p     model parameters
%      nmpc  N, Ts, nsub (RK4 steps per sampling interval)
% Out: Y     [y_1; ...; y_N]  (2N),   dYdU  (2N x 2N, block lower triangular)

N = nmpc.N;
C = [1/(p(12)*p(5)) 0 0 0;
     0 1/(p(12)*p(6)) 0 0];

Y  = zeros(2*N,1);
Sx = zeros(4,4,N);
Su = zeros(4,2,N);

x = x0;
for k = 1:N
    [x,Sx(:,:,k),Su(:,:,k)] = FourTankRK4(x,U(2*k-1:2*k),d,p,nmpc.Ts,nmpc.nsub);
    Y(2*k-1:2*k) = C*x;
end

if nargout > 1
    dYdU = zeros(2*N,2*N);
    for j = 1:N                      % effect of u_{j-1} on y_j..y_N
        G = Su(:,:,j);
        dYdU(2*j-1:2*j,2*j-1:2*j) = C*G;
        for k = j+1:N
            G = Sx(:,:,k)*G;
            dYdU(2*k-1:2*k,2*j-1:2*j) = C*G;
        end
    end
end
end
