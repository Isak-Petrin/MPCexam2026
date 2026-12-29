function mpc = elmpcDesign(A,B,E,C,N)
% Design of the soft linear economic MPC.
%
%   min   sum_{k=1}^{N} rho*v_k + sum_{k=0}^{N-1} c_k'*u_k
%   s.t.  x_{k+1} = A x_k + B u_k + E d_k
%         y_k = C x_k
%         umin  <= u_k  <= umax
%         dumin <= du_k <= dumax
%         y_k >= r_k - v_k,   v_k >= 0
%
% The constant matrices of the linear program are built here:
%   Y = Phi*x0 + Gamu*U + Gamd*D          (dynamics)
%   bl <= Psi*U <= bu                     (rate of movement)
%   [bl; Rbar] <= [Psi 0; Gamu I]*[U; V] <= [bu; inf]

nx = size(A,1); nu = size(B,2); nd = size(E,2); ny = size(C,1);

Phi  = zeros(ny*N,nx);
Gamu = zeros(ny*N,nu*N);
Gamd = zeros(ny*N,nd*N);

CA = C;                              % C*A^(i-1)
for i = 1:N
    Hu = CA*B;                       % H^u_i = C*A^(i-1)*B
    Hd = CA*E;                       % H^d_i = C*A^(i-1)*E
    CA = CA*A;                       % C*A^i
    Phi((i-1)*ny + (1:ny),:) = CA;
    for j = 1:N-i+1                  % block (j+i-1, j)
        rows = (j+i-2)*ny + (1:ny);
        Gamu(rows,(j-1)*nu + (1:nu)) = Hu;
        Gamd(rows,(j-1)*nd + (1:nd)) = Hd;
    end
end

% Psi = [I 0 0; -I I 0; 0 -I I]
Psi = eye(nu*N) - kron(diag(ones(N-1,1),-1),eye(nu));

mpc.N = N; mpc.nx = nx; mpc.nu = nu; mpc.nd = nd; mpc.ny = ny;
mpc.Phi = Phi; mpc.Gamu = Gamu; mpc.Gamd = Gamd; mpc.Psi = Psi;
mpc.Abar = [Psi,  zeros(nu*N,ny*N);
            Gamu, eye(ny*N)];
end
