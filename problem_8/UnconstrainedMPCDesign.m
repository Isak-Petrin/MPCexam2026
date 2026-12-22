function mpc = UnconstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu,Wu)
% Design (offline part) of an unconstrained MPC for the model
%
%   x_{k+1} = A x_k + B u_k + E d_k,     z_k = Cz x_k      (deviation variables)
%
% Optimal control problem solved at every sample:
%
%   min  1/2 sum_{j=1}^{N}   || Wz  (z_{k+j} - r_{k+j}) ||^2
%      + 1/2 sum_{j=0}^{N-1} || Wu  (u_{k+j} - ubar_{k+j}) ||^2
%      + 1/2 sum_{j=0}^{N-1} || Wdu (u_{k+j} - u_{k+j-1}) ||^2
%
% The states are eliminated with the stacked prediction (Markov parameters)
%
%   Z = Phi x_k + Gamma U + Gammad D,    Hi = Cz A^{i-1} B,  Hdi = Cz A^{i-1} E
%
% which gives the unconstrained QP   min 1/2 U'HU + g'U   with
%
%   H = (Wzb Gamma)'(Wzb Gamma) + Wub'Wub + (Wdub Lambda)'(Wdub Lambda)
%   g = Mz (R - Phi x - Gammad D) + Mu Ubar + Mdu u_{k-1}
%
% The solution is U = -H^{-1} g, i.e. a linear feedback law
%
%   U = Lx x + LR R + LD D + Lu Ubar + Ldu u_{k-1}
%   u_k = Kx x + KR R + KD D + Ku Ubar + Kdu u_{k-1}      (first block row)
%
% In:  A,B,Cz,E   discrete-time model (E = [] if there are no disturbances)
%      N          horizon (prediction = control horizon)
%      Wz,Wdu,Wu  weights. The squared norms use Q = Wz'Wz, S = Wdu'Wdu, ...
%                 Wu is optional, default 0 (Wu > 0 gives steady-state offset
%                 unless ubar is the exact input target)
% Out: mpc        struct with the prediction matrices, the QP matrices
%                 (H, Mz, Mu, Mdu, Lambda, I0 are reused in Problems 9-10)
%                 and the feedback gains
%
% Notation: Lecture 7; Azam (2017) Sec. 4.1 is the special case Wu = 0 with
% MR = Mz, Mx0 = -Mz Phi, Md = -Mz Gammad, Mu-1 = Mdu.

nx = size(A,1);
nu = size(B,2);
nz = size(Cz,1);
if isempty(E), E = zeros(nx,0); end
if nargin < 8 || isempty(Wu), Wu = zeros(nu); end
nd = size(E,2);

%% Prediction matrices
Phi  = zeros(N*nz, nx);
Hi   = zeros(N*nz, nu);              % first block column of Gamma
Hdi  = zeros(N*nz, nd);              % first block column of Gammad
CA   = Cz;                           % Cz A^{i-1}
for i = 1:N
    r        = (i-1)*nz+1:i*nz;
    Hi(r,:)  = CA*B;
    Hdi(r,:) = CA*E;
    CA       = CA*A;
    Phi(r,:) = CA;
end

Gamma  = zeros(N*nz, N*nu);          % block lower triangular Toeplitz
Gammad = zeros(N*nz, N*nd);
for j = 1:N
    r = (j-1)*nz+1:N*nz;
    Gamma(r, (j-1)*nu+1:j*nu)  = Hi(1:length(r),:);
    Gammad(r, (j-1)*nd+1:j*nd) = Hdi(1:length(r),:);
end

%% Rate of movement:  DeltaU = Lambda U - I0 u_{k-1}
Lambda = eye(N*nu) - kron(diag(ones(N-1,1),-1), eye(nu));
I0     = [eye(nu); zeros((N-1)*nu, nu)];

%% QP matrices
WzG  = kron(eye(N),Wz)*Gamma;
WduL = kron(eye(N),Wdu)*Lambda;
Hu   = kron(eye(N),Wu'*Wu);

H = WzG'*WzG + Hu + WduL'*WduL;
H = (H + H')/2;                      % remove round-off asymmetry

Mz  = -WzG'*kron(eye(N),Wz);
Mu  = -Hu;
Mdu = -WduL'*kron(eye(N),Wdu)*I0;

%% Feedback gains from the Cholesky factorization H = Rc'Rc
[Rc,flag] = chol(H);
if flag > 0
    error('UnconstrainedMPCDesign:H', ...
        'H is not positive definite. Choose Wdu (or Wu) with full column rank.');
end
solveH = @(M) Rc\(Rc'\M);

LR  = -solveH(Mz);
Lx  = -LR*Phi;
LD  = -LR*Gammad;
Lu  = -solveH(Mu);
Ldu = -solveH(Mdu);
f   = 1:nu;                          % first block row

%% Store
mpc.A = A;    mpc.B = B;    mpc.Cz = Cz;   mpc.E = E;
mpc.N = N;    mpc.nx = nx;  mpc.nu = nu;   mpc.nz = nz;   mpc.nd = nd;
mpc.Wz = Wz;  mpc.Wdu = Wdu;  mpc.Wu = Wu;

mpc.Phi = Phi;        mpc.Gamma = Gamma;  mpc.Gammad = Gammad;
mpc.Lambda = Lambda;  mpc.I0 = I0;

mpc.H  = H;    mpc.Mz = Mz;  mpc.Mu = Mu;  mpc.Mdu = Mdu;

mpc.Lx = Lx;       mpc.LR = LR;       mpc.LD = LD;       mpc.Lu = Lu;       mpc.Ldu = Ldu;
mpc.Kx = Lx(f,:);  mpc.KR = LR(f,:);  mpc.KD = LD(f,:);  mpc.Ku = Lu(f,:);  mpc.Kdu = Ldu(f,:);
end
