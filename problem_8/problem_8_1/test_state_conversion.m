%% Problem 8.1 - from the six-state MPC to the four physical tank states
% The Problem 4 MPC works on six deviation states. Checks that
%
%   1  X = M X6 maps the realization exactly to a four-state tank model
%   2  the six-state realization has observability rank 4 (two hidden states)
%   3  Kalman filter and MPC designed on six and on four states are the same
%      controller: K6 = K4*M
%   4  both give identical pump flows in closed loop
%
% Run problem_8_2/sim_8_2_mpc_design.m first (N and Wdu).

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters
addpath(fullfile(root,'problem_6'));                   % Kalman filter, realizations

QuadrupleTankParameters
P5 = load(fullfile(root,'problem_5','data','linear_models.mat'));
P4 = load(fullfile(root,'problem_4','data','tf_identification.mat'), 'Kid', 'Tid');
S  = load(fullfile(here,'..','problem_8_2','data','mpc_8_2.mat'));
KF = load(fullfile(root,'problem_6','problem_6_3','data','kalman_6_3_piecewise.mat'), 'Qxi');
Ts = S.Ts;  N = S.N;

s = Problem4StateSpace(P4.Kid,P4.Tid,gamma1,gamma2,Ts);
r = Problem4Physical(P4.Kid,P4.Tid,gamma1,gamma2,Ts,rho,At);
M = r.M;

%% 1) Exact map
rel = @(a,b) norm(a-b)/max(norm(b),eps);
fprintf('Relative residuals: M*Ad6-Ad*M %.1e, M*Bd6-Bd %.1e, M*Ed6-Ed %.1e, C*M-C6 %.1e\n', ...
        rel(M*s.Ad,r.Ad*M), rel(M*s.Bd,r.Bd), rel(M*s.Ed,r.Ed), rel(r.C*M,s.C));
disp('Bc from the identified model (compare with gamma1, gamma2 in Problem 5) =')
disp(r.Bc)
disp('Bc of the linearized model =');  disp(P5.B)

%% 2) Observability
O = [];
for i = 0:5, O = [O; s.C*s.Ad^i]; end %#ok<AGROW>
fprintf('rank of the observability matrix: %d of 6 states\n', rank(O));

%% 3) Kalman filter and MPC gains
aug = @(A,B,C,E) KalmanFilterDesign([A E; zeros(2,size(A,1)) eye(2)], [B; zeros(2)], ...
                 [C zeros(2)], [E zeros(size(A,1),2); zeros(2) eye(2)], blkdiag(Rdd,KF.Qxi), Rvv);
kf6 = aug(s.Ad,s.Bd,s.C,s.Ed);
kf4 = aug(r.Ad,r.Bd,r.C,r.Ed);
q6  = UnconstrainedMPCDesign(s.Ad,s.Bd,s.C,s.Ed,N,S.Wz,S.Wdu);
q4  = UnconstrainedMPCDesign(r.Ad,r.Bd,r.C,r.Ed,N,S.Wz,S.Wdu);
fprintf('Relative difference: Kx6-Kx4*M %.1e, KR %.1e, Kalman gain M*Kfx6-Kfx4 %.1e\n', ...
        rel(q6.Kx,q4.Kx*M), rel(q6.KR,q4.KR), rel(blkdiag(M,eye(2))*kf6.Kfx,kf4.Kfx));

%% 4) Closed loop with the same noise
rng(seed);
Nt = 271;
v  = chol(Rvv,'lower')*randn(2,Nt);
w  = chol(Rdd,'lower')*randn(2,Nt);
U  = cell(1,2);
kfs = {kf6,kf4};  qs8 = {q6,q4};
for c = 1:2
    kf = kfs{c};  q = qs8{c};
    x  = zeros(4,1);  xp = zeros(q.nx+2,1);  u = zeros(2,1);
    U{c} = zeros(2,Nt);
    for k = 1:Nt
        xf = KalmanFilterStatic(kf,xp,r.C*x+v(:,k));
        u  = UnconstrainedMPCCompute(q,xf(1:q.nx),u,[5;0]*(k>12),xf(q.nx+1:end));
        xp = KalmanFilterPredict(kf,xf,[],u);
        x  = r.Ad*x + r.Bd*u + r.Ed*w(:,k);
        U{c}(:,k) = us + u;
    end
end
fprintf('Largest difference in pump flow, six- against four-state MPC: %.1e cm^3/s\n', ...
        max(max(abs(U{1}-U{2}))));
