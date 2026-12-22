%% Problem 8.1 - tests of the unconstrained MPC functions
% Checks UnconstrainedMPCDesign, -Compute and -Predict on the Problem 5 model,
% the Problem 4 model and a random stable system with all weights active:
%
%   1  prediction matrices  = recursive simulation of the model
%   2  optimality           : HU + g = 0
%   3  explicit gain law    = QP solution from qpsolver (Problem 7)
%   4  objective            : 1/2 U'HU + g'U + const = directly summed objective
%   5  u_k                  = first block of U
%   6  no steady-state offset for a setpoint and a known constant disturbance
%      (only when Wu = 0)
%
% Check 3 needs the Optimization Toolbox (quadprog) and is skipped (NaN) if it
% is not installed. Check 2 alone proves optimality, since H is positive definite.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters
addpath(fullfile(root,'problem_6'));                   % Problem4StateSpace
addpath(fullfile(root,'problem_7'));                   % qpsolver

QuadrupleTankParameters                                % gamma1, gamma2, seed
P5 = load(fullfile(root,'problem_5','data','linear_models.mat'));
P4 = load(fullfile(root,'problem_4','data','tf_identification.mat'), 'Kid', 'Tid');
s4 = Problem4StateSpace(P4.Kid, P4.Tid, gamma1, gamma2, P5.Ts);

rng(seed);
Ar = randn(5);  Ar = 0.9*Ar/max(abs(eig(Ar)));         % random stable system

% name, A, B, Cz, E, N, Wz, Wdu, Wu
cases = {'Problem 5 model', P5.Ad, P5.Bd, P5.Cz, P5.Ed, 60, eye(2),        0.05*eye(2), zeros(2);
         'Problem 4 model', s4.Ad, s4.Bd, s4.C,  s4.Ed, 60, eye(2),        0.05*eye(2), zeros(2);
         'random system',   Ar, randn(5,3), randn(2,5), randn(5,1), 12, diag([1 2]), ...
                                                        diag([0.5 1 2]), diag([0.1 0.2 0.3])};
tol = 1e-6;

hasQP = exist('quadprog','file') > 0;
if ~hasQP
    fprintf('quadprog not found (Optimization Toolbox): check 3 is skipped.\n\n');
end

fprintf('%-18s %10s %10s %10s %10s %10s %10s  %s\n', 'model', ...
        'predict','HU+g','vs QP','objective','u=U(1)','offset','result');
for c = 1:size(cases,1)
    [name,A,B,Cz,E,N,Wz,Wdu,Wu] = cases{c,:};
    mpc = UnconstrainedMPCDesign(A,B,Cz,E,N,Wz,Wdu,Wu);

    % random problem data, different at every point of the horizon. The state
    % is scaled so that it contributes outputs of order one.
    x0 = randn(mpc.nx,1);  x0 = x0/norm(Cz*x0);
    um = randn(mpc.nu,1);
    R  = randn(mpc.nz,N);
    D  = randn(mpc.nd,N);
    Ub = randn(mpc.nu,N);

    [u0,U,g] = UnconstrainedMPCCompute(mpc,x0,um,R,D,Ub);

    % 1) prediction against the recursion
    Z  = UnconstrainedMPCPredict(mpc,x0,U,D);
    Zr = zeros(mpc.nz,N);  x = x0;
    for k = 1:N
        x = A*x + B*U(:,k) + E*D(:,k);
        Zr(:,k) = Cz*x;
    end
    e1 = max(max(abs(Z-Zr)));

    % 2) stationarity
    e2 = norm(mpc.H*U(:) + g,inf)/max(1,norm(g,inf));

    % 3) numerical QP solution without constraints
    if hasQP
        n   = N*mpc.nu;
        Uqp = qpsolver(mpc.H,g,-inf(n,1),inf(n,1),zeros(0,n),zeros(0,1),zeros(0,1),zeros(n,1));
        e3  = norm(U(:)-Uqp,inf);
    else
        e3  = NaN;
    end

    % 4) objective difference between U and a perturbed sequence. The constant
    %    term cancels, so QP and directly summed objective must agree.
    V   = U + randn(size(U));
    qp  = @(U) 0.5*U(:)'*mpc.H*U(:) + g'*U(:);
    J   = @(U) 0.5*sum(sum((Wz *(UnconstrainedMPCPredict(mpc,x0,U,D)-R)).^2)) ...
             + 0.5*sum(sum((Wu *(U-Ub)).^2)) ...
             + 0.5*sum(sum((Wdu*diff([um U],1,2)).^2));
    e4  = abs((J(V)-J(U)) - (qp(V)-qp(U)))/max(1,abs(J(V)));

    % 5) first move
    e5 = norm(u0-U(:,1),inf);

    % 6) closed loop with constant setpoint and disturbance
    if any(Wu(:))
        e6 = NaN;                                      % offset expected
    else
        x = zeros(mpc.nx,1);  u = zeros(mpc.nu,1);
        r = [5; -3];  d = 20*ones(mpc.nd,1);
        for k = 1:600
            u = UnconstrainedMPCCompute(mpc,x,u,r,d);
            x = A*x + B*u + E*d;
        end
        e6 = norm(Cz*x-r,inf);
    end

    ok = all([e1 e2 e4 e5] < tol) && ~(e3 > 1e-4) && ~(e6 > tol);
    if ok, txt = 'PASS'; else, txt = 'FAIL'; end
    fprintf('%-18s %10.1e %10.1e %10.1e %10.1e %10.1e %10.1e  %s\n', name,e1,e2,e3,e4,e5,e6,txt);
end
