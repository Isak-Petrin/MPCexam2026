%% Problem 12.5 - Closed-loop simulation of the NMPC
%   plant      SDE model, Euler-Maruyama, noisy level measurements
%   estimator  CD-EKF with F3, F4 as random-walk states
%   regulator  bound-constrained NMPC, multiple shooting in CasADi + IPOPT,
%              warm-started with the shifted solution (NMPCDesign/NMPCCompute)
% Scenario: setpoint steps in h1 and h2 known in advance, then an
% unmeasured step in F3.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(root,'problem_2','problem_2_1'));
addpath(fullfile(root,'problem_2','problem_2_4'));
addpath(fullfile(here,'..'));
addpath(fullfile(getenv('HOME'),'Documents','MATLAB','casadi'));   % CasADi 3.8.2
import casadi.*

QuadrupleTankParameters   % p, us, ds, xs, Rvv, sigma, seed, ...

%% Scenario  (CHOICE)
Ts     = 10;                 % [s]
tfinal = 40*60;              % [s]
t      = 0:Ts:tfinal;
tmin   = t/60;
Nt     = length(t);
nsim   = 20;                 % Euler-Maruyama steps per sample in the plant
dtekf  = Ts/10;              % Euler step of the CD-EKF

umin = [0; 0];  umax = [500; 500];

% setpoints for h1, h2 (known over the horizon)
zs   = QuadrupleTankOutput(xs,p);
N    = 40;                                   % prediction horizon (6.7 min)
zbar = repmat(zs,1,Nt+N);
tz   = (0:Nt+N-1)*Ts;
zbar(1, tz >=  5*60) = 55;
zbar(2, tz >= 15*60) = 45;

% true disturbance: mean + unmeasured step in F3; white noise via sigma
d = repmat(ds,1,Nt);
d(1, t >= 25*60) = d(1, t >= 25*60) + 40;
psde = [p; sigma];

%% NMPC  (CHOICE: weights, horizon, RK4 steps)
Q = eye(2);                  % [1/cm^2]
S = 0.005*eye(2);            % [1/(cm^3/s)^2]
M = 5;                       % RK4 steps per sampling interval
nmpc = NMPCDesign(p, Ts, N, M, Q, S, umin, umax);

%% CD-EKF
sigd  = [2; 2];
Ga    = [QuadrupleTankDiffusion([],[],[],[],psde), zeros(4,2); zeros(2,2), diag(sigd)];
drift = @(tt,xa,uu) FourTankAugDrift(tt,xa,uu,p,[0;0],[0;0]);
diffu = @(tt,xa,uu) Ga;
meas  = @(xa) FourTankMeasurement(xa,p);
At = p(5:8); rho = p(12);

%% Noise
rng(seed)
dW = sqrt(Ts/nsim)*randn(2,nsim,Nt-1);
v  = chol(Rvv,'lower')*randn(2,Nt);

%% Closed loop
x  = zeros(4,Nt);  x(:,1) = xs;
y  = zeros(2,Nt);  u = zeros(2,Nt);  dhat = zeros(2,Nt);
cpu = zeros(1,Nt-1);  iter = zeros(1,Nt-1);  ok = true(1,Nt-1);

xp = [xs; ds];  Pp = blkdiag(diag((rho*At*1).^2), 10^2*eye(2));
ukm1 = us;
Xg = repmat(xs,1,N+1);  Ug = repmat(us,1,N);

for k = 1:Nt-1
    % measurement and filtering
    y(:,k) = QuadrupleTankSensor(x(:,k),p) + v(:,k);
    [xk,Pk] = CDEKFFiltering(y(:,k), xp, Pp, meas, Rvv);
    dhat(:,k) = xk(5:6);

    % NMPC
    tic
    [u(:,k),info] = NMPCCompute(nmpc, xk(1:4), xk(5:6), zbar(:,k+1:k+N), ukm1, Xg, Ug);
    cpu(k) = toc;
    iter(k) = info.iter;  ok(k) = info.ok;
    Xg = info.Xg;  Ug = info.Ug;  ukm1 = u(:,k);

    % plant: Euler-Maruyama over [t_k, t_k+1]
    W = [zeros(2,1), cumsum(dW(:,:,k),2)];
    X = SDEsolverExplicitExplicit(@QuadrupleTankProcess,@QuadrupleTankDiffusion, ...
            t(k) + (0:nsim)*Ts/nsim, x(:,k), W, u(:,k), d(:,k), psde);
    x(:,k+1) = max(X(:,end),0);

    % CD-EKF prediction
    [xp,Pp] = CDEKFPredictionERK1(drift, diffu, [t(k) t(k+1)], dtekf, xk, Pk, u(:,k));
end
y(:,Nt) = QuadrupleTankSensor(x(:,Nt),p) + v(:,Nt);
u(:,Nt) = u(:,Nt-1);  dhat(:,Nt) = dhat(:,Nt-1);

%% Performance
z = x(1:2,:)./(rho*At(1:2));
e = z - zbar(:,1:Nt);
fprintf('NMPC closed loop: IAE h1 %.1f, h2 %.1f [cm min]\n', sum(abs(e),2)*Ts/60)
fprintf('offset after the F3 step (last 5 min mean): h1 %.2f, h2 %.2f [cm]\n', mean(e(:, t >= 35*60),2))
fprintf('IPOPT: %d of %d solves converged, %.1f iterations on average\n', nnz(ok), numel(ok), mean(iter))
fprintf('CPU per sample: mean %.0f ms, max %.0f ms\n', 1000*mean(cpu), 1000*max(cpu))
save(fullfile(here,'nmpc_closedloop_results.mat'),'t','x','y','u','z','zbar','d','dhat','cpu','iter','ok')

%% Plots
plotdir = fullfile(here,'..','plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
f = figure('Position',[100 100 900 1000]);
sgtitle('NMPC with CD-EKF on the stochastic plant','FontWeight','bold')

for i = 1:2
    subplot(4,1,i)
    plot(tmin,y(i,:),'.','Color',[0.65 0.65 0.65]); hold on
    stairs(tmin,zbar(i,1:Nt),'k--','LineWidth',1.1)
    plot(tmin,z(i,:),'LineWidth',1.4)
    ylabel(sprintf('h_%d [cm]',i)); grid on
    title(sprintf('Level in tank %d',i))
    if i == 1, legend('measurement','setpoint','level','Location','best'), end
end

subplot(4,1,3)
stairs(tmin,u(1,:),'LineWidth',1.2); hold on
stairs(tmin,u(2,:),'LineWidth',1.2)
yline(umax(1),'k:'); yline(umin(1),'k:')
ylabel('flow [cm^3/s]'); ylim([umin(1)-20 umax(1)+20]); grid on
legend('F_1','F_2','bounds','Location','best'); title('Pump flows F_1, F_2')

subplot(4,1,4)
stairs(tmin,d(1,:),'Color',[0.6 0.75 0.95]); hold on
stairs(tmin,d(2,:),'Color',[0.95 0.75 0.6])
plot(tmin,dhat(1,:),'LineWidth',1.3,'Color',[0 0.3 0.8])
plot(tmin,dhat(2,:),'LineWidth',1.3,'Color',[0.8 0.3 0])
ylabel('flow [cm^3/s]'); xlabel('time [min]'); grid on
legend('F_3','F_4','F_3 estimate','F_4 estimate','Location','best'); title('Disturbances F_3, F_4 and estimates')

try, theme(f,'light'), catch, end
exportgraphics(f,fullfile(plotdir,'sim_12_5_nmpc_closedloop.png'),'Resolution',150)
exportgraphics(f,fullfile(plotdir,'sim_12_5_nmpc_closedloop.pdf'),'ContentType','vector')
