%% Problem 8.2 - tuning study: why N = 60, Wz = I, Wu = 0 and Wdu = 0.05*I
%
%   1  Wu    : steady-state offset as a function of Wu, without and with an
%              input target
%   2  start : scaling rule (Bryson) and literature values
%   3  Wdu   : sweep with the measures of Lecture 9 (Olesen et al., 2013):
%              integrated absolute error (IAE), noise covariance from the
%              Lyapunov equation, and maximum sensitivity MS. All are computed
%              from the closed loop of plant + Kalman filter + MPC.
%   4  the smallest Wdu that satisfies the pump limits for a 10 cm setpoint step
%   5  iterations: the step responses behind the choice
%
% The horizon study is in sim_8_2_mpc_design.m. Run that script first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters

QuadrupleTankParameters                                % us, zs, Rvv
S  = load(fullfile(here,'data','mpc_8_2.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Settings (CHOICE)
wSweep = [0.01 0.02 0.03 0.05 0.07 0.1 0.16 0.2 0.32 0.5 1];   % [s/cm^3]
wIter  = [0.32 0.1 0.02 0.05];     % order in which the weights were tried
wuTest = [0 0.005 0.01 0.02 0.05]; % [s/cm^3]
umin   = 0;  umax = 500;           % [cm^3/s] pump limits (Problem 3.3)
rSpec  = 10;                       % [cm] largest setpoint step to be handled within the limits
rStep  = 5;                        % [cm] setpoint step for IAE and settling time
dStep  = 20;                       % [cm^3/s] step in F3 or F4 (Problem 6.3)
Nk     = 120;                      % samples per scenario (20 min)

%% 1) Input weight Wu: offset after a +5 cm step in h1 (known state, no noise)
fprintf('Offset z1-r1 [cm] after a +%g cm step in h1, Problem 5 model\n%8s %12s %16s\n', ...
        rStep, 'wu', 'ubar = 0', 'ubar = target');
M  = des(1);
G0 = M.Cz*((eye(size(M.Ad))-M.Ad)\M.Bd);               % steady-state gain
for wu = wuTest
    q = UnconstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,S.Wz,S.Wdu,wu*eye(2));
    e = zeros(1,2);
    for c = 1:2
        x = zeros(q.nx,1);  u = zeros(2,1);  r = [rStep;0];
        ubar = (c == 2)*(G0\r);
        for k = 1:400
            u = UnconstrainedMPCCompute(q,x,u,r,[],ubar);
            x = q.A*x + q.B*u;
        end
        z = q.Cz*x;  e(c) = z(1) - r(1);
    end
    fprintf('%8g %12.3f %16.3f\n', wu, e);
end

%% 2) Starting values
dzmax = 1;  dumax = 20;            % acceptable error [cm] and move per sample [cm^3/s]
wBry  = dzmax/dumax;
wLit  = sqrt(1/10)*(5/Ts);         % Q = 10, S = 1, Ts = 5 s, rescaled to this Ts
fprintf('\nStarting values: scaling rule wdu = %.3f, literature wdu = %.3f\n', wBry, wLit);

%% 3) Sweep over Wdu
nw  = numel(wSweep);
res = cell(1,numel(des));
for m = 1:numel(des)
    fprintf('\n%s\n%6s %9s %8s %8s %10s %10s %9s %9s %9s %6s\n', des(m).name, 'wdu', ...
        'settling','IAE r','IAE d','F1 (10cm)','F2 (10cm)','std h1','std F1','std dF1','MS');
    T = zeros(nw,9);
    for i = 1:nw
        T(i,:) = measures(des(m),wSweep(i),N,S.Wz,Ts,Rvv,us,rStep,rSpec,dStep,Nk);
        fprintf('%6.3g %9.2f %8.2f %8.2f %10.0f %10.0f %9.2f %9.1f %9.1f %6.2f\n', wSweep(i), T(i,:));
    end
    res{m} = T;
end

%% 4) Smallest weight that keeps a 10 cm step inside the pump limits
fprintf('\nSmallest wdu with F1, F2 <= %g cm^3/s for a %g cm step:\n', umax, rSpec);
for m = 1:numel(des)
    f = @(w) max(peakflow(des(m),w,N,S.Wz,us,rSpec,Nk)) - umax;
    fprintf('  %-30s %.4f\n', des(m).name, fzero(f,[0.01 0.5]));
end

%% 5) Step responses for the tuning iterations
t  = (0:Nk-1)*Ts/60;
cT = [0.494 0.184 0.556; 0 0.6 0.3; 0.850 0.325 0.098; 0 0.447 0.741];
zlab = {'h_1 [cm]','h_2 [cm]'};
ulab = {'F_1 [cm^3/s]','F_2 [cm^3/s]'};
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
for m = 1:numel(des)
    fig = figure('Name',['8.2 iterations, ' des(m).name],'Position',[100 100 1000 600]);
    for j = 1:numel(wIter)
        q = UnconstrainedMPCDesign(des(m).Ad,des(m).Bd,des(m).Cz,des(m).Ed,N,S.Wz,wIter(j)*eye(2));
        [Z,U] = stepsim(q,[rSpec;0],Nk);
        for i = 1:2
            subplot(2,2,i),   plot(t,zs(i)+Z(i,:),'Color',cT(j,:),'LineWidth',1.3); hold on
            subplot(2,2,2+i), stairs(t,us(i)+U(i,:),'Color',cT(j,:),'LineWidth',1.3); hold on
        end
    end
    for i = 1:2
        subplot(2,2,i)
        plot([0 10],(zs(i)+rSpec*(i==1))*[1 1],'k--','LineWidth',1.0)
        grid on; box on; xlim([0 10]); ylabel(zlab{i}); title(des(m).name)
        if i == 1
            lg = cell(1,numel(wIter)+1);
            for j = 1:numel(wIter), lg{j} = sprintf('%d: w = %g',j,wIter(j)); end
            lg{end} = 'setpoint';
            legend(lg,'Location','southeast')
        end
        subplot(2,2,2+i)
        if i == 1, plot([0 10],[umax umax],'k:','LineWidth',1.3), end
        grid on; box on; xlim([0 10]); ylabel(ulab{i}); xlabel('time [min]')
    end
    savefigs(fig,plotdir,['sim_8_2_' des(m).tag '_iterations'])
end

%% Trade-off curves
fig = figure('Name','8.2 trade-off','Position',[100 100 1000 600]);
col  = [2 4 8 9];
ylab = {'IAE, setpoint steps [cm min]','peak F_1, 10 cm step [cm^3/s]', ...
        'std of \DeltaF_1 from noise [cm^3/s]','maximum sensitivity M_S'};
for i = 1:4
    subplot(2,2,i)
    semilogx(wSweep,res{1}(:,col(i)),'-','Color',cT(4,:),'LineWidth',1.4); hold on
    semilogx(wSweep,res{2}(:,col(i)),'o','Color',cT(3,:),'LineWidth',1.0,'MarkerSize',5)
    yl = ylim;
    if i == 2, plot([0.01 1],[umax umax],'k:','LineWidth',1.3), end
    if i == 4, yl = [1 2]; end
    plot(S.Wdu(1,1)*[1 1],yl,'k--','LineWidth',1.0); ylim(yl)
    grid on; box on; xlim([0.01 1]); ylabel(ylab{i})
    if i == 1, legend({'linearized','identified','chosen weight'},'Location','northwest'), end
    if i == 2, text(0.13,umax+8,'pump limit','VerticalAlignment','bottom'), end
    if i > 2, xlabel('w_{\Deltau} [s/cm^3]'), end
end
savefigs(fig,plotdir,'sim_8_2_tradeoff')

%% Local functions
function T = measures(M,w,N,Wz,Ts,Rvv,us,rStep,rSpec,dStep,Nk)
% [settling (min), IAE r, IAE d, peak F1, peak F2, std h1, std F1, std dF1, MS]
q  = UnconstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,Wz,w*eye(2));
one = repmat(eye(2),N,1);
A = q.A;  B = q.B;  E = q.E;  nx = q.nx;  kf = M.kf;  n = nx+2;

% closed loop, state [x; xhat_{k|k-1}; u_{k-1}]:   u = Lx*xcl + Lv*v + Lr*r
Kf  = [q.Kx q.KD*one];                                 % feedback from [xhat; dhat]
IKC = eye(n) - kf.Kfx*kf.C;
Lx  = [Kf*kf.Kfx*M.C, Kf*IKC, q.Kdu];
Lv  = Kf*kf.Kfx;
Lr  = q.KR*one;
Acl = [A zeros(nx,n+2); kf.A*kf.Kfx*M.C kf.A*IKC zeros(n,2); zeros(2,nx+n+2)] + [B; kf.B; eye(2)]*Lx;
Bv  = [zeros(nx,2); kf.A*kf.Kfx; zeros(2)] + [B; kf.B; eye(2)]*Lv;
Br  = [B; kf.B; eye(2)]*Lr;
Bd  = [E; zeros(n+2,2)];
Cz  = [M.Cz zeros(2,n+2)];
Cy  = [M.C  zeros(2,n+2)];
nc  = size(Acl,1);

% IAE, summed over both outputs and both single-step scenarios
iae = zeros(1,2);
for s = 1:2
    for i = 1:2
        x = zeros(nc,1);  r = zeros(2,1);  d = zeros(2,1);
        if s == 1, r(i) = rStep; else, d(i) = dStep; end
        for k = 1:Nk
            iae(s) = iae(s) + sum(abs(Cz*x - r))*Ts/60;
            x = Acl*x + Br*r + Bd*d;
        end
    end
end
Z    = stepsim(q,[rStep;0],Nk);
last = find(max(abs(Z-[rStep;0]),[],1) > 0.02*rStep,1,'last');
tset = last*Ts/60;

% stationary covariance, X = Acl X Acl' + W, by doubling
X = blkdiag(M.Qn,zeros(n+2)) + Bv*Rvv*Bv';  F = Acl;
for it = 1:30, X = X + F*X*F'; F = F*F; end
Ld  = Lx;  Ld(:,end-1:end) = Ld(:,end-1:end) - eye(2);
Rz  = Cz*X*Cz';  Ru = Lx*X*Lx' + Lv*Rvv*Lv';  Rdu = Ld*X*Ld' + Lv*Rvv*Lv';

% maximum sensitivity  S(z) = Cy (zI - Acl)^{-1} Bv + I
MS = 0;
for om = logspace(-4,log10(pi/Ts),400)
    MS = max(MS, norm(Cy*((exp(1i*om*Ts)*eye(nc)-Acl)\Bv) + eye(2)));
end
pk = peakflow(M,w,N,Wz,us,rSpec,Nk);
T  = [tset iae pk' sqrt([Rz(1,1) Ru(1,1) Rdu(1,1)]) MS];
end

function pk = peakflow(M,w,N,Wz,us,rSpec,Nk)
% largest F1 for a step in r1 and largest F2 for a step in r2
q  = UnconstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,Wz,w*eye(2));
pk = zeros(2,1);
for i = 1:2
    r = zeros(2,1);  r(i) = rSpec;
    [~,U] = stepsim(q,r,Nk);
    pk(i) = us(i) + max(U(i,:));
end
end

function [Z,U] = stepsim(q,r,Nk)
% noise-free setpoint step with known state
x = zeros(q.nx,1);  u = zeros(q.nu,1);
Z = zeros(q.nz,Nk);  U = zeros(q.nu,Nk);
for k = 1:Nk
    Z(:,k) = q.Cz*x;
    u      = UnconstrainedMPCCompute(q,x,u,r);
    U(:,k) = u;
    x      = q.A*x + q.B*u;
end
end

function savefigs(fig,plotdir,name)
try, theme(fig,'light'), catch, end
exportgraphics(fig, fullfile(plotdir,[name '.png']), 'Resolution', 150)
exportgraphics(fig, fullfile(plotdir,[name '.pdf']), 'ContentType', 'vector')
end
