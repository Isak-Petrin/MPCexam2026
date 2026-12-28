%% Problem 13 - Economic linear MPC and economic nonlinear MPC
% Closed-loop simulation on the nonlinear plant (model 2.2: piecewise
% constant stochastic F3, F4 and measurement noise) of
%   13.1.3  linear economic MPC    + Kalman filter
%   13.2.3  nonlinear economic MPC + continuous-discrete extended Kalman filter
%   13.x.4  comparison with a PI controller holding the levels at zmin
% All controllers see the same noise, the same price and the same limits.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','problem_2','problem_2_1'));
addpath(fullfile(here,'..','problem_3','problem_3_2'));
addpath(fullfile(here,'..','problem_6'));     % Kalman filter
addpath(fullfile(here,'..','problem_12'));    % model Jacobians, RK4, CD-EKF, NMPC prediction

QuadrupleTankParameters   % p, us, ds, xs, Rdd, Rvv, seed, ...

%% Scenario  (CHOICE)
Ts     = 10;                 % [s]
tfinal = 30*60;              % [s]
t      = 0:Ts:tfinal;
tmin   = t/60;
N      = length(t);

zmin  = [30; 30];            % [cm] minimum level in tank 1 and 2 (r_k)
umin  = [0; 0];              % [cm^3/s]
umax  = [500; 500];
dumin = -10*Ts*[1; 1];       % [cm^3/s per sample] rate of movement, 10 cm^3/s^2
dumax =  10*Ts*[1; 1];       % scaled by Ts

% unit pumping cost c(t) [price/L], known in advance: 3 min cheap, 3 min expensive
cfun = @(tt) 1 + 2*(mod(tt,360) >= 180);
Nh   = 36;                   % prediction horizon = one price period (6 min)

% true disturbance: nominal + noise, F3 drops by dF3 after tstep
tstep = 16;                  % [min]
dF3   = 60;                  % [cm^3/s]
rng(seed)
d = repmat(ds,1,N) + chol(Rdd,'lower')*randn(2,N);
d(1, t >= tstep*60) = d(1, t >= tstep*60) - dF3;
v = chol(Rvv,'lower')*randn(2,N);

% penalty for being below the minimum level, scaled by Ts like c
rhov = 10*Ts;                % [price/cm per sample]

zlim = zmin;                 % limit handed to the controllers

%% Linearization point: cheapest steady state that keeps h1 = h2 = zlim
% min F1+F2 s.t. level limits is an LP in the flows; both limits are active.
Cz    = [1/(rho*A1) 0 0 0; 0 1/(rho*A2) 0 0];
qlim  = ap(1:2).*sqrt(2*g*zlim);                           % required outflows
ue    = [gamma1 1-gamma2; 1-gamma1 gamma2] \ (qlim - ds);  % economic inputs
qe    = [qlim; (1-gamma2)*ue(2)+ds(1); (1-gamma1)*ue(1)+ds(2)];
xe    = rho*At.*(qe./ap).^2/(2*g);
assert(all(ue > umin & ue < umax), 'economic steady state is outside the input bounds')
assert(norm(FourTankDrift(xe,ue,ds,p)) < 1e-9)

[~,Ac,Bc,Ec] = FourTankDrift(xe,ue,ds,p);
M  = expm([Ac Bc Ec; zeros(4,8)]*Ts);                      % ZOH on u and d
Ad = M(1:4,1:4); Bd = M(1:4,5:6); Ed = M(1:4,7:8);

fprintf('Economic steady state: F = [%.1f %.1f] cm^3/s, h = [%.1f %.1f %.1f %.1f] cm\n', ...
        ue, xe./(rho*At))

%% Controllers
mpc = elmpcDesign(Ad,Bd,Ed,Cz,Nh);

nmpc = struct('N',Nh,'Ts',Ts,'nsub',3,'Psi',mpc.Psi);

% PI with the SIMC tuning, evaluated at the economic steady state
Tt   = (At./ap).*sqrt(2*(xe./(rho*At))/g);
Kp   = [gamma1*Tt(1)/A1; gamma2*Tt(2)/A2];
tauc = 0.5*Tt(1:2);
pi0  = struct('Kc',Tt(1:2)./(Kp.*tauc),'tauI',min(Tt(1:2),4*tauc),'tauD',[0;0], ...
              'N',[10;10],'ubar',ue,'umin',umin,'umax',umax);

%% Estimators: same noise model in both
% d is an integrated (random walk / Brownian) disturbance, so step changes
% in F3, F4 are estimated without offset. The fast part of the disturbance
% enters as process noise on tank 3 and 4.
Qd  = 5^2*eye(2);                        % random-walk increment of d per sample
Qx  = Ed*Rdd*Ed' + 1e-2*eye(4);
est.Aa = [Ad Ed; zeros(2,4) eye(2)];     % augmented linear model [x; d]
est.Ba = [Bd; zeros(2,2)];
est.Ca = [Cz zeros(2,2)];
est.Q  = blkdiag(Qx,Qd);
est.R  = Rvv;
% CD-EKF: same noise model in continuous time, as a diffusion
% sigma with sigma*sigma' = blkdiag(Ec*Rdd*Ec'*Ts, Qd/Ts); F3, F4 random walks
est.sigma = blkdiag(Ec*chol(Rdd,'lower')*sqrt(Ts), chol(Qd,'lower')/sqrt(Ts));
est.dt    = Ts/10;                       % Euler step of the CD-EKF prediction
est.P0 = blkdiag(1e4*eye(4), 20^2*eye(2));
est.kf = KalmanFilterDesign(est.Aa,est.Ba,est.Ca,eye(6),est.Q,est.R);

%% Closed-loop simulations
S = struct('t',t,'Ts',Ts,'d',d,'v',v,'zlim',zlim,'umin',umin,'umax',umax, ...
           'dumin',dumin,'dumax',dumax,'rhov',rhov, ...
           'cfun',cfun,'Nh',Nh,'p',p,'x0',xs,'u0',us,'xe',xe,'ue',ue,'de',ds);

names = {'PI at z_{min}','Linear EMPC + KF','Nonlinear EMPC + EKF'};
keys  = {'pi','lempc','nempc'};
res   = cell(1,3);
for i = 1:3
    res{i} = closedloop(keys{i},S,mpc,nmpc,pi0,est);
end

%% Performance
c    = cfun(t);
fprintf('\n%-22s %10s %10s %12s %12s %10s\n','controller','cost','volume','max viol.','viol. int.','CPU/step')
fprintf('%-22s %10s %10s %12s %12s %10s\n','','[price]','[L]','[cm]','[cm min]','[ms]')
for i = 1:3
    R    = res{i};
    flow = sum(R.u(:,1:N-1),1);                              % F1+F2 [cm^3/s]
    R.cost = cumsum([0, c(1:N-1).*flow*Ts/1000]);            % cumulative pumping cost
    viol = max(zmin - R.h(1:2,:), 0);                        % against the true limit
    fprintf('%-22s %10.1f %10.0f %12.2f %12.2f %10.1f\n',strrep(names{i},'_{min}','min'), ...
        R.cost(end), sum(flow)*Ts/1000, max(viol(:)), sum(viol(:))*Ts/60, 1000*mean(R.cpu))
    res{i} = R;
end

%% Plots
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
cheap = [0:6:tmin(end)-3; 3:6:tmin(end)];                   % cheap intervals [min]

% 13.1.3 and 13.2.3: one figure per economic MPC
fnames = {'','sim_13_1_linear_empc','sim_13_2_nonlinear_empc'};
ftitles = {'', ...
    'Linear economic MPC with Kalman filter', ...
    'Nonlinear economic MPC with CD-EKF'};
for i = 2:3
    R = res{i};
    nr = 3 + (i == 2);                                      % extra panel: marginal cost
    f = figure('Name',names{i},'Position',[100 100 900 250*nr+80]);
    sgtitle(ftitles{i},'FontWeight','bold')

    subplot(nr,1,1)
    shade(cheap,[25 60]); hold on
    plot(tmin,R.y(1,:),'.','Color',[0.7 0.7 0.7],'HandleVisibility','off')
    plot(tmin,R.y(2,:),'.','Color',[0.7 0.7 0.7])
    plot(tmin,R.h(1,:),'LineWidth',1.3)
    plot(tmin,R.h(2,:),'LineWidth',1.3)
    yline(zmin(1),'k--','LineWidth',1)
    ylabel('level [cm]'); ylim([25 60]); grid on
    legend('cheap price','measurements','h_1','h_2','z_{min}','Location','northeast')
    title('Levels in tanks 1 and 2')

    subplot(nr,1,2)
    shade(cheap,[0 500]); hold on
    stairs(tmin,R.u(1,:),'LineWidth',1.2)
    stairs(tmin,R.u(2,:),'LineWidth',1.2)
    ylabel('flow [cm^3/s]'); ylim([0 500]); grid on
    legend('cheap price','F_1','F_2','Location','northeast')
    title('Pump flows F_1, F_2')

    subplot(nr,1,3)
    stairs(tmin,d(1,:),'Color',[0.6 0.75 0.95]); hold on
    stairs(tmin,d(2,:),'Color',[0.95 0.75 0.6])
    plot(tmin,R.dhat(1,:),'LineWidth',1.3,'Color',[0 0.3 0.8])
    plot(tmin,R.dhat(2,:),'LineWidth',1.3,'Color',[0.8 0.3 0])
    ylabel('flow [cm^3/s]'); grid on
    legend('F_3','F_4','F_3 estimate','F_4 estimate','Location','southwest')
    title('Disturbances F_3, F_4 and estimates')

    if i == 2   % Lagrange multiplier of y_1 >= r_1 - v_1: marginal cost of the level limit
        subplot(nr,1,4)
        stairs(tmin,R.mc(1,:),'LineWidth',1.2); hold on
        stairs(tmin,R.mc(2,:),'LineWidth',1.2)
        ylabel('marginal cost [price/cm]'); grid on
        legend('\pi for h_1','\pi for h_2','Location','northeast')
        title('Marginal cost of the minimum level')
    end
    xlabel('time [min]')

    savefig13(f,plotdir,fnames{i})
end

% 13.1.4 and 13.2.4: comparison
f = figure('Name','13 comparison','Position',[100 100 900 980]);
sgtitle('Linear and nonlinear economic MPC vs. PI holding z_{min}', ...
        'FontWeight','bold')
lab = {'h_1 [cm]','h_2 [cm]'};
for j = 1:2
    subplot(4,1,j)
    shade(cheap,[28 40]); hold on
    for i = 1:3, plot(tmin,res{i}.h(j,:),'LineWidth',1.2), end
    yline(zmin(j),'k--','LineWidth',1)
    ylabel(lab{j}); ylim([28 40]); grid on
    if j == 1, legend([{'cheap price'},names,{'z_{min}'}],'Location','northeast'), end
    title(sprintf('Level in tank %d',j))
end
subplot(4,1,3)
shade(cheap,[0 1000]); hold on
for i = 1:3, stairs(tmin,sum(res{i}.u,1),'LineWidth',1.2), end
ylabel('F_1+F_2 [cm^3/s]'); ylim([0 1000]); grid on
title('Total pump flow F_1 + F_2')
subplot(4,1,4)
shade(cheap,[0 1]*1.05*res{1}.cost(end)); hold on
for i = 1:3, plot(tmin,res{i}.cost,'LineWidth',1.2), end
xlabel('time [min]'); ylabel('cumulative cost'); grid on
title('Cumulative pumping cost')
savefig13(f,plotdir,'sim_13_comparison')


%% ---------------------------------------------------------------------
function out = closedloop(key,S,mpc,nmpc,ctrl,est)
% One controller on the nonlinear plant.
    t = S.t; Ts = S.Ts; p = S.p; N = length(t);
    rho = p(12); At = p(5:8);

    x = zeros(4,N); y = zeros(2,N); u = zeros(2,N);
    dhat = nan(2,N); cpu = zeros(1,N-1); mc = nan(2,N);
    x(:,1) = S.x0;

    xa = [S.x0; S.de];          % one-step prediction of [x; d], physical units
    dhat(:,:) = nan;
    P  = est.P0;
    uprev = S.u0;
    xinit = [];
    Nh = S.Nh;
    R  = repmat(S.zlim,1,Nh);                      % r_k, k = 1..N
    off = [S.xe; S.de];                            % linearization point of [x; d]
    ye  = S.xe(1:2)./(rho*At(1:2));

    for k = 1:N-1
        y(:,k) = QuadrupleTankSensor(x(:,k),p) + S.v(:,k);

        % ---- filtering step (measurement update)
        switch key
            case 'lempc'      % dynamic Kalman filter, deviation variables
                [xf,P] = KalmanFilterDynamic(est.kf, xa-off, P, y(:,k)-ye);
                xa = xf + off;
            case 'nempc'      % CD-EKF
                [xa,P] = CDEKFFiltering(y(:,k), xa, P, @(xx) FourTankMeasurement(xx,p), est.R);
        end
        dhat(:,k) = xa(5:6);

        % ---- controller
        c  = repmat(S.cfun(t(k) + (0:Nh-1)*Ts)*Ts/1000,2,1);   % c_k scaled by Ts
        tic
        switch key
            case 'pi'
                [u(:,k),ctrl] = PIDController(ctrl,S.zlim,y(:,k),Ts);
            case 'lempc'      % deviation variables around (xe,ue,de)
                D  = repmat(xa(5:6) - S.de,1,Nh);      % estimate held constant
                [du,info] = elmpcCompute(mpc, xa(1:4)-S.xe, uprev-S.ue, D, R-ye, c, S.rhov, ...
                                         S.umin-S.ue, S.umax-S.ue, S.dumin, S.dumax);
                u(:,k)  = S.ue + du;
                mc(:,k) = info.pi(:,1);
            case 'nempc'
                [u(:,k),info] = enmpcCompute(nmpc, xa(1:4), uprev, xa(5:6), R, c, S.rhov, ...
                                             S.umin, S.umax, S.dumin, S.dumax, p, xinit);
                nU = 2*Nh;                                % shifted warm start
                xinit = [info.x(3:nU); info.x(nU-1:nU); info.x(nU+3:end); info.x(end-1:end)];
        end
        cpu(k) = toc;
        uprev  = u(:,k);

        % ---- plant, d_k constant over the interval
        [~,Xk] = ode15s(@QuadrupleTankProcess,[t(k) t(k+1)],x(:,k),[],u(:,k),S.d(:,k),p);
        x(:,k+1) = max(Xk(end,:)',0);

        % ---- prediction step (time update)
        switch key
            case 'lempc'      % Kalman filter, linear model
                [xp,P] = KalmanFilterPredict(est.kf, xa-off, P, u(:,k)-S.ue);
                xa = xp + off;
            case 'nempc'      % CD-EKF, nonlinear model
                [xa,P] = CDEKFPredictionERK1( ...
                    @(tt,xx,uu) FourTankAugDrift(tt,xx,uu,p,[0;0],[0;0]), ...
                    @(tt,xx,uu) est.sigma, [0 Ts], est.dt, xa, P, u(:,k));
        end
    end
    y(:,N) = QuadrupleTankSensor(x(:,N),p) + S.v(:,N);
    u(:,N) = u(:,N-1);

    out.x = x; out.h = x./(rho*At); out.y = y; out.u = u;
    out.dhat = dhat; out.cpu = cpu; out.mc = mc;
end

function shade(iv,yl)
% light background for the cheap-price intervals iv = [start; stop] in min
    for i = 1:size(iv,2)
        hp = patch(iv([1 2 2 1],i),yl([1 1 2 2]),[0.88 0.95 0.88],'EdgeColor','none');
        if i > 1, hp.HandleVisibility = 'off'; end
        hold on
    end
    set(gca,'Layer','top')
end

function savefig13(f,plotdir,name)
    try, theme(f,'light'), catch, end
    exportgraphics(f,fullfile(plotdir,[name '.png']),'Resolution',150)
    try
        exportgraphics(f,fullfile(plotdir,[name '.pdf']),'ContentType','vector')
    catch ME
        warning('PDF export of %s failed: %s',name,ME.message)
    end
end
