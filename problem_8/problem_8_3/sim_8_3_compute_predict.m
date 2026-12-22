%% Problem 8.3 - compute and prediction function of the unconstrained MPC
% One MPC step (Lecture 7, "MPC Compute"):
%
%   1  physical -> deviation variables          y - hs
%   2  Kalman filter, measurement update        KalmanFilterStatic
%   3  regulator                                UnconstrainedMPCCompute
%   4  deviation -> physical variables          us + u
%   5  Kalman filter, time update with u_k      KalmanFilterPredict
%
% UnconstrainedMPCPredict gives the outputs that the MPC expects at sample k.
%
% Scenario: +5 cm in h1 at 2 min, +5 cm in h2 at 15 min (as in Problem 3.3),
% +20 cm^3/s in F3 at 25 min and in F4 at 35 min (sizes as in Problem 6.3).
% F3, F4 and the measurements are noisy (Problem 2.2). The plant is the same
% linear model as the controller; the nonlinear plant is Problem 11.
%
% Two versions are compared:
%   offset-free : filter with integrating disturbances, D = dhat in the MPC
%   plain       : filter without disturbance states, D = 0 in the MPC
%
% Run sim_8_2_mpc_design.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters
addpath(fullfile(root,'problem_6'));                   % Kalman filter functions

QuadrupleTankParameters                                % us, ds, zs, Rdd, Rvv, seed
S   = load(fullfile(here,'..','problem_8_2','data','mpc_8_2.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Settings (CHOICE)
preview  = false;                  % true: the MPC knows future setpoint changes
tfinal   = 45*60;                  % [s]
t        = 0:Ts:tfinal;
tmin     = t/60;
Nt       = length(t);
tpred    = [2 5 15 25 27 35]*60;   % [s] samples where the prediction is stored
umin     = 0;  umax = 500;         % [cm^3/s] pump limits (Problem 3.3), only for reporting

r = zeros(2,Nt+N);                 % setpoints, extended by one horizon
tr = (0:Nt+N-1)*Ts;
r(1, tr >=  2*60) = 5;             % [cm]
r(2, tr >= 15*60) = 5;
dstep = zeros(2,Nt);
dstep(1, t >= 25*60) = 20;         % [cm^3/s] F3
dstep(2, t >= 35*60) = 20;         % [cm^3/s] F4

win     = {[10 15],[20 25],[30 35],[40 45]};           % steady-state windows
winName = {'after h1 step','after h2 step','after F3 step','after F4 step'};

%% Closed-loop simulation
res = cell(numel(des),2);             % rows: models, columns: offset-free, plain
for m = 1:numel(des)
    M   = des(m);
    nx  = size(M.Ad,1);
    kfP = KalmanFilterDesign(M.Ad,M.Bd,M.C,M.Ed,Rdd,Rvv);      % plain filter (6.2)
    filters = {M.kf, kfP};                                     % offset-free, plain

    rng(seed);                                                 % same noise in all runs
    v = chol(Rvv,'lower')*randn(2,Nt);
    w = chol(Rdd,'lower')*randn(2,Nt);

    for f = 1:2
        kf = filters{f};
        x  = zeros(nx,1);                      % plant state
        xp = zeros(size(kf.A,1),1);            % x_{0|-1}
        u  = zeros(2,1);                       % u_{-1}
        o  = struct('Z',zeros(2,Nt),'Y',zeros(2,Nt),'U',zeros(2,Nt),'dh',zeros(2,Nt));
        o.pred = struct('t',{},'Z',{});
        for k = 1:Nt
            % --- measurement (physical variables)
            z = zs + M.Cz*x;
            y = zs + M.C*x + v(:,k);

            % --- MPC step
            dy = y - zs;                                       % 1
            xf = KalmanFilterStatic(kf,xp,dy);                 % 2
            if f == 1, dh = xf(nx+1:end); else, dh = zeros(2,1); end
            if preview, R = r(:,k+1:k+N); else, R = r(:,k); end
            [u,Uk] = UnconstrainedMPCCompute(M.mpc,xf(1:nx),u,R,dh);   % 3
            F  = us + u;                                       % 4
            xp = KalmanFilterPredict(kf,xf,[],u);              % 5

            if any(abs(t(k)-tpred) < Ts/2)
                o.pred(end+1) = struct('t', t(k)/60 + (1:N)*Ts/60, ...
                     'Z', zs + UnconstrainedMPCPredict(M.mpc,xf(1:nx),Uk,dh));
            end

            % --- plant (linear model)
            o.Z(:,k) = z;  o.Y(:,k) = y;  o.U(:,k) = F;  o.dh(:,k) = dh;
            x = M.Ad*x + M.Bd*(F-us) + M.Ed*(dstep(:,k) + w(:,k));
        end
        res{m,f} = o;
    end
end

%% Results
rk = zs + r(:,1:Nt);
vname = {'offset-free','plain'};
for m = 1:numel(des)
    fprintf('\n=================== %s ===================\n', des(m).name);
    fprintf('Mean tracking error z - r [cm]\n%-16s', '');
    fprintf('%14s %8s', 'offset-free h1','h2', 'plain h1','h2');  fprintf('\n');
    for i = 1:numel(win)
        iw = tmin >= win{i}(1) & tmin < win{i}(2);
        fprintf('%-16s', winName{i});
        for f = 1:2
            fprintf('%14.2f %8.2f', mean(res{m,f}.Z(:,iw)-rk(:,iw),2));
        end
        fprintf('\n');
    end
    fprintf('%-12s %10s %10s %12s %18s %18s\n','version','IAE h1','IAE h2','sum|du|','F1 min/max','F2 min/max');
    for f = 1:2
        o = res{m,f};
        iae = Ts*sum(abs(rk-o.Z),2)/60;                        % [cm*min]
        mov = sum(sum(abs(diff(o.U,1,2))));                    % [cm^3/s]
        fprintf('%-12s %10.1f %10.1f %12.0f %9.0f/%8.0f %9.0f/%8.0f\n', vname{f}, iae, mov, ...
                [min(o.U,[],2) max(o.U,[],2)]');
    end
    o = res{m,1};
    fprintf('Samples where the offset-free MPC violates [%g, %g] cm^3/s: F1 %d, F2 %d (of %d)\n', ...
            umin, umax, sum(o.U < umin | o.U > umax, 2), Nt);
end

%% Plots
c1 = [0 0.447 0.741];  c2 = [0.850 0.325 0.098];
cY = [0.7 0.7 0.7];    cP = [0.494 0.184 0.556];
zlab = {'h_1 [cm]','h_2 [cm]'};
ulab = {'F_1 [cm^3/s]','F_2 [cm^3/s]'};
dlab = {'F_3 [cm^3/s]','F_4 [cm^3/s]'};
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end

for m = 1:numel(des)
    o = res{m,1};  q = res{m,2};
    figs = {};

    % ---------- closed loop: outputs, inputs, disturbances
    figs{1} = figure('Name',['8.3 closed loop, ' des(m).name],'Position',[100 100 1100 800]);
    for i = 1:2
        subplot(3,2,i)
        h0 = plot(tmin, o.Y(i,:), '.', 'Color', cY, 'MarkerSize', 5); hold on
        h1 = plot(tmin, q.Z(i,:), 'Color', c2, 'LineWidth', 1.0);
        h2 = plot(tmin, o.Z(i,:), 'Color', c1, 'LineWidth', 1.3);
        h3 = stairs(tmin, rk(i,:), 'k--', 'LineWidth', 1.0);
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(zlab{i})
        title(des(m).name)
        if i == 1
            legend([h0 h1 h2 h3], {'measurement (offset-free run)','plain','offset-free','setpoint'}, ...
                   'Location','southeast')
        end

        subplot(3,2,2+i)
        stairs(tmin, q.U(i,:), 'Color', c2, 'LineWidth', 0.8); hold on
        stairs(tmin, o.U(i,:), 'Color', c1, 'LineWidth', 1.1);
        plot([0 tfinal/60], [umin umin], 'k:', [0 tfinal/60], [umax umax], 'k:', 'LineWidth', 1.0);
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(ulab{i})
        if i == 1, title('inputs (dotted: pump limits, not enforced)'), end

        subplot(3,2,4+i)
        h1 = stairs(tmin, ds(i)+dstep(i,:), 'k-', 'LineWidth', 1.2); hold on
        h2 = plot(tmin, ds(i)+o.dh(i,:), 'Color', c1, 'LineWidth', 1.1);
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(dlab{i}); xlabel('time [min]')
        if i == 1, legend([h1 h2], {'true mean','estimate'}, 'Location','northwest'), end
    end

    % ---------- prediction function against the realized closed loop
    figs{2} = figure('Name',['8.3 predictions, ' des(m).name],'Position',[100 100 1100 600]);
    for i = 1:2
        subplot(2,1,i)
        h1 = stairs(tmin, rk(i,:), 'k--', 'LineWidth', 1.0); hold on
        h2 = plot(tmin, o.Z(i,:), 'Color', c1, 'LineWidth', 1.4);
        for j = 1:numel(o.pred)
            h3 = plot(o.pred(j).t, o.pred(j).Z(i,:), '--', 'Color', cP, 'LineWidth', 1.1);
            ik = round((o.pred(j).t(1)-Ts/60)*60/Ts) + 1;
            h4 = plot(tmin(ik), o.Z(i,ik), 'o', 'Color', cP, 'MarkerFaceColor', cP, 'MarkerSize', 4);
        end
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(zlab{i})
        if i == 1
            title(['MPC predictions over the horizon, ' des(m).name])
            legend([h1 h2 h3 h4], {'setpoint','realized','prediction made at sample k','sample k'}, ...
                   'Location','southeast')
        else
            xlabel('time [min]')
        end
    end

    names = {'closedloop','predictions'};
    for f = 1:numel(figs)
        try, theme(figs{f},'light'), catch, end
        name = ['sim_8_3_' des(m).tag '_' names{f}];
        exportgraphics(figs{f}, fullfile(plotdir,[name '.png']), 'Resolution', 150)
        exportgraphics(figs{f}, fullfile(plotdir,[name '.pdf']), 'ContentType', 'vector')
    end
end
