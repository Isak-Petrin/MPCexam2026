%% Problem 10.3 - compute and prediction function, soft output constraints
% Closed loop with Kalman filter and noise, as in Problem 9.3 (offset-free):
% SDE noise for the Problem 5 model, piecewise noise for the Problem 4 model.
%
% Scenario: +20 cm in h1 at 2 min (setpoint above zmax), +20 cm^3/s in the mean
% of F3 at 15 min. The input constrained MPC (Problem 9) has the same noise.
% Run sim_10_2_soft_constrained.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
addpath(here, fullfile(root,'problem_6'), fullfile(root,'problem_7'), ...
        fullfile(root,'problem_8'), fullfile(root,'problem_9'), ...
        fullfile(root,'problem_2','problem_2_1'));

QuadrupleTankParameters                                % us, zs, Rvv, seed
S = load(fullfile(here,'data','mpc_10.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Scenario (CHOICE)
t     = 0:Ts:25*60;   tmin = t/60;   Nt = length(t);
r     = [20*(t >= 2*60);  zeros(1,Nt)];                % [cm]
dstep = [20*(t >= 15*60); zeros(1,Nt)];                % [cm^3/s]
tpred = [2 15 17]*60;                                  % [s] samples with stored predictions

plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
cU = [0.6 0.6 0.6];  cC = [0 0.447 0.741];  cP = [0.850 0.325 0.098];
ylab = {'h_1 [cm]','h_2 [cm]','F_1 [cm^3/s]','F_2 [cm^3/s]'};

for m = 1:numel(des)
    M  = des(m);
    nx = size(M.Ad,1);
    rng(seed);                                         % same noise for both controllers
    v = chol(Rvv,'lower')*randn(2,Nt);
    w = ProcessNoise(M,Nt,Ts);

    %% Closed loop: c = 1 input constrained, c = 2 with soft output constraints
    res = cell(1,2);  pred = {};  cname = {'input constrained','soft constrained'};
    for c = 1:2
        x = zeros(nx,1);  xp = zeros(nx+2,1);  u = zeros(2,1);
        Z = zeros(2,Nt);  F = zeros(2,Nt);
        for k = 1:Nt
            Z(:,k) = M.Cz*x;
            xf = KalmanFilterStatic(M.kf,xp,M.C*x+v(:,k));            % measurement update
            xh = xf(1:nx);  dh = xf(nx+1:end);
            if c == 1
                u = InputConstrainedMPCCompute(M.mpc,xh,u,r(:,k),dh); % ignores rmin, rmax
            else
                [u,Uk] = SoftConstrainedMPCCompute(M.mpc,xh,u,r(:,k),dh);
                if any(t(k) == tpred)
                    pred{end+1} = struct('t',tmin(k),'U',Uk, ...
                                  'Z',UnconstrainedMPCPredict(M.mpc,xh,Uk,dh)); %#ok<SAGROW>
                end
            end
            xp = KalmanFilterPredict(M.kf,xf,[],u);                   % time update
            F(:,k) = us + u;
            x  = M.Ad*x + M.Bd*u + M.Ed*dstep(:,k) + w(:,k);
        end
        res{c} = [zs+Z; F];
        i1 = tmin >= 6 & tmin < 15;  i2 = tmin >= 20;                 % settled periods
        fprintf('%s, %-18s: h1 max %.2f, mean 6-15 min %.2f, mean 20-25 min %.2f | h2 max %.2f | max F1 %.0f\n', ...
                M.tag, cname{c}, max(res{c}(1,:)), mean(res{c}(1,i1)), mean(res{c}(1,i2)), ...
                max(res{c}(2,:)), max(F(1,:)));
    end

    %% Plot
    fig = figure('Name',['10.3 ' M.name],'Position',[100 100 1100 650]);
    for i = 1:4
        subplot(2,2,i);  hold on
        if i <= 2
            h1 = plot(tmin,res{1}(i,:),'Color',cU,'LineWidth',1.2);
            h2 = plot(tmin,res{2}(i,:),'Color',cC,'LineWidth',1.4);
            h4 = stairs(tmin,zs(i)+r(i,:),'k--','LineWidth',1.0);
            h5 = plot(tmin([1 end]),S.zmax(i)*[1 1],'r:','LineWidth',1.5);
        else
            stairs(tmin,res{1}(i,:),'Color',cU,'LineWidth',1.2)
            stairs(tmin,res{2}(i,:),'Color',cC,'LineWidth',1.4)
            plot(tmin([1 end]),S.Fmax(i-2)*[1 1],'k:','LineWidth',1.3)
        end
        for j = 1:numel(pred)
            P = pred{j};
            if i <= 2, h3 = plot(P.t+(1:N)*Ts/60, zs(i)+P.Z(i,:), '--','Color',cP,'LineWidth',1.2);
            else,      stairs(P.t+(0:N-1)*Ts/60, us(i-2)+P.U(i-2,:), '--','Color',cP,'LineWidth',1.2);
            end
        end
        grid on; box on; xlim([0 25]); ylabel(ylab{i})
        if i == 1
            title(M.name)
            legend([h1 h2 h3 h4 h5],{'input constrained MPC','soft constrained MPC', ...
                   'prediction (at 2, 15, 17 min)','setpoint','z_{max}'},'Location','southeast')
        elseif i == 3
            title('dotted: pump limit')
        end
        if i > 2, xlabel('time [min]'), end
    end
    try, theme(fig,'light'), catch, end
    exportgraphics(fig, fullfile(plotdir,['sim_10_3_' M.tag '.pdf']), 'ContentType','vector')
    exportgraphics(fig, fullfile(plotdir,['sim_10_3_' M.tag '.png']), 'Resolution',150)
end
