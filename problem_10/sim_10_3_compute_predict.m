%% Problem 10.3 - compute and prediction function, soft output constraints
% Closed loop with Kalman filter and noise (offset-free), as in Problems 8.3 and 9.3:
% SDE noise for the Problem 5 model, piecewise noise for the Problem 4 model.
%
% Scenario (times as in Problem 8.3, both final setpoints are above zmax = 60 cm):
%   +20 cm in h1 at 2 min, +5 cm in h2 at 15 min,
%   +20 cm^3/s in the mean of F3 at 25 min and of F4 at 35 min.
% The input constrained MPC (Problem 9) is simulated with the same noise.
%
% Figures for each model:
%   comparison   as in Problem 9.3: input constrained vs. soft constrained MPC
%   closedloop   as in Problem 8.3: levels, pump flows, disturbances and estimates
%   predictions  as in Problem 8.3: predictions against the realized levels
%
% Run sim_10_2_soft_constrained.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
addpath(here, fullfile(root,'problem_6'), fullfile(root,'problem_7'), ...
        fullfile(root,'problem_8'), fullfile(root,'problem_9'), ...
        fullfile(root,'problem_2','problem_2_1'));

QuadrupleTankParameters                                % us, ds, zs, Rvv, seed
S = load(fullfile(here,'data','mpc_10.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Scenario (CHOICE)
tend  = 45;                                            % [min]
t     = 0:Ts:tend*60;   tmin = t/60;   Nt = length(t);
r     = [20*(t >=  2*60); 5*(t >= 15*60)];             % [cm]
dstep = [20*(t >= 25*60); 20*(t >= 35*60)];            % [cm^3/s]
tpred = [2 5 15 25 27 35]*60;                          % [s] samples with stored predictions
jcomp = [1 4 5];                                       % predictions in the comparison (2, 25, 27 min)
rk    = zs + r;                                        % setpoints, physical [cm]

win     = {[10 15],[20 25],[30 35],[40 45]};           % settled periods [min]
winName = {'after h1 step','after h2 step','after F3 step','after F4 step'};
cname   = {'input constrained','soft constrained'};

%% Closed-loop simulation
res = cell(numel(des),2);                              % columns: input constrained, soft
dn  = cell(1,numel(des));                              % noise realizations
for m = 1:numel(des)
    M  = des(m);
    nx = size(M.Ad,1);
    rng(seed);                                         % same noise for both controllers
    v = chol(Rvv,'lower')*randn(2,Nt);
    [w,dn{m}] = ProcessNoise(M,Nt,Ts);

    for c = 1:2
        x = zeros(nx,1);  xp = zeros(nx+2,1);  u = zeros(2,1);
        o = struct('Z',zeros(2,Nt),'Y',zeros(2,Nt),'F',zeros(2,Nt),'dh',zeros(2,Nt));
        o.pred = struct('k',{},'Z',{},'F',{});
        for k = 1:Nt
            o.Z(:,k) = zs + M.Cz*x;                                   % true levels
            y  = M.C*x + v(:,k);                                      % measurement
            xf = KalmanFilterStatic(M.kf,xp,y);                       % measurement update
            xh = xf(1:nx);  dh = xf(nx+1:end);
            if c == 1
                [u,Uk] = InputConstrainedMPCCompute(M.mpc,xh,u,r(:,k),dh);  % ignores rmin, rmax
            else
                [u,Uk] = SoftConstrainedMPCCompute(M.mpc,xh,u,r(:,k),dh);
            end
            xp = KalmanFilterPredict(M.kf,xf,[],u);                   % time update
            if any(abs(t(k)-tpred) < Ts/2)
                o.pred(end+1) = struct('k',k, 'F',us+Uk, ...
                                'Z',zs+UnconstrainedMPCPredict(M.mpc,xh,Uk,dh));
            end
            o.Y(:,k) = zs + y;  o.F(:,k) = us + u;  o.dh(:,k) = dh;
            x = M.Ad*x + M.Bd*u + M.Ed*dstep(:,k) + w(:,k);
        end
        res{m,c} = o;
    end
end

%% Results
for m = 1:numel(des)
    fprintf('\n%s: mean levels [cm], zmax = [%g %g]\n%-16s', des(m).name, S.zmax, '');
    fprintf('%24s h1 %6s', cname{1}, 'h2');  fprintf('%24s h1 %6s\n', cname{2}, 'h2');
    for i = 1:numel(win)
        iw = tmin >= win{i}(1) & tmin < win{i}(2);
        fprintf('%-16s', winName{i});
        for c = 1:2, fprintf('%27.2f %6.2f', mean(res{m,c}.Z(:,iw),2)); end
        fprintf('\n');
    end
    for c = 1:2
        o = res{m,c};
        fprintf('%-18s: max h1 %.2f, max h2 %.2f, F1 %.0f-%.0f, F2 %.0f-%.0f cm^3/s\n', cname{c}, ...
                max(o.Z,[],2), min(o.F(1,:)), max(o.F(1,:)), min(o.F(2,:)), max(o.F(2,:)));
    end
end

%% Plots
cU = [0.6 0.6 0.6];  cC = [0 0.447 0.741];  cP = [0.850 0.325 0.098];
cY = [0.7 0.7 0.7];  cV = [0.494 0.184 0.556];
zlab = {'h_1 [cm]','h_2 [cm]'};
ulab = {'F_1 [cm^3/s]','F_2 [cm^3/s]'};
dlab = {'F_3 [cm^3/s]','F_4 [cm^3/s]'};
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end

for m = 1:numel(des)
    o9 = res{m,1};  o = res{m,2};
    figs = cell(1,3);

    % ---------- comparison with the input constrained MPC (as in Problem 9.3)
    figs{1} = figure('Name',['10.3 comparison, ' des(m).name],'Position',[100 100 1100 650]);
    for i = 1:2
        subplot(2,2,i);  hold on
        h1 = plot(tmin,o9.Z(i,:),'Color',cU,'LineWidth',1.2);
        h2 = plot(tmin,o.Z(i,:),'Color',cC,'LineWidth',1.4);
        h4 = stairs(tmin,rk(i,:),'k--','LineWidth',1.0);
        h5 = plot([0 tend],S.zmax(i)*[1 1],'r:','LineWidth',1.5);
        for P = o.pred(jcomp)
            h3 = plot(tmin(P.k)+(1:N)*Ts/60, P.Z(i,:), '--','Color',cP,'LineWidth',1.2);
        end
        grid on; box on; xlim([0 tend]); ylabel(zlab{i})
        if i == 1
            title(des(m).name)
            legend([h1 h2 h3 h4 h5],{'input constrained MPC','soft constrained MPC', ...
                   'prediction (at 2, 25, 27 min)','setpoint','z_{max}'},'Location','southeast')
        end

        subplot(2,2,2+i);  hold on
        stairs(tmin,o9.F(i,:),'Color',cU,'LineWidth',1.2)
        stairs(tmin,o.F(i,:),'Color',cC,'LineWidth',1.4)
        plot([0 tend],S.Fmax(i)*[1 1],'k:','LineWidth',1.3)
        for P = o.pred(jcomp)
            stairs(tmin(P.k)+(0:N-1)*Ts/60, P.F(i,:), '--','Color',cP,'LineWidth',1.2);
        end
        grid on; box on; xlim([0 tend]); ylabel(ulab{i}); xlabel('time [min]')
        if i == 1, title('dotted: pump limit'), end
    end

    % ---------- closed loop: outputs, inputs, disturbances (as in Problem 8.3)
    figs{2} = figure('Name',['10.3 closed loop, ' des(m).name],'Position',[100 100 1100 800]);
    for i = 1:2
        subplot(3,2,i);  hold on
        h1 = plot(tmin,o.Y(i,:),'.','Color',cY,'MarkerSize',5);
        h2 = plot(tmin,o.Z(i,:),'Color',cC,'LineWidth',1.3);
        h3 = stairs(tmin,rk(i,:),'k--','LineWidth',1.0);
        h4 = plot([0 tend],S.zmax(i)*[1 1],'r:','LineWidth',1.5);
        grid on; box on; xlim([0 tend]); ylabel(zlab{i}); title(des(m).name)
        if i == 1
            legend([h1 h2 h3 h4],{'measurement','soft constrained MPC','setpoint','z_{max}'}, ...
                   'Location','southeast')
        end

        subplot(3,2,2+i);  hold on
        stairs(tmin,o.F(i,:),'Color',cC,'LineWidth',1.1)
        plot([0 tend],S.Fmin(i)*[1 1],'k:',[0 tend],S.Fmax(i)*[1 1],'k:','LineWidth',1.0)
        grid on; box on; xlim([0 tend]); ylabel(ulab{i})
        if i == 1, title('inputs (dotted: pump limits, enforced)'), end

        subplot(3,2,4+i);  hold on
        hr = [];  lab = {'true mean','estimate of the mean'};
        if strcmp(des(m).noise,'piecewise')            % SDE noise is white: no flow value to plot
            hr  = stairs(tmin,ds(i)+dstep(i,:)+dn{m}(i,:),'Color',cY,'LineWidth',0.6);
            lab = [{'realization d_k'}, lab]; %#ok<AGROW>
        end
        h1 = stairs(tmin,ds(i)+dstep(i,:),'k-','LineWidth',1.2);
        h2 = plot(tmin,ds(i)+o.dh(i,:),'Color',cC,'LineWidth',1.1);
        grid on; box on; xlim([0 tend]); ylabel(dlab{i}); xlabel('time [min]')
        if i == 1, legend([hr h1 h2],lab,'Location','northwest'), end
    end

    % ---------- predictions against the realized closed loop (as in Problem 8.3)
    figs{3} = figure('Name',['10.3 predictions, ' des(m).name],'Position',[100 100 1100 600]);
    for i = 1:2
        subplot(2,1,i);  hold on
        h1 = stairs(tmin,rk(i,:),'k--','LineWidth',1.0);
        h2 = plot(tmin,o.Z(i,:),'Color',cC,'LineWidth',1.4);
        h5 = plot([0 tend],S.zmax(i)*[1 1],'r:','LineWidth',1.5);
        for P = o.pred
            h3 = plot(tmin(P.k)+(1:N)*Ts/60, P.Z(i,:), '--','Color',cV,'LineWidth',1.1);
            h4 = plot(tmin(P.k),o.Z(i,P.k),'o','Color',cV,'MarkerFaceColor',cV,'MarkerSize',4);
        end
        grid on; box on; xlim([0 tend]); ylabel(zlab{i})
        if i == 1
            title(['MPC predictions over the horizon, ' des(m).name])
            legend([h1 h2 h3 h4 h5],{'setpoint','realized','prediction made at sample k', ...
                   'sample k','z_{max}'},'Location','southeast')
        else
            xlabel('time [min]')
        end
    end

    names = {'comparison','closedloop','predictions'};
    for f = 1:numel(figs)
        try, theme(figs{f},'light'), catch, end
        name = ['sim_10_3_' des(m).tag '_' names{f}];
        exportgraphics(figs{f}, fullfile(plotdir,[name '.pdf']), 'ContentType','vector')
        exportgraphics(figs{f}, fullfile(plotdir,[name '.png']), 'Resolution',150)
    end
end
