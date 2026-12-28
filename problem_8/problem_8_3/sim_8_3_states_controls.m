%% Problem 8.3 - setpoints, states and controls over time in physical variables
% Same scenario, noise and offset-free MPC as sim_8_3_compute_predict.m, but
% with all four tank levels. The Problem 4 MPC runs on its six deviation states;
% the plots use the physical state
%
%   x = xs + M*X6,   h_i = x_i/(rho*A_i)            (Problem4Physical)
%
% The plant is the linear model of the controller, written in the four masses.
%
% Run problem_8_2/sim_8_2_mpc_design.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters
addpath(fullfile(root,'problem_6'));                   % Kalman filter, realizations

QuadrupleTankParameters
S   = load(fullfile(here,'..','problem_8_2','data','mpc_8_2.mat'));
P4  = load(fullfile(root,'problem_4','data','tf_identification.mat'), 'Kid', 'Tid');
des = S.des;  Ts = S.Ts;
r4  = Problem4Physical(P4.Kid,P4.Tid,gamma1,gamma2,Ts,rho,At);

% map to the four masses and four-state plant for each controller model
map   = {eye(4), r4.M};
plant = {des(1), r4};

%% Scenario (as in sim_8_3_compute_predict.m)
tfinal = 45*60;
t      = 0:Ts:tfinal;   tmin = t/60;   Nt = length(t);
r      = [5*(t >= 2*60);   5*(t >= 15*60)];            % [cm]
dstep  = [20*(t >= 25*60); 20*(t >= 35*60)];           % [cm^3/s]
umin   = 0;  umax = 500;                               % [cm^3/s] only shown

c1 = [0 0.447 0.741];  c2 = [0.850 0.325 0.098];  cY = [0.7 0.7 0.7];
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end

for m = 1:numel(des)
    D  = des(m);  G = plant{m};  M = map{m};
    nx = size(D.Ad,1);
    rng(seed);
    v = chol(Rvv,'lower')*randn(2,Nt);
    w = chol(Rdd,'lower')*randn(2,Nt);

    x  = xs;                                           % physical plant state [g]
    xp = zeros(nx+2,1);                                % estimator, deviation variables
    u  = zeros(2,1);
    H = zeros(4,Nt);  He = zeros(4,Nt);  Y = zeros(2,Nt);  F = zeros(2,Nt);
    for k = 1:Nt
        h = x./(rho*At);
        y = h(1:2) + v(:,k);
        % --- MPC: physical -> deviation, estimate, regulate, deviation -> physical
        xf = KalmanFilterStatic(D.kf,xp,y-ys);
        u  = UnconstrainedMPCCompute(D.mpc,xf(1:nx),u,r(:,k),xf(nx+1:end));
        xp = KalmanFilterPredict(D.kf,xf,[],u);
        F(:,k)  = us + u;
        % --- store in physical variables
        H(:,k)  = h;
        He(:,k) = (xs + M*xf(1:nx))./(rho*At);
        Y(:,k)  = y;
        % --- plant
        x = xs + G.Ad*(x-xs) + G.Bd*(F(:,k)-us) + G.Ed*(dstep(:,k)+w(:,k));
    end
    dF = diff([us F],1,2);
    fprintf('%s: RMS estimation error h1..h4 = %.2f %.2f %.2f %.2f cm, F1 in [%.0f %.0f], F2 in [%.0f %.0f], max|dF| = %.0f %.0f\n', ...
        D.name, sqrt(mean((He-H).^2,2)), min(F(1,:)), max(F(1,:)), min(F(2,:)), max(F(2,:)), max(abs(dF),[],2));

    %% States
    fig = figure('Name',['8.3 states, ' D.name],'Position',[100 100 1000 600]);
    for i = 1:4
        subplot(2,2,i)
        lg = {};
        if i <= 2
            plot(tmin,Y(i,:),'.','Color',cY,'MarkerSize',5); hold on
            lg = {'measurement'};
        end
        plot(tmin,H(i,:),'Color',c1,'LineWidth',1.4); hold on
        plot(tmin,He(i,:),'Color',c2,'LineWidth',1.0)
        lg = [lg {'true','estimate'}]; %#ok<AGROW>
        if i <= 2
            stairs(tmin,zs(i)+r(i,:),'k--','LineWidth',1.0)
            lg = [lg {'setpoint'}]; %#ok<AGROW>
            title(D.name)
        else
            title('not measured')
            xlabel('time [min]')
        end
        grid on; box on; xlim([0 45]); ylabel(sprintf('h_%d [cm]',i))
        if i == 1 || i == 3, legend(lg,'Location','southeast'), end
    end
    savefigs(fig,plotdir,['sim_8_3_' D.tag '_states'])

    %% Controls
    fig = figure('Name',['8.3 controls, ' D.name],'Position',[100 100 1000 600]);
    for i = 1:2
        subplot(2,2,i)
        stairs(tmin,F(i,:),'Color',c1,'LineWidth',1.3); hold on
        plot([0 45],[umin umin],'k:',[0 45],[umax umax],'k:','LineWidth',1.3)
        grid on; box on; xlim([0 45]); ylim([-20 520]); ylabel(sprintf('F_%d [cm^3/s]',i))
        title(D.name)
        if i == 1, legend({'pump flow','pump limits (not enforced)'},'Location','southeast'), end
        subplot(2,2,2+i)
        stairs(tmin,dF(i,:),'Color',c1,'LineWidth',1.0)
        grid on; box on; xlim([0 45]); ylabel(sprintf('\\DeltaF_%d [cm^3/s]',i)); xlabel('time [min]')
    end
    savefigs(fig,plotdir,['sim_8_3_' D.tag '_controls'])
end

function savefigs(fig,plotdir,name)
try, theme(fig,'light'), catch, end
exportgraphics(fig, fullfile(plotdir,[name '.png']), 'Resolution', 150)
exportgraphics(fig, fullfile(plotdir,[name '.pdf']), 'ContentType', 'vector')
end
