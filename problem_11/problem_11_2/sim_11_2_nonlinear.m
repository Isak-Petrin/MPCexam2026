%% Problem 11.2 - unconstrained MPC on the nonlinear four tank model
% Repeats two simulations from Problem 8 with the nonlinear model (Problem 2.1)
% as process. The controllers are unchanged: linear MPC + augmented static
% Kalman filter, from the linearized (p5) and the identified (p4) model.
%
%   1  tuning iterations (sim_8_2_tuning_study.m): +10 cm setpoint step in h1,
%      four weights, NO noise
%   2  setpoint and disturbance steps with noise (sim_8_3_states_controls.m).
%      Same seed and same order of the randn calls, so v_k and w_k are the
%      same realization as in Problem 8.3: SDE noise for the p5 controller
%      (Euler-Maruyama) and piecewise constant noise for the p4 controller.
%
% Part 1 of Problem 8.2 used the true state. The nonlinear process has no
% exact six-state counterpart, so the Kalman filter is used here. On the linear
% model without noise the two are identical (the estimate is exact), which is
% why the linear results printed below equal those of Problem 8.
%
% Each run is done with both processes to print the difference.
% Run problem_8_2/sim_8_2_mpc_design.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(root,'problem_8'));                   % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % nonlinear model, parameters
addpath(fullfile(root,'problem_2','problem_2_4'));     % SDEsolverExplicitExplicit
addpath(fullfile(root,'problem_6'));                   % Kalman filter, realizations

QuadrupleTankParameters                                % xs, us, ds, zs, p, sigma, Rvv, seed
S   = load(fullfile(root,'problem_8','problem_8_2','data','mpc_8_2.mat'));
P4  = load(fullfile(root,'problem_4','data','tf_identification.mat'), 'Kid', 'Tid');
des = S.des;  Ts = S.Ts;
r4  = Problem4Physical(P4.Kid,P4.Tid,gamma1,gamma2,Ts,rho,At);

map  = {eye(4), r4.M};                                 % controller states -> masses
lin  = {des(1), r4};                                   % four-state linear process
rA   = rho*At;

% processes: x_{k+1} = plant(x_k, F_k, d_k, k) in physical variables
nonl = @(m) @(x,F,d,k) rk4step(x,F,d,p,Ts);
linp = @(m) @(x,F,d,k) xs + lin{m}.Ad*(x-xs) + lin{m}.Bd*(F-us) + lin{m}.Ed*(d-ds);
proc = {nonl, linp};
pname = {'nonlinear','linear'};

plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
umax = 500;                                            % [cm^3/s] only shown, not enforced
zlab = {'h_1 [cm]','h_2 [cm]'};
ulab = {'F_1 [cm^3/s]','F_2 [cm^3/s]'};

%% 1) Tuning iterations, no noise
wIter = [0.32 0.1 0.02 0.05];                          % [s/cm^3] as in Problem 8.2
rSpec = 10;                                            % [cm]
Nk    = 120;
t     = (0:Nk-1)*Ts/60;
r     = [rSpec;0]*ones(1,Nk);
cT = [0.494 0.184 0.556; 0 0.6 0.3; 0.850 0.325 0.098; 0 0.447 0.741];

fprintf('+%g cm step in h1, no noise\n%-30s %6s %-10s %9s %9s %9s %8s %8s %9s\n', rSpec, ...
        'model','wdu','process','settling','oversh.','max|dh2|','peak F1','min F2','end err');
for m = 1:numel(des)
    fig = figure('Name',['11.2 iterations, ' des(m).name],'Position',[100 100 1000 600]);
    for j = 1:numel(wIter)
        D     = des(m);
        D.mpc = UnconstrainedMPCDesign(D.Ad,D.Bd,D.Cz,D.Ed,S.N,S.Wz,wIter(j)*eye(2));
        for c = 1:2
            o = closedloop(D,proc{c}(m),map{m},r,zeros(2,Nk),zeros(2,Nk),xs,us,ds,zs,rA);
            e = o.H(1:2,:) - zs - r;
            last = find(max(abs(e),[],1) > 0.02*rSpec,1,'last');
            fprintf('%-30s %6g %-10s %9.2f %9.2f %9.2f %8.0f %8.0f %9.3f\n', D.name, wIter(j), pname{c}, ...
                last*Ts/60, max(e(1,:)), max(abs(e(2,:))), max(o.F(1,:)), min(o.F(2,:)), max(abs(e(:,end))));
            if c == 1
                for i = 1:2
                    subplot(2,2,i),   plot(t,o.H(i,:),'Color',cT(j,:),'LineWidth',1.3); hold on
                    subplot(2,2,2+i), stairs(t,o.F(i,:),'Color',cT(j,:),'LineWidth',1.3); hold on
                end
            end
        end
    end
    for i = 1:2
        subplot(2,2,i)
        plot([0 10],(zs(i)+rSpec*(i==1))*[1 1],'k--','LineWidth',1.0)
        grid on; box on; xlim([0 10]); ylabel(zlab{i}); title(['Nonlinear process, MPC: ' des(m).name(1:15)])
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
    savefigs(fig,plotdir,['sim_11_2_' des(m).tag '_iterations'])
end

%% 2) Setpoint and disturbance steps with the noise realization of Problem 8.3
tfinal = 45*60;
t      = 0:Ts:tfinal;   tmin = t/60;   Nt = length(t);
r      = [5*(t >= 2*60);   5*(t >= 15*60)];            % [cm]
dstep  = [20*(t >= 25*60); 20*(t >= 35*60)];           % [cm^3/s]
c1 = [0 0.447 0.741];  c2 = [0.850 0.325 0.098];  cY = [0.7 0.7 0.7];

fprintf('\nSetpoint and disturbance steps with noise\n%-30s %-10s %8s %8s %12s %12s %26s\n', 'model','process', ...
        'RMS e1','RMS e2','F1 range','F2 range','RMS estimation err h1..h4');
for m = 1:numel(des)
    rng(seed);                                         % same realization as Problem 8.3
    v = chol(Rvv,'lower')*randn(2,Nt);
    [w,n] = ProcessNoise(des(m),Nt,Ts);
    linear = linp(m);
    if strcmp(des(m).noise,'piecewise')
        plant = {nonl(m), linear};  ddev = dstep + n;
    else
        plant = {@(x,F,d,k) emstep(x,F,d,p,sigma,n(:,:,k),Ts), ...
                 @(x,F,d,k) linear(x,F,d,k) + w(:,k)};  ddev = dstep;
    end
    out = cell(1,2);
    for c = 1:2
        o = closedloop(des(m),plant{c},map{m},r,ddev,v,xs,us,ds,zs,rA);
        out{c} = o;
        fprintf('%-30s %-10s %8.2f %8.2f %6.0f-%5.0f %6.0f-%5.0f %8.2f %5.2f %5.2f %5.2f\n', des(m).name, pname{c}, ...
            sqrt(mean((o.H(1:2,:)-zs-r).^2,2)), min(o.F(1,:)), max(o.F(1,:)), min(o.F(2,:)), max(o.F(2,:)), ...
            sqrt(mean((o.He-o.H).^2,2)));
    end
    fprintf('   largest difference nonlinear - linear: h1..h4 %.2f %.2f %.2f %.2f cm, F1 F2 %.1f %.1f cm^3/s\n', ...
            max(abs(out{1}.H-out{2}.H),[],2), max(abs(out{1}.F-out{2}.F),[],2));
    late = tmin >= 40;
    fprintf('   mean estimation error 40-45 min, nonlinear: h1..h4 %.2f %.2f %.2f %.2f cm\n', ...
            mean(out{1}.He(:,late)-out{1}.H(:,late),2));
    o  = out{1};
    dF = diff([us o.F],1,2);
    ttl = ['Nonlinear process, MPC: ' des(m).name(1:15)];

    fig = figure('Name',['11.2 states, ' des(m).name],'Position',[100 100 1000 600]);
    for i = 1:4
        subplot(2,2,i)
        lg = {};
        if i <= 2
            plot(tmin,o.Y(i,:),'.','Color',cY,'MarkerSize',5); hold on
            lg = {'measurement'};
        end
        plot(tmin,o.H(i,:),'Color',c1,'LineWidth',1.4); hold on
        plot(tmin,o.He(i,:),'Color',c2,'LineWidth',1.0)
        lg = [lg {'true','estimate'}]; %#ok<AGROW>
        if i <= 2
            stairs(tmin,zs(i)+r(i,:),'k--','LineWidth',1.0)
            lg = [lg {'setpoint'}]; %#ok<AGROW>
            title(ttl)
        else
            title('not measured')
            xlabel('time [min]')
        end
        grid on; box on; xlim([0 45]); ylabel(sprintf('h_%d [cm]',i))
        if i == 1 || i == 3, legend(lg,'Location','southeast'), end
    end
    savefigs(fig,plotdir,['sim_11_2_' des(m).tag '_states'])

    fig = figure('Name',['11.2 controls, ' des(m).name],'Position',[100 100 1000 600]);
    for i = 1:2
        subplot(2,2,i)
        stairs(tmin,o.F(i,:),'Color',c1,'LineWidth',1.3); hold on
        plot([0 45],[0 0],'k:',[0 45],[umax umax],'k:','LineWidth',1.3)
        grid on; box on; xlim([0 45]); ylim([-20 520]); ylabel(ulab{i})
        title(ttl)
        if i == 1, legend({'pump flow','pump limits (not enforced)'},'Location','southeast'), end
        subplot(2,2,2+i)
        stairs(tmin,dF(i,:),'Color',c1,'LineWidth',1.0)
        grid on; box on; xlim([0 45]); ylabel(sprintf('\\DeltaF_%d [cm^3/s]',i)); xlabel('time [min]')
    end
    savefigs(fig,plotdir,['sim_11_2_' des(m).tag '_controls'])
end

%% Local functions
function o = closedloop(D,plant,M,r,ddev,v,xs,us,ds,zs,rA)
% Offset-free linear MPC on the process x_{k+1} = plant(x_k,F_k,d_k,k).
% D: controller design, M: map from controller states to mass deviations.
% ddev = d - ds and v are the disturbance and measurement noise sequences.
Nt = size(r,2);
nx = size(D.Ad,1);
x  = xs;  xp = zeros(nx+2,1);  u = zeros(2,1);
o.H = zeros(4,Nt);  o.He = zeros(4,Nt);  o.Y = zeros(2,Nt);  o.F = zeros(2,Nt);
for k = 1:Nt
    h  = x./rA;
    y  = h(1:2) + v(:,k);
    xf = KalmanFilterStatic(D.kf,xp,y-zs);
    u  = UnconstrainedMPCCompute(D.mpc,xf(1:nx),u,r(:,k),xf(nx+1:end));
    xp = KalmanFilterPredict(D.kf,xf,[],u);
    F  = us + u;                                       % physical pump flow
    o.H(:,k) = h;   o.He(:,k) = (xs + M*xf(1:nx))./rA;
    o.Y(:,k) = y;   o.F(:,k)  = F;
    x  = plant(x,F,ds+ddev(:,k),k);                     % F is applied directly
end
end

function x = rk4step(x,F,d,p,Ts)
% one sample of the nonlinear model with constant F and d (RK4, 1 s steps)
n = ceil(Ts);  dt = Ts/n;
f = @(x) QuadrupleTankProcess(0,x,F,d,p);
for i = 1:n
    k1 = f(x);  k2 = f(x+dt/2*k1);  k3 = f(x+dt/2*k2);  k4 = f(x+dt*k3);
    x  = x + dt/6*(k1+2*k2+2*k3+k4);
end
end

function x = emstep(x,F,d,p,sigma,dW,Ts)
% one sample of the nonlinear SDE model (Euler-Maruyama, Problem 2.3)
G = [zeros(2); p(end)*diag(sigma)];                    % rho*sigma on tanks 3 and 4
W = [zeros(2,1) cumsum(dW,2)];
T = linspace(0,Ts,size(W,2));
X = SDEsolverExplicitExplicit(@(t,x) QuadrupleTankProcess(t,x,F,d,p), @(t,x) G, T, x, W);
x = X(:,end);
end

function savefigs(fig,plotdir,name)
try, theme(fig,'light'), catch, end
exportgraphics(fig, fullfile(plotdir,[name '.png']), 'Resolution', 150)
exportgraphics(fig, fullfile(plotdir,[name '.pdf']), 'ContentType', 'vector')
end
