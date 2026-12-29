%% Problem 10.2 - MPC with input and soft output constraints, both models
% Noise-free tracking of a random, piecewise constant reference, known state.
% Every setpoint is held for 5 min and drawn independently for h1 and h2:
%
%   40 %:  zmax + 5 cm                (above the soft limit)
%   60 %:  uniform on [40 cm, zmax]   (reachable with 0 <= F <= 500 cm^3/s)
%
% Compares three linear slack weights Wt1 (one column each in the plot) with
% the input constrained MPC (Problem 9), which has no output limit.
% Everything except the output limits is reused from Problem 9:
% run sim_9_input_constrained.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
addpath(here, fullfile(root,'problem_7'), fullfile(root,'problem_8'), ...
        fullfile(root,'problem_9'), fullfile(root,'problem_2','problem_2_1'));

QuadrupleTankParameters                                % us, zs, seed
S = load(fullfile(root,'problem_9','data','mpc_9.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Settings (CHOICE)
zmin  = [0; 0];                        % [cm] physical limit: empty tank
zmax  = [60; 60];                      % [cm] assumed tank height 70 cm, 10 cm margin
W2    = 1;                             % quadratic slack weight, Ws2 = Wt2 = W2*I
W1try = [1 10 100];                    % linear slack weights that are compared
W1    = 100;                           % chosen, Ws1 = Wt1 = W1*I

pTop  = 0.4;                           % probability of a setpoint above zmax
dTop  = 5;                             % [cm] distance above zmax
zlow  = 40;                            % [cm] lower end of the uniform distribution
tHold = 5*60;                          % [s] time between setpoint changes
nr    = 9;                             % number of setpoints (45 min)

rmin = zmin - zs;                      % output limits in deviation variables
rmax = zmax - zs;

%% Random reference
rng(seed)
rlev  = zlow + (zmax-zlow).*rand(2,nr);
above = rand(2,nr) < pTop;
rtop  = repmat(zmax+dTop,1,nr);
rlev(above) = rtop(above);             % [cm] physical levels, one column per setpoint
ref   = kron(rlev, ones(1,round(tHold/Ts)));
r     = ref - zs;                      % deviation variables, 2 x Nk
Nk    = size(r,2);

%% Simulation
% The controller does not know future setpoints: r(:,k) is held over the horizon.
nc  = numel(W1try) + 1;                % case 1 is the input constrained MPC
res = cell(numel(des),nc);
for m = 1:numel(des)
    M = des(m);  q9 = M.mpc;
    design = @(w1) SoftConstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,q9.Wz,q9.Wdu, ...
                   S.Fmin-us, S.Fmax-us, -S.dF*[1;1], S.dF*[1;1], ...
                   rmin, rmax, W2*eye(2), w1*eye(2), W2*eye(2), w1*eye(2));
    fprintf('\n%s\n%-18s %8s %8s %18s %10s\n', M.name, 'case', ...
            'max h1','max h2','above zmax [cm min]','time [ms]');
    for c = 1:nc
        x = zeros(size(M.Ad,1),1);  u = zeros(2,1);
        Z = zeros(2,Nk);  U = zeros(2,Nk);  tq = zeros(1,Nk);
        if c > 1, q = design(W1try(c-1)); end
        for k = 1:Nk
            Z(:,k) = M.Cz*x;
            tic
            if c == 1, u = InputConstrainedMPCCompute(q9,x,u,r(:,k));
            else,      u = SoftConstrainedMPCCompute(q,x,u,r(:,k));
            end
            tq(k)  = toc;
            U(:,k) = u;
            x      = M.Ad*x + M.Bd*u;
        end
        if c == 1, name = 'no output limit'; else, name = sprintf('W_{t,1} = %g I',W1try(c-1)); end
        viol = sum(sum(max(Z-rmax,0)))*Ts/60;          % integrated violation, h1 and h2
        fprintf('%-18s %8.2f %8.2f %18.2f %10.1f\n', name, zs(1)+max(Z(1,:)), ...
                zs(2)+max(Z(2,:)), viol, 1000*median(tq));
        res{m,c} = struct('Z',Z,'U',U,'name',name);
    end
    des(m).mpc = design(W1);           % final design
end

if ~exist(fullfile(here,'data'),'dir'), mkdir(fullfile(here,'data')), end
Fmin = S.Fmin;  Fmax = S.Fmax;  dF = S.dF;
save(fullfile(here,'data','mpc_10.mat'),'des','N','Ts','us','zs','Fmin','Fmax','dF', ...
     'zmin','zmax','W1','W2');

%% Plot: one column per weight, rows h1, h2, F1, F2
t    = (0:Nk-1)*Ts/60;
cU   = [0.6 0.6 0.6];  cC = [0 0.447 0.741];
ylab = {'h_1 [cm]','h_2 [cm]','F_1 [cm^3/s]','F_2 [cm^3/s]'};
nw   = nc - 1;
if ~exist(fullfile(here,'plots'),'dir'), mkdir(fullfile(here,'plots')), end
for m = 1:numel(des)
    fig = figure('Name',['10.2 ' des(m).name],'Position',[50 50 1300 850]);
    for i = 1:4
        for c = 1:nw
            subplot(4,nw,(i-1)*nw+c);  hold on
            if i <= 2
                h1 = plot(t, zs(i)+res{m,1}.Z(i,:),   'Color',cU,'LineWidth',1.2);
                h2 = plot(t, zs(i)+res{m,c+1}.Z(i,:), 'Color',cC,'LineWidth',1.4);
                h3 = stairs(t, ref(i,:), 'k--','LineWidth',0.9);
                h4 = plot(t([1 end]), zmax(i)*[1 1], 'r:','LineWidth',1.5);
                ylim([35 70])
            else
                stairs(t, us(i-2)+res{m,1}.U(i-2,:),   'Color',cU,'LineWidth',1.2)
                stairs(t, us(i-2)+res{m,c+1}.U(i-2,:), 'Color',cC,'LineWidth',1.4)
                plot(t([1 end]), Fmax(i-2)*[1 1], 'k:','LineWidth',1.3)
                ylim([0 550])
            end
            grid on; box on; xlim([0 Nk*Ts/60])
            if c == 1, ylabel(ylab{i}), end
            if i == 1, title(res{m,c+1}.name), end
            if i == 4, xlabel('time [min]'), end
            if i == 1 && c == nw
                lg = legend([h1 h2 h3 h4],{'no output limit','soft constrained MPC', ...
                            'reference','z_{max}'},'Orientation','horizontal');
                set(lg,'Position',[0.30 0.01 0.44 0.03])         % below all panels
            end
        end
    end
    try, theme(fig,'light'), catch, end
    exportgraphics(fig, fullfile(here,'plots',['sim_10_2_' des(m).tag '.pdf']), 'ContentType','vector')
    exportgraphics(fig, fullfile(here,'plots',['sim_10_2_' des(m).tag '.png']), 'Resolution',150)
end
