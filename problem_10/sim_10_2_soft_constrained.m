%% Problem 10.2 - MPC with input and soft output constraints, both models
% Noise-free setpoint step in h1 to a level ABOVE zmax, with known state.
% Compares the input constrained MPC (Problem 9) with different slack weights.
% Everything except the output limits is reused from Problem 9:
% run sim_9_input_constrained.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
addpath(here, fullfile(root,'problem_7'), fullfile(root,'problem_8'), ...
        fullfile(root,'problem_9'), fullfile(root,'problem_2','problem_2_1'));

QuadrupleTankParameters                                % us, zs
S = load(fullfile(root,'problem_9','data','mpc_9.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Settings (CHOICE)
zmin  = [0; 0];                        % [cm] physical limit: empty tank
zmax  = [60; 60];                      % [cm] assumed tank height 70 cm, 10 cm margin
W2    = 10;                            % quadratic slack weight, Ws2 = Wt2 = W2*I
W1try = [0 10 100];                    % linear slack weights that are compared
W1    = 100;                           % chosen, Ws1 = Wt1 = W1*I
r     = [20; 0];                       % [cm] setpoint step, h1: 46.3 -> 66.3 cm
Nk    = 60;                            % samples (10 min)

rmin = zmin - zs;                      % output limits in deviation variables
rmax = zmax - zs;

%% Simulation
nc  = numel(W1try) + 1;                % case 1 is the input constrained MPC
res = cell(numel(des),nc);
for m = 1:numel(des)
    M = des(m);  q9 = M.mpc;
    design = @(w1) SoftConstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,q9.Wz,q9.Wdu, ...
                   S.Fmin-us, S.Fmax-us, -S.dF*[1;1], S.dF*[1;1], ...
                   rmin, rmax, W2*eye(2), w1*eye(2), W2*eye(2), w1*eye(2));
    fprintf('\n%s\n%-20s %10s %14s %10s %8s %10s\n', M.name, 'case', ...
            'max h1','h1 at 10 min','max h2','max F1','time [ms]');
    for c = 1:nc
        x = zeros(size(M.Ad,1),1);  u = zeros(2,1);
        Z = zeros(2,Nk);  U = zeros(2,Nk);  tq = zeros(1,Nk);
        if c > 1, q = design(W1try(c-1)); end
        for k = 1:Nk
            Z(:,k) = M.Cz*x;
            tic
            if c == 1, u = InputConstrainedMPCCompute(q9,x,u,r);
            else,      u = SoftConstrainedMPCCompute(q,x,u,r);
            end
            tq(k)  = toc;
            U(:,k) = u;
            x      = M.Ad*x + M.Bd*u;
        end
        if c == 1, name = 'no output limit'; else, name = sprintf('W_{t,1} = %g I',W1try(c-1)); end
        fprintf('%-20s %10.2f %14.2f %10.2f %8.1f %10.1f\n', name, zs(1)+max(Z(1,:)), ...
                zs(1)+Z(1,end), zs(2)+max(Z(2,:)), us(1)+max(U(1,:)), 1000*median(tq));
        res{m,c} = struct('Z',Z,'U',U,'name',name);
    end
    des(m).mpc = design(W1);           % final design
end

if ~exist(fullfile(here,'data'),'dir'), mkdir(fullfile(here,'data')), end
Fmin = S.Fmin;  Fmax = S.Fmax;  dF = S.dF;
save(fullfile(here,'data','mpc_10.mat'),'des','N','Ts','us','zs','Fmin','Fmax','dF', ...
     'zmin','zmax','W1','W2');

%% Plot
t    = (0:Nk-1)*Ts/60;
col  = [0.5 0.5 0.5; 0.850 0.325 0.098; 0.494 0.184 0.556; 0 0.447 0.741];
ylab = {'h_1 [cm]','h_2 [cm]','F_1 [cm^3/s]','F_2 [cm^3/s]'};
if ~exist(fullfile(here,'plots'),'dir'), mkdir(fullfile(here,'plots')), end
for m = 1:numel(des)
    fig = figure('Name',des(m).name,'Position',[100 100 1000 600]);
    h = gobjects(1,nc+2);
    for i = 1:4
        subplot(2,2,i); hold on
        for c = 1:nc
            if i <= 2, h(c) = plot(t, zs(i)+res{m,c}.Z(i,:), 'Color',col(c,:),'LineWidth',1.3);
            else,      stairs(t, us(i-2)+res{m,c}.U(i-2,:), 'Color',col(c,:),'LineWidth',1.3);
            end
        end
        if i <= 2
            h(nc+1) = plot(t([1 end]), (zs(i)+r(i))*[1 1], 'k--');
            h(nc+2) = plot(t([1 end]), zmax(i)*[1 1], 'r:','LineWidth',1.5);
        else
            plot(t([1 end]), Fmax(i-2)*[1 1], 'k:','LineWidth',1.3), xlabel('time [min]')
        end
        grid on; box on; xlim([0 6]); ylabel(ylab{i})
        if i == 1
            title(des(m).name)
            names = cellfun(@(s) s.name, res(m,:), 'UniformOutput',false);
            legend(h, [names {'setpoint','z_{max}'}], 'Location','southeast')
        end
    end
    try, theme(fig,'light'), catch, end
    exportgraphics(fig, fullfile(here,'plots',['sim_10_2_' des(m).tag '.pdf']), 'ContentType','vector')
    exportgraphics(fig, fullfile(here,'plots',['sim_10_2_' des(m).tag '.png']), 'Resolution',150)
end
