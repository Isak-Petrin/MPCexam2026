%% Problem 9 - input constrained MPC for the Problem 4 and Problem 5 models
% Noise-free +15 cm setpoint step in h1 with known state (as in Problem 8.2).
% Compares the unconstrained MPC with different rate limits.
% N, Wz and Wdu are reused from Problem 8.2: run sim_8_2_mpc_design.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..');
addpath(here, fullfile(root,'problem_7'), fullfile(root,'problem_8'), ...
        fullfile(root,'problem_2','problem_2_1'));
if isempty(which('quadprog'))                          % no Optimization Toolbox
    addpath(fullfile(here,'no_toolbox'))               % own QP solver, same interface
    disp('quadprog not found: using problem_9/no_toolbox/qpsolver.m')
end

QuadrupleTankParameters                                % us, zs
S = load(fullfile(root,'problem_8','problem_8_2','data','mpc_8_2.mat'));
des = S.des;  Ts = S.Ts;  N = S.N;

%% Settings (CHOICE)
Fmin   = [0; 0];  Fmax = [500; 500];   % [cm^3/s] pump limits (Problem 3.3)
dFtest = [500 50 20];                  % [cm^3/s per sample], 500 = never active
dF     = 50;                           % chosen rate limit
r      = [15; 0];                      % [cm] setpoint step
Nk     = 60;                           % samples (10 min)

%% Simulation
nc  = numel(dFtest) + 1;               % case 1 is the unconstrained MPC
res = cell(numel(des),nc);
for m = 1:numel(des)
    M = des(m);
    design = @(d) InputConstrainedMPCDesign(M.Ad,M.Bd,M.Cz,M.Ed,N,S.Wz,S.Wdu, ...
                                            Fmin-us,Fmax-us,-d*[1;1],d*[1;1]);
    fprintf('\n%s\n%-14s %14s %10s %8s %8s %12s\n', M.name, 'case', ...
            'settling [min]','IAE','max F1','max|dF1|','time [ms]');
    for c = 1:nc
        x = zeros(size(M.Ad,1),1);  u = zeros(2,1);
        Z = zeros(2,Nk);  U = zeros(2,Nk);  tq = zeros(1,Nk);
        if c > 1, q = design(dFtest(c-1)); end
        for k = 1:Nk
            Z(:,k) = M.Cz*x;
            tic
            if c == 1, u = UnconstrainedMPCCompute(M.mpc,x,u,r);
            else,      u = InputConstrainedMPCCompute(q,x,u,r);
            end
            tq(k)  = toc;
            U(:,k) = u;
            x      = M.Ad*x + M.Bd*u;
        end
        if c == 1, name = 'unconstrained'; else, name = sprintf('dF = %g',dFtest(c-1)); end
        last = find(max(abs(Z-r),[],1) > 0.02*r(1), 1, 'last');            % 2% band
        fprintf('%-14s %14.2f %10.2f %8.1f %8.1f %12.2f\n', name, last*Ts/60, ...
                sum(sum(abs(Z-r)))*Ts/60, us(1)+max(U(1,:)), ...
                max(abs(diff([0 U(1,:)]))), 1000*median(tq));
        res{m,c} = struct('Z',Z,'U',U,'name',name);
    end
    des(m).mpc = design(dF);           % final design
end

if ~exist(fullfile(here,'data'),'dir'), mkdir(fullfile(here,'data')), end
save(fullfile(here,'data','mpc_9.mat'),'des','N','Ts','us','zs','Fmin','Fmax','dF');

%% Plot
t    = (0:Nk-1)*Ts/60;
col  = [0.5 0.5 0.5; 0 0.447 0.741; 0.850 0.325 0.098; 0.494 0.184 0.556];
ylab = {'h_1 [cm]','h_2 [cm]','F_1 [cm^3/s]','F_2 [cm^3/s]'};
if ~exist(fullfile(here,'plots'),'dir'), mkdir(fullfile(here,'plots')), end
for m = 1:numel(des)
    fig = figure('Name',des(m).name,'Position',[100 100 1000 600]);
    for i = 1:4
        subplot(2,2,i); hold on
        for c = 1:nc
            if i <= 2, h(c) = plot(t, zs(i)+res{m,c}.Z(i,:), 'Color',col(c,:),'LineWidth',1.3); %#ok<SAGROW>
            else,      stairs(t, us(i-2)+res{m,c}.U(i-2,:), 'Color',col(c,:),'LineWidth',1.3);
            end
        end
        if i <= 2, plot(t([1 end]), (zs(i)+r(i))*[1 1], 'k--')
        else,      plot(t([1 end]), Fmax(i-2)*[1 1], 'k:','LineWidth',1.3), xlabel('time [min]')
        end
        grid on; box on; xlim([0 6]); ylabel(ylab{i})
        if i == 1
            legend(h, cellfun(@(s) s.name, res(m,:), 'UniformOutput',false), 'Location','southeast')
        end
    end
    try, theme(fig,'light'), catch, end
    exportgraphics(fig, fullfile(here,'plots',['sim_9_' des(m).tag '.pdf']), 'ContentType','vector')
end
