%% Problem 8.2 - design of the unconstrained MPC for the two linear models
%   Problem 5 : linearized model (4 states, masses)
%   Problem 4 : identified transfer functions (6-state realization)
%
% 1) Horizon N: the first-move gains must have converged, so that the
%    receding-horizon controller equals the infinite-horizon one in practice.
% 2) Weights: Wz = I, and Wdu = wdu*I is tuned from the response to a +5 cm
%    setpoint step in h1 (no noise, state known). The response shows the
%    trade-off between speed and pump action, and the h1-h2 coupling.
%
% The offset-free Kalman filters (integrating disturbances on F3, F4) are
% taken from Problem 6.3: SDE noise for the Problem 5 model and piecewise
% constant noise for the Problem 4 model. Models, filters and MPC designs are saved to
% data/mpc_8_2.mat for Problems 8.3 and 9-11.
%
% Run problem_6_3/sim_6_3_kalman_steps.m first.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(here,'..'));                          % MPC functions
addpath(fullfile(root,'problem_2','problem_2_1'));     % parameters
addpath(fullfile(root,'problem_6'));                   % Problem4StateSpace

QuadrupleTankParameters                                % gamma1, gamma2, us, ds, zs
P5 = load(fullfile(root,'problem_5','data','linear_models.mat'));
P4 = load(fullfile(root,'problem_4','data','tf_identification.mat'), 'Kid', 'Tid');
KF = load(fullfile(root,'problem_6','problem_6_3','data','kalman_6_3.mat'));
Ts = P5.Ts;

%% Settings (CHOICE)
N    = 60;                         % horizon: 60*Ts = 10 min
Wz   = eye(2);                     % [1/cm]
wdu  = 0.05;                       % [s/cm^3]  Wdu = wdu*I
Wdu  = wdu*eye(2);

Nstudy   = [5 10 20 30 40 60 80];  % horizon study
wduStudy = [0.01 0.05 0.2];        % tuning study

rstep  = [5; 0];                   % [cm] setpoint step
tfinal = 15*60;                    % [s]
t      = 0:Ts:tfinal;
tmin   = t/60;
Nt     = length(t);

%% Models
s4 = Problem4StateSpace(P4.Kid, P4.Tid, gamma1, gamma2, Ts);

des = struct('name', {'Problem 5 model (linearized)','Problem 4 model (identified)'}, ...
             'tag',  {'p5','p4'}, ...
             'Ad', {P5.Ad, s4.Ad}, 'Bd', {P5.Bd, s4.Bd}, 'Ed', {P5.Ed, s4.Ed}, ...
             'C',  {P5.C,  s4.C},  'Cz', {P5.Cz, s4.C}, ...       % z = [h1;h2] = noise-free y
             'kf', {KF.kfAugP5, KF.kfAugP4}, ...
             'noise', KF.noise, 'Rdd', Rdd, 'Ac', {P5.A, s4.Ac}, 'Gc', {P5.G, []}, ...
             'Qn', {P5.Qd, s4.Ed*Rdd*s4.Ed'});               % process noise covariance

for m = 1:numel(des)                                    % the filter must belong to the model
    nx = size(des(m).Ad,1);
    assert(size(des(m).kf.A,1) == nx+2 && ...
           norm(des(m).kf.A(1:nx,:) - [des(m).Ad des(m).Ed],1) < 1e-8, ...
           'Kalman filter and model do not match: rerun sim_6_3_kalman_steps.m')
end

%% 1) Horizon study
Kall  = @(q) [q.Kx, q.KR*repmat(eye(2),q.N,1), q.KD*repmat(eye(2),q.N,1), q.Kdu];
fprintf('Horizon study, wdu = %g. dK = ||K_N - K_200||/||K_200||, rho = largest closed-loop |eig|\n', wdu);
fprintf('%6s %10s', 'N', 'N*Ts [s]');
for m = 1:numel(des), fprintf(' %10s %10s', ['dK ' des(m).tag], ['rho ' des(m).tag]); end
fprintf('\n');
Kref = cell(1,2);
for m = 1:numel(des)
    Kref{m} = Kall(UnconstrainedMPCDesign(des(m).Ad,des(m).Bd,des(m).Cz,des(m).Ed,200,Wz,Wdu));
end
for i = 1:numel(Nstudy)
    fprintf('%6d %10g', Nstudy(i), Nstudy(i)*Ts);
    for m = 1:numel(des)
        q = UnconstrainedMPCDesign(des(m).Ad,des(m).Bd,des(m).Cz,des(m).Ed,Nstudy(i),Wz,Wdu);
        fprintf(' %10.1e %10.4f', norm(Kall(q)-Kref{m})/norm(Kref{m}), max(abs(clpoles(q))));
    end
    fprintf('\n');
end

%% 2) Weight tuning: +5 cm setpoint step in h1
fprintf('\nTuning study, N = %d, setpoint step +%g cm in h1\n', N, rstep(1));
fprintf('%-6s %6s %14s %12s %12s %12s %8s\n', 'model','wdu','settling [min]', ...
        'max|dh2| cm','max|du| F1','max|du| F2','rho');
resp = cell(numel(des),numel(wduStudy));
for m = 1:numel(des)
    for i = 1:numel(wduStudy)
        q = UnconstrainedMPCDesign(des(m).Ad,des(m).Bd,des(m).Cz,des(m).Ed,N,Wz,wduStudy(i)*eye(2));
        x = zeros(q.nx,1);  u = zeros(2,1);
        Z = zeros(2,Nt);  U = zeros(2,Nt);
        for k = 1:Nt
            Z(:,k) = q.Cz*x;
            u      = UnconstrainedMPCCompute(q,x,u,rstep);
            U(:,k) = u;
            x      = q.A*x + q.B*u;
        end
        last = find(max(abs(Z - rstep),[],1) > 0.02*max(abs(rstep)), 1, 'last');   % 2% band
        fprintf('%-6s %6g %14.2f %12.2f %12.0f %12.0f %8.4f\n', des(m).tag, wduStudy(i), ...
                t(min(last+1,Nt))/60, max(abs(Z(2,:))), max(abs(U),[],2), max(abs(clpoles(q))));
        resp{m,i} = struct('Z',Z,'U',U);
    end
end

%% Final designs
fprintf('\nFinal design: N = %d, Wz = I, Wdu = %g*I\n', N, wdu);
for m = 1:numel(des)
    des(m).mpc = UnconstrainedMPCDesign(des(m).Ad,des(m).Bd,des(m).Cz,des(m).Ed,N,Wz,Wdu);
    q = des(m).mpc;
    fprintf('\n%s\n', des(m).name);
    fprintf('cond(H) = %.1f\n', cond(q.H));
    disp('Kx =');                              disp(q.Kx)
    disp('KR summed over the horizon =');      disp(q.KR*repmat(eye(2),N,1))
    disp('KD summed over the horizon =');      disp(q.KD*repmat(eye(2),N,1))
    disp('Kdu =');                             disp(q.Kdu)
    disp('closed-loop |eig| =');               disp(sort(abs(clpoles(q)))')
end

datadir = fullfile(here,'data');
if ~exist(datadir,'dir'), mkdir(datadir), end
save(fullfile(datadir,'mpc_8_2.mat'), 'des', 'N', 'Wz', 'Wdu', 'Ts', 'us', 'ds', 'zs');

%% Plot
cT  = [0 0.6 0.3; 0.850 0.325 0.098; 0.494 0.184 0.556];
zlab = {'h_1 [cm]','h_2 [cm]'};
ulab = {'F_1 [cm^3/s]','F_2 [cm^3/s]'};
plotdir = fullfile(here,'plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
for m = 1:numel(des)
    fig = figure('Name',['8.2 tuning, ' des(m).name],'Position',[100 100 1000 600]);
    for i = 1:2
        subplot(2,2,i)
        h = plot([0 tfinal/60], (zs(i)+rstep(i))*[1 1], 'k--', 'LineWidth', 1.0); hold on
        lg = {'setpoint'};
        for j = 1:numel(wduStudy)
            h(end+1)  = plot(tmin, zs(i)+resp{m,j}.Z(i,:), 'Color', cT(j,:), 'LineWidth', 1.3); %#ok<SAGROW>
            lg{end+1} = sprintf('w_{\\Deltau} = %g', wduStudy(j)); %#ok<SAGROW>
        end
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(zlab{i})
        title(des(m).name)
        if i == 1, legend(h, lg, 'Location','southeast'), end

        subplot(2,2,2+i)
        for j = 1:numel(wduStudy)
            stairs(tmin, us(i)+resp{m,j}.U(i,:), 'Color', cT(j,:), 'LineWidth', 1.3); hold on
        end
        hold off; grid on; box on; xlim([0 tfinal/60]); ylabel(ulab{i}); xlabel('time [min]')
    end
    try, theme(fig,'light'), catch, end
    name = ['sim_8_2_' des(m).tag '_tuning'];
    exportgraphics(fig, fullfile(plotdir,[name '.png']), 'Resolution', 150)
    exportgraphics(fig, fullfile(plotdir,[name '.pdf']), 'ContentType', 'vector')
end

%% Closed-loop poles of  x_{k+1} = A x + B u,  u_k = Kx x_k + Kdu u_{k-1}
function p = clpoles(q)
p = eig([q.A + q.B*q.Kx, q.B*q.Kdu; q.Kx, q.Kdu]);
end
