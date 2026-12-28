%% Problem 12.2 - Continuous-discrete extended Kalman filter: test by simulation
% Plant (simulation model): the SDE model,
%   dx = f(x,u,d,p) dt + sigma(p) dw,   y_k = g(x_k) + v_k,
% simulated with Euler-Maruyama. F3 and F4 have a deterministic part d(t)
% (nominal + steps) and a white-noise part through sigma.
% Filter (control model): the four tanks augmented with F3, F4 as random
% walks,
%   dm = f(m,u,F) dt + sigma dw,   dF = sigma_d dw_d,
% CD-EKF with explicit Euler prediction of mean and covariance.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(root,'problem_2','problem_2_1'));   % model, sensor, diffusion, parameters
addpath(fullfile(root,'problem_2','problem_2_4'));   % Euler-Maruyama, Wiener process
addpath(fullfile(here,'..'));                         % Problem 12 functions

QuadrupleTankParameters   % p, us, ds, xs, Rvv, sigma, seed, ...

%% Scenario  (CHOICE)
Ts     = 10;                 % [s] sampling time
tfinal = 40*60;              % [s]
t      = 0:Ts:tfinal;
tmin   = t/60;
N      = length(t);
nsub   = 10;                 % Euler(-Maruyama) steps per sampling interval
dt     = Ts/nsub;

% Inputs: the piecewise constant 1-min sequence, repeated
F1 = [330 235 295 303 242 292 300 243 325 324 330 357 278 274 202 301 320 334 276 308];
F2 = [285 301 295 313 314 316 289 278 302 293 304 296 307 277 319 305 300 306 307 297];
U  = repmat([F1; F2],1,2);
u  = [repelem(U,1,60/Ts) U(:,end)];
u  = u(:,1:N);

% Deterministic part of the disturbances: steps in F3 and F4
d = repmat(ds,1,N);
d(1, t >= 15*60) = d(1, t >= 15*60) + 40;
d(2, t >= 25*60) = d(2, t >= 25*60) - 30;

psde = [p; sigma];           % plant diffusion: rho*sigma on tank 3 and 4

%% Noise realisations
rng(seed)
dW = sqrt(dt)*randn(2,nsub,N-1);
v  = chol(Rvv,'lower')*randn(2,N);

%% CD-EKF (control model)  (CHOICE)
sigd   = [2; 2];                              % [cm^3/s^1.5] random walk of F3, F4
Gx     = QuadrupleTankDiffusion([],[],[],[],psde);
Ga     = [Gx, zeros(4,2); zeros(2,2), diag(sigd)];
drift  = @(tt,xa,uu) FourTankAugDrift(tt,xa,uu,p,[0;0],[0;0]);   % lambda = 0
diffu  = @(tt,xa,uu) Ga;
meas   = @(xa) FourTankMeasurement(xa,p);

At = p(5:8); rho = p(12);
xp = [0.8*xs; ds];                            % wrong initial guess for the masses
Pp = blkdiag(diag((rho*At*10).^2), 20^2*eye(2));   % 10 cm on the levels, 20 cm^3/s on F

%% Simulation
x  = zeros(4,N);  x(:,1) = xs;
y  = zeros(2,N);
xf = zeros(6,N);  sf = zeros(6,N);  nis = zeros(1,N);

for k = 1:N
    y(:,k) = QuadrupleTankSensor(x(:,k),p) + v(:,k);

    [xk,Pk,e,Re] = CDEKFFiltering(y(:,k), xp, Pp, meas, Rvv);
    xf(:,k) = xk;
    sf(:,k) = sqrt(diag(Pk));
    nis(k)  = e'/Re*e;                        % normalised innovation squared

    if k < N
        % plant: Euler-Maruyama over [t_k, t_k+1]
        W = [zeros(2,1), cumsum(dW(:,:,k),2)];
        X = SDEsolverExplicitExplicit(@QuadrupleTankProcess,@QuadrupleTankDiffusion, ...
                t(k) + (0:nsub)*dt, x(:,k), W, u(:,k), d(:,k), psde);
        x(:,k+1) = max(X(:,end),0);

        % filter: one-step prediction
        [xp,Pp] = CDEKFPredictionERK1(drift, diffu, [t(k) t(k+1)], dt, xk, Pk, u(:,k));
    end
end

%% Performance
h    = x./(rho*At);
hf   = xf(1:4,:)./(rho*At);
shf  = sf(1:4,:)./(rho*At);
k0   = t >= 5*60;                                  % after the initial transient
rmse = sqrt(mean((hf(:,k0) - h(:,k0)).^2,2));
fprintf('RMSE of filtered levels after 5 min [cm]: h1 %.2f, h2 %.2f, h3 %.2f, h4 %.2f\n', rmse)
fprintf('RMSE of the measurements          [cm]: %.2f, %.2f\n', sqrt(mean(v(:,k0).^2,2)))
fprintf('Mean normalised innovation squared: %.2f (expected %d)\n', mean(nis(k0)), 2)
for i = 1:4
    inside = mean(abs(hf(i,k0) - h(i,k0)) <= 2*shf(i,k0));
    fprintf('  h%d inside the 2-sigma band: %.0f %%\n', i, 100*inside)
end

%% Plots
plotdir = fullfile(here,'..','plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
f = figure('Position',[100 100 1000 900]);
sgtitle('Continuous-discrete extended Kalman filter','FontWeight','bold')
for i = 1:4
    subplot(3,2,i)
    band(tmin, hf(i,:), 2*shf(i,:)); hold on
    if i <= 2, plot(tmin,y(i,:),'.','Color',[0.6 0.6 0.6]), end
    plot(tmin,h(i,:),'k','LineWidth',1.2)
    plot(tmin,hf(i,:),'LineWidth',1.2,'Color',[0 0.45 0.74])
    ylabel(sprintf('h_%d [cm]',i)); grid on
    ylim([min(h(i,:)) - 4, max(h(i,:)) + 4])
    title(sprintf('Level in tank %d%s',i,repmat(' (not measured)',1,i>2)))
    if i == 1, legend('\pm 2\sigma','measurement','true','estimate','Location','best'), end
    if i == 3, legend('\pm 2\sigma','true','estimate','Location','best'), end
end
lab = {'F_3','F_4'};
for i = 1:2
    subplot(3,2,4+i)
    band(tmin, xf(4+i,:), 2*sf(4+i,:)); hold on
    stairs(tmin,d(i,:),'k','LineWidth',1.2)
    plot(tmin,xf(4+i,:),'LineWidth',1.2,'Color',[0 0.45 0.74])
    ylabel([lab{i} ' [cm^3/s]']); xlabel('time [min]'); grid on
    title(['Disturbance ' lab{i}])
    if i == 1, legend('\pm 2\sigma','true (deterministic part)','estimate','Location','best'), end
end
savefig12(f,plotdir,'sim_12_2_cdekf')

%% ---------------------------------------------------------------------
function band(t,m,w)
    fill([t fliplr(t)],[m-w fliplr(m+w)],[0.8 0.88 0.97],'EdgeColor','none');
end

function savefig12(f,plotdir,name)
    try, theme(f,'light'), catch, end
    exportgraphics(f,fullfile(plotdir,[name '.png']),'Resolution',150)
    exportgraphics(f,fullfile(plotdir,[name '.pdf']),'ContentType','vector')
end
