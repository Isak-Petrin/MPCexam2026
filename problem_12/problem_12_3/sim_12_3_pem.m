%% Problem 12.3 - Maximum-likelihood prediction-error method
% 1. Stochastic simulation of the SDE model with exciting
%    step inputs: an estimation and a validation data set.
% 2. ML-PEM: minimise the negative
%    log-likelihood of the CD-EKF innovations with fmincon and bounds,
%       min V_ML(theta)  s.t.  theta_min <= theta <= theta_max.
% 3. Compare the identified parameters to the true ones, and the
%    predictions of the identified model to those of the true model.

clc
clear
close all

here = fileparts(mfilename('fullpath'));
root = fullfile(here,'..','..');
addpath(fullfile(root,'problem_2','problem_2_1'));
addpath(fullfile(root,'problem_2','problem_2_4'));
addpath(fullfile(here,'..'));

QuadrupleTankParameters   % p, ds, Rvv, sigma, seed, ...

%% Data  (CHOICE)
Ts     = 10;                 % [s]
tfinal = 60*60;              % [s] length of each data set
nsim   = 20;                 % Euler-Maruyama steps per sample in the plant
thetaTrue = [p(1:4); p(9:10); sigma];
names     = {'a_1','a_2','a_3','a_4','\gamma_1','\gamma_2','\sigma_3','\sigma_4'};
units     = {'cm^2','cm^2','cm^2','cm^2','-','-','cm^3/s^{1/2}','cm^3/s^{1/2}'};

est = makeData(p, sigma, ds, Rvv, Ts, tfinal, nsim, seed);
val = makeData(p, sigma, ds, Rvv, Ts, tfinal, nsim, seed + 1);

%% ML-PEM  (CHOICE: initial guess and bounds)
At    = p(5:8);
model = struct('p',p,'R',Rvv,'nsub',10,'P0',diag((p(12)*At*2).^2));   % 2 cm on the levels

theta0 = [1.0; 1.0; 1.0; 1.0; 0.5; 0.5; 10; 10];
lb     = [0.3*ones(4,1); 0.05; 0.05;   0.5;   0.5];
ub     = [3.0*ones(4,1); 0.95; 0.95; 100.0; 100.0];

% fmincon on the scaled parameters theta = theta0.*s (all of order one)
fun  = @(s) PEMNegLogLikelihood(theta0.*s, est, model);
opts = optimoptions('fmincon','Algorithm','interior-point','Display','iter', ...
                    'OptimalityTolerance',1e-8,'StepTolerance',1e-10, ...
                    'MaxFunctionEvaluations',5000);
tic
[s,Vhat,exitflag,output] = fmincon(fun, ones(8,1), [],[],[],[], lb./theta0, ub./theta0, [], opts);
tpem = toc;
thetaHat = theta0.*s;

% Approximate standard deviations from the inverse Hessian of V_ML
% (central finite differences at the optimum)
H  = fdHessian(@(th) PEMNegLogLikelihood(th, est, model), thetaHat);
sd = sqrt(diag(inv(H)));

fprintf('\nML-PEM: exitflag %d, %d iterations, %d function evaluations, %.1f s\n', ...
        exitflag, output.iterations, output.funcCount, tpem)
fprintf('%-10s %10s %10s %10s %10s %10s\n','parameter','true','initial','estimate','std','error/std')
for i = 1:8
    fprintf('%-10s %10.4f %10.4f %10.4f %10.4f %10.2f\n', strrep(strrep(names{i},'\',''),'_',''), ...
            thetaTrue(i), theta0(i), thetaHat(i), sd(i), (thetaHat(i) - thetaTrue(i))/sd(i))
end

%% Predictions on the validation data
% (a) one-step predictions of the CD-EKF (the quantity the PEM fits)
[Vtrue,Etrue] = PEMNegLogLikelihood(thetaTrue, val, model);
[Vhatv,Ehat]  = PEMNegLogLikelihood(thetaHat,  val, model);
[Vini,Eini]   = PEMNegLogLikelihood(theta0,    val, model);
% (b) open-loop (simulation) predictions of the deterministic models
Ytrue = simulate(thetaTrue, p, val);
Yhat  = simulate(thetaHat,  p, val);
Yini  = simulate(theta0,    p, val);

rms = @(E) sqrt(mean(E(:,2:end).^2,2))';
fprintf('\nValidation data           V_ML    one-step RMSE h1,h2 [cm]   simulation RMSE h1,h2 [cm]\n')
fprintf('true parameters     %10.1f      %5.3f  %5.3f               %6.3f  %6.3f\n', Vtrue, rms(Etrue), rms(val.y - Ytrue))
fprintf('identified          %10.1f      %5.3f  %5.3f               %6.3f  %6.3f\n', Vhatv, rms(Ehat), rms(val.y - Yhat))
fprintf('initial guess       %10.1f      %5.3f  %5.3f               %6.3f  %6.3f\n', Vini, rms(Eini), rms(val.y - Yini))
fprintf('max |identified - true| simulated prediction: h1 %.3f cm, h2 %.3f cm\n', max(abs(Yhat - Ytrue),[],2))

%% Plots
plotdir = fullfile(here,'..','plots');
if ~exist(plotdir,'dir'), mkdir(plotdir), end
tmin = est.t/60;

% estimation data
f = figure('Position',[100 100 900 600]);
sgtitle('Estimation data from the stochastic simulation','FontWeight','bold')
subplot(2,1,1)
plot(tmin,est.y(1,:),'.',tmin,est.y(2,:),'.'); grid on
ylabel('level [cm]'); legend('y_1','y_2','Location','best'); title('Measured levels')
subplot(2,1,2)
stairs(tmin,est.u(1,:),'LineWidth',1.2); hold on; stairs(tmin,est.u(2,:),'LineWidth',1.2); grid on
ylabel('flow [cm^3/s]'); xlabel('time [min]'); legend('F_1','F_2','Location','best'); title('Pump flows')
savefig12(f,plotdir,'sim_12_3_pem_data')

% parameters
f = figure('Position',[100 100 900 380]);
rel = [theta0, thetaHat]./thetaTrue;
b = bar(rel); hold on
errorbar(b(2).XEndPoints, rel(:,2), 2*sd./thetaTrue, 'k.', 'LineWidth',1, ...
         'HandleVisibility','off')
yl = yline(1,'k--'); grid on
set(gca,'XTickLabel',names); ylabel('relative to true value')
legend([b(1) b(2) yl],'initial guess','ML-PEM estimate \pm 2 std','true','Location','best')
title('Identified parameters')
savefig12(f,plotdir,'sim_12_3_pem_parameters')

% validation predictions
f = figure('Position',[100 100 900 600]);
sgtitle('Predictions on validation data','FontWeight','bold')
for i = 1:2
    subplot(2,1,i)
    plot(tmin,val.y(i,:),'.','Color',[0.6 0.6 0.6]); hold on
    plot(tmin,Ytrue(i,:),'k','LineWidth',1.4)
    plot(tmin,Yhat(i,:),'--','LineWidth',1.4,'Color',[0.85 0.33 0.1])
    plot(tmin,Yini(i,:),':','LineWidth',1.2,'Color',[0 0.45 0.74])
    ylabel(sprintf('h_%d [cm]',i)); grid on
    title(sprintf('Level in tank %d',i))
    if i == 1, legend('measurement','true model','identified model','initial guess','Location','best'), end
end
xlabel('time [min]')
savefig12(f,plotdir,'sim_12_3_pem_validation')

%% ---------------------------------------------------------------------
function data = makeData(p, sigma, d, R, Ts, tfinal, nsim, seed)
% Stochastic simulation of the SDE model with random steps in F1, F2
% every 3 min (exciting inputs), F3, F4 at their known mean d.
    rng(seed)
    t  = 0:Ts:tfinal;  N = numel(t);
    nstep = ceil(tfinal/180) + 1;
    U  = 200 + 200*rand(2,nstep);                   % [cm^3/s] in [200, 400]
    u  = U(:, floor(t/180) + 1);
    psde = [p; sigma];
    dt = Ts/nsim;
    x  = FourTankSteadyState(u(:,1),d,p);
    y  = zeros(2,N);
    v  = chol(R,'lower')*randn(2,N);
    for k = 1:N
        y(:,k) = QuadrupleTankSensor(x,p) + v(:,k);
        if k < N
            W = [zeros(2,1), cumsum(sqrt(dt)*randn(2,nsim),2)];
            X = SDEsolverExplicitExplicit(@QuadrupleTankProcess,@QuadrupleTankDiffusion, ...
                    t(k) + (0:nsim)*dt, x, W, u(:,k), d, psde);
            x = max(X(:,end),0);
        end
    end
    data = struct('t',t,'u',u,'y',y,'d',d);
end

function Y = simulate(theta, p, data)
% Deterministic (noise-free) simulation of the model with parameters theta
    p(1:4) = theta(1:4);  p(9:10) = theta(5:6);
    x = FourTankSteadyState(data.u(:,1),data.d,p);
    N = numel(data.t);  Y = zeros(2,N);
    for k = 1:N
        Y(:,k) = QuadrupleTankSensor(x,p);
        if k < N
            [~,X] = ode45(@QuadrupleTankProcess,data.t(k:k+1),x,[],data.u(:,k),data.d,p);
            x = X(end,:)';
        end
    end
end

function H = fdHessian(fun, x)
% Central finite-difference Hessian with relative steps
    n = numel(x);  H = zeros(n);
    h = 1e-3*max(abs(x),1e-2);
    f0 = fun(x);
    for i = 1:n
        for j = i:n
            ei = zeros(n,1); ei(i) = h(i);
            ej = zeros(n,1); ej(j) = h(j);
            if i == j
                H(i,i) = (fun(x+ei) - 2*f0 + fun(x-ei))/h(i)^2;
            else
                H(i,j) = (fun(x+ei+ej) - fun(x+ei-ej) - fun(x-ei+ej) + fun(x-ei-ej))/(4*h(i)*h(j));
                H(j,i) = H(i,j);
            end
        end
    end
end

function savefig12(f,plotdir,name)
    try, theme(f,'light'), catch, end
    exportgraphics(f,fullfile(plotdir,[name '.png']),'Resolution',150)
    exportgraphics(f,fullfile(plotdir,[name '.pdf']),'ContentType','vector')
end
