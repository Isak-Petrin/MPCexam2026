function [V,E,Re] = PEMNegLogLikelihood(theta,data,model)
% Negative log-likelihood of the maximum-likelihood prediction-error
% method:
%
%   V_ML(theta) = 1/2 sum_{k=0}^{Nd} [ ln det R_e,k(theta)
%                                    + e_k(theta)' R_e,k(theta)^{-1} e_k(theta) ]
%                 + (Nd+1) n_y/2 ln(2 pi)
%
% with the innovations e_k and their covariances R_e,k computed by the
% CD-EKF (CDEKFFiltering / CDEKFPredictionERK1) on the data set.
%
% theta = [a1; a2; a3; a4; gamma1; gamma2; sigma3; sigma4]: pipe areas,
% valve splits and the diffusion of F3, F4. The remaining parameters
% (tank areas, g, rho) and the measurement noise R are known.
%
% data:  t (1 x N), u (2 x N), y (2 x N), d (2 x 1, known mean of F3, F4)
% model: p (12, nominal parameters), R, nsub (Euler steps per sample), P0

p = model.p;
p(1:4)  = theta(1:4);
p(9:10) = theta(5:6);
psde    = [p; theta(7:8)];

drift = @(tt,x,uu) FourTankDrift(x,uu,data.d,p);
G     = QuadrupleTankDiffusion([],[],[],[],psde);
diffu = @(tt,x,uu) G;
meas  = @(x) FourTankMeasurement(x,p);

N  = numel(data.t);
ny = size(data.y,1);
dt = (data.t(2) - data.t(1))/model.nsub;

% initial state: steady state of the candidate model at the first input
xp = FourTankSteadyState(data.u(:,1),data.d,p);
Pp = model.P0;

V  = 0;
E  = zeros(ny,N);
Re = zeros(ny,ny,N);
for k = 1:N
    [xk,Pk,ek,Rek] = CDEKFFiltering(data.y(:,k),xp,Pp,meas,model.R);
    V = V + 0.5*(log(det(Rek)) + ek'/Rek*ek);
    E(:,k) = ek;  Re(:,:,k) = Rek;
    if k < N
        [xp,Pp] = CDEKFPredictionERK1(drift,diffu,data.t(k:k+1),dt,xk,Pk,data.u(:,k));
    end
end
V = V + N*ny/2*log(2*pi);
end
