function [xkk,Pkk,ek,Rek] = CDEKFFiltering(yk,xkkm1,Pkkm1,measurementFun,R)
% Measurement update (filtering) of the continuous-discrete extended
% Kalman filter.
%
%   y_{k|k-1} = g(x_{k|k-1}),   C_k = dg/dx(x_{k|k-1})
%   e_k  = y_k - y_{k|k-1},     R_e,k = C_k P_{k|k-1} C_k' + R
%   K_k  = P_{k|k-1} C_k' R_e,k^{-1}
%   x_{k|k} = x_{k|k-1} + K_k e_k
%   P_{k|k} = (I - K_k C_k) P_{k|k-1} (I - K_k C_k)' + K_k R K_k'   (Joseph form)
%
% In:  yk              measurement y_k
%      xkkm1, Pkkm1    one-step prediction x_{k|k-1}, P_{k|k-1}
%      measurementFun  [y,C] = measurementFun(x)
%      R               measurement noise covariance
% Out: xkk, Pkk        filtered x_{k|k}, P_{k|k}
%      ek, Rek         innovation and its covariance (used by the PEM)

[ykkm1,Ck] = measurementFun(xkkm1);

ek  = yk - ykkm1;
Rek = Ck*Pkkm1*Ck' + R;
Kk  = Pkkm1*Ck'/Rek;

xkk = xkkm1 + Kk*ek;
T   = eye(length(xkkm1)) - Kk*Ck;
Pkk = T*Pkkm1*T' + Kk*R*Kk';
end
