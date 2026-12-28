function r = Problem4Physical(Kid,Tid,gamma1,gamma2,Ts,rho,At)
% Physical interpretation of the six-state realization in Problem4StateSpace.
%
% The six states X6 are deviation variables without physical meaning, but the
% realization is not minimal: G11 and G12 share the pole -1/T1, G21 and G22
% share -1/T2. A linear map M (4 x 6) gives the mass deviations of the tanks
%
%   X = M X6 = [m1; m2; m3; m4] - xs                      [g]
%
%   m1 - m1s = rho*A1*(X6_1 + X6_2)          h1 is the sum of the G11 and G12 outputs
%   m2 - m2s = rho*A2*(X6_4 + X6_6)          h2 is the sum of the G21 and G22 outputs
%   m3 - m3s = rho*A1*(T3*X6_3 - X6_2)       outflow of tank 3 times T3
%   m4 - m4s = rho*A2*(T4*X6_5 - X6_4)       outflow of tank 4 times T4
%
% M*Ac6 = Ac*M, M*Bc6 = Bc, M*Ec6 = Ec and Cc*M = Cc6 hold exactly, so X obeys a
% four-state model with the structure of the linearized model of Problem 5.
%
% In:  Kid, Tid, gamma1, gamma2, Ts  as in Problem4StateSpace
%      rho [g/cm^3], At (4 x 1) [cm^2]
% Out: r.M              state map, physical state: x = xs + r.M*X6
%      r.Ac,Bc,Ec,C     continuous-time four-state model
%      r.Ad,Bd,Ed       ZOH discrete-time four-state model

s  = Problem4StateSpace(Kid,Tid,gamma1,gamma2,Ts);
T  = Tid(:);
a1 = rho*At(1);
a2 = rho*At(2);

r.M = [a1*[1  1   0     0   0     0];
       a2*[0  0   0     1   0     1];
       a1*[0 -1   T(3)  0   0     0];
       a2*[0  0   0    -1   T(4)  0]];

r.Ac = [-1/T(1)  0        1/T(3)  0;
         0      -1/T(2)   0       1/T(4);
         0       0       -1/T(3)  0;
         0       0        0      -1/T(4)];
r.Bc = r.M*s.Bc;
r.Ec = r.M*s.Ec;
r.C  = [1/a1 0 0 0; 0 1/a2 0 0];

Phi  = expm([r.Ac r.Bc r.Ec; zeros(4,8)]*Ts);
r.Ad = Phi(1:4,1:4);
r.Bd = Phi(1:4,5:6);
r.Ed = Phi(1:4,7:8);
r.Ts = Ts;
end
