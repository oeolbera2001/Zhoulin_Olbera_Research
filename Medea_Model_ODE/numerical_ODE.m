%% Variables
clear
syms E1 E2 E3 F1 F2 F3 M1 M2 M3 NM NE

%% Parameters

global P

%% Smaller equations solved 

%F1_ss = (P.psi*E1)/(P.mu_f(1)*2);
%F2_ss = (P.psi*E2)/(2*P.mu_f(2));
%F3_ss = (P.psi*E3)/(2*P.mu_f(3)); 
%M1_ss = (P.psi*E1)/(2*P.mu_f(1));
%M2_ss = (P.psi*E2)/(2*P.mu_f(2));
%M3_ss = (P.psi*E3)/(2*P.mu_f(3));

%% Ei set up 

NM = M1 + M2 + M3;
NE = E2 + E2 + E3; % remind professor this is not defined in paper (not that I saw)
tempE = 1 - NE/P.K;

E1t = (F1*M1/NM*P.phi(1,1) + 0.5*F1*M2/NM*P.phi(1,2) + 0.5*F2*M1/NM*P.phi(2,1)*P.mu_0 + 1/4*F2*M2/NM*P.phi(2,2)*P.mu_0)*tempE - P.psi*E1 - P.mu_e(1)*E1;

E2t = (0.5*F1*M2/NM*P.phi(1,2) + F1*M3/NM*P.phi(1,3) + 0.5*F2*M1/NM*P.phi(2,1) + 1/2*F2*M2/NM*P.phi(2,2)...
     + 1/2*F2*M3/NM*P.phi(2,3)+ F3*M1/NM*P.phi(3,1)*P.mu_1 + 1/2*F3*M2/NM*P.phi(3,2)*P.mu_1) * tempE - P.psi*E2 - P.mu_e(2)*E2;

E3t = (1/4*F2*M2/NM*P.phi(2,2) + 0.5*F2*M3/NM*P.phi(2,3) + 0.5*F3*M2/NM*P.phi(3,2) + F3*M3/NM*P.phi(3,3))*tempE - P.psi*E3 - P.mu_e(3)*E3; 

F1t = 0.5*P.psi*E1 - P.mu_f(1)*F1;
F2t = 0.5*P.psi*E2 - P.mu_f(2)*F2;
F3t = 0.5*P.psi*E3 - P.mu_f(3)*F3;

M1t = 0.5*P.psi*E1 - P.mu_m(1)*M1;
M2t = 0.5*P.psi*E2 - P.mu_m(2)*M2;
M3t = 0.5*P.psi*E3 - P.mu_m(3)*M3;
%% Solve steady state for Ei 

% Creates a struct storing steady states. 
out = solve([E1t==0,E2t==0,E3t==0,F1t==0,F2t==0,F3t==0,M1t==0,M2t==0,M3t==0], [E1,E2,E3,F1,F2,F3,M1,M2,M3]);


% This is prodicing numbers, is this not supposed to be symbolic? I don't
% know if it would work similarly to mathematica

%% Stability 

% Set symbolic vector
X = [E1,E2,E3,F1,F2,F3,M1,M2,M3];

% RHS equations matching X vector
F = [E1t,E2t,E3t,F1t,F2t,F3t,M1t,M2t,M3t];

% Calculate Jacobian 

J = jacobian(F,X);

%% Looking at stability for 1 equilibrium, I chose the second one from the "out" struct

Xeq2 = double([out.E1(2);out.E2(2);out.E3(2);out.F1(2);out.F2(2);out.F3(2);out.M1(2);out.M2(2);out.M3(2)]);

J_eq2 = double(subs(J,X,Xeq2'));

lambdas = eig(J_eq2)











