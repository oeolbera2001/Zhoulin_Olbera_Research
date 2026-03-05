%% Variables
clear
syms E1 E2 E3 F1 F2 F3 M1 M2 M3 NM NE

% Parameters
syms psi mu_f1 mu_f2 mu_f3 mu_m1 mu_m2 mu_m3 phi11 phi12 phi21 phi22 phi13 phi23 phi32 phi33 phi31 mu_0 mu_1 mu_e1 mu_e2 mu_e3

%% Parameters
baseline_parameters;

%% Smaller equations solved 

F1_ss = (psi*E1)/(2*mu_f1);
F2_ss = (psi*E2)/(2*mu_f2);
F3_ss = (psi*E3)/(2*mu_f3); 
M1_ss = (psi*E1)/(2*mu_m1);
M2_ss = (psi*E2)/(2*mu_m2);
M3_ss = (psi*E3)/(2*mu_m3);

%% Ei set up 

NM = M1 + M2 + M3;
NE = E2 + E2 + E3; % remind professor this is not defined in paper (not that I saw)
tempE = 1 - NE/P.K;

E1t = (F1*M1/NM*phi11 + 0.5*F1*M2/NM*phi12 + 0.5*F2*M1/NM*phi21*mu_0 + 1/4*F2*M2/NM*phi22*mu_0)*tempE - psi*E1 - mu_e1*E1;

E2t = (0.5*F1*M2/NM*phi12 + F1*M3/NM*phi13 + 0.5*F2*M1/NM*phi21 + 1/2*F2*M2/NM*phi22...
     + 1/2*F2*M3/NM*phi23+ F3*M1/NM*phi31*mu_1 + 1/2*F3*M2/NM*phi32*mu_1) * tempE - psi*E2 - mu_e2*E2;

E3t = (1/4*F2*M2/NM*phi22 + 0.5*F2*M3/NM*phi23 + 0.5*F3*M2/NM*phi32 + F3*M3/NM*phi33)*tempE - psi*E3 - mu_e3*E3; 

F1t = 0.5*psi*E1 - mu_f1*F1;
F2t = 0.5*psi*E2 - mu_f2*F2;
F3t = 0.5*psi*E3 - mu_f3*F3;

M1t = 0.5*psi*E1 - mu_m1*M1;
M2t = 0.5*psi*E2 - mu_m2*M2;
M3t = 0.5*psi*E3 - mu_m3*M3;

%% Solve steady state for Ei 

% Creates a struct storing steady states. 
out = solve([E1t==0,E2t==0,E3t==0], [E1,E2,E3]);



%% Stability 

%Set symbolic vector
X = [E1,E2,E3,F1,F2,F3,M1,M2,M3];

% RHS equations matching X vector
F = [E1t,E2t,E3t,F1t,F2t,F3t,M1t,M2t,M3t];

%Calculate Jacobian 

J = jacobian(F,X);

%% Looking at stability for 1 equilibrium, I chose the second one from the "out" struct

Xeq2 = [out.E1;out.E2;out.E3;F1_ss;F2_ss;F3_ss;M1_ss;M2_ss;M3_ss];

%J_eq2 = subs(J,X,Xeq2');

%lambdas = eig(J_eq2)











