%% This script is for the Ro calculation of the gene-drive paper

clear;
clc;

% Will use any variable that has medea as subsystem (heterozygous or
% homozygous)

syms E1 F1 M1 E2 F2 M2 E3 F3 M3 NM NE phi12 phi13 phi21 phi22 phi23 phi31 phi32 psi mu_e2 mu_1
syms K phi33 mu_e3 mu_f2 mu_f3 mu_m2 mu_m3 phi11 mu_f1 mu_e1 mu_m1 

%% DFE (Or in this case MFE)

E1_MFE = (1 - ((2*psi*mu_f1 + 2*mu_e1*mu_f1)/(phi11*psi)))*K;
F1_MFE = psi*E1_MFE/(2*mu_f1);
M1_MFE = psi*E1_MFE/(2*mu_m1);
%E2 = 0;
%F2 = 0;
%M2 = 0;
%E3 = 0;
%F3 = 0;
%M3 = 0;

%% Subsystem: What I use for F and V

NM = M1 + M2 + M3;
NE = E1 + E2 + E3; 
tempE = 1 - NE/K;

E2t = (0.5*F1*M2/NM*phi12 + F1*M3/NM*phi13 + 0.5*F2*M1/NM*phi21 + 1/2*F2*M2/NM*phi22...
     + 1/2*F2*M3/NM*phi23+ F3*M1/NM*phi31*mu_1 + 1/2*F3*M2/NM*phi32*mu_1) * tempE - psi*E2 - mu_e2*E2;

E3t = (1/4*F2*M2/NM*phi22 + 0.5*F2*M3/NM*phi23 + 0.5*F3*M2/NM*phi32 + F3*M3/NM*phi33)*tempE - psi*E3 - mu_e3*E3;

F2t = 0.5*psi*E2 - mu_f2*F2;
F3t = 0.5*psi*E3 - mu_f3*F3;

M2t = 0.5*psi*E2 - mu_m2*M2;
M3t = 0.5*psi*E3 - mu_m3*M3;

%% F vector is all inputs, V is outputs

F = [(0.5*F1*M2/NM*phi12 + F1*M3/NM*phi13 + 0.5*F2*M1/NM*phi21 + 1/2*F2*M2/NM*phi22 + 1/2*F2*M3/NM*phi23+ F3*M1/NM*phi31*mu_1 + 1/2*F3*M2/NM*phi32*mu_1) * tempE;
    0;
    0;
    (1/4*F2*M2/NM*phi22 + 0.5*F2*M3/NM*phi23 + 0.5*F3*M2/NM*phi32 + F3*M3/NM*phi33)*tempE;
    0;
    0];

V = [psi*E2 + mu_e2*E2;
     -0.5*psi*E2 + mu_f2*F2;
     -0.5*psi*E2+mu_m2*M2;
     psi*E3 + mu_e3*E3;
     -0.5*psi*E3+mu_f3*F3;
     -0.5*psi*E3+mu_m3*M3
];

%% Take jacobian of F and V matrices separately 

JF = jacobian(F, [E2, F2, M2, E3, F3, M3]);
JV = jacobian(V, [E2, F2, M2, E3, F3, M3]);

% Replace with equilibrium

F_mat = simplify(subs(JF, [E1, F1, M1, E2, F2, M2, E3, F3, M3], [E1_MFE,F1_MFE,M1_MFE,0,0,0,0,0,0]));
V_mat = simplify(subs(JV, [E1, F1, M1, E2, F2, M2, E3, F3, M3], [E1_MFE,F1_MFE,M1_MFE,0,0,0,0,0,0]));

%% Calculate the next generation matrix and calculate eigenvalues

ngm = simplify(F_mat*inv(V_mat));

eigNGM = simplify(eig(ngm));

%% R0 calculation using spectral radius

R0 = simplify(eigNGM);

% Since calculations were done symbolically, this was written to get rid of
% some output logic

assume([mu_e1 mu_e2 mu_f1 mu_f2 mu_m1 mu_m2 phi11 phi12 phi21 psi] > 0);

% For some reason, this output is giving square roots, and it looks close
% to the result that was achieved in the paper, but not quite there.
R0 = simplify(R0);

% This gets rid of square roots in R0 calculation to see the result more
% clearly.


disp('This is the R0 value from the gene-drive paper')
R0 = R0(6)

