%define the ODE system 
%model 

function dXdt = ODE(t,X)
global P 

F1 = X(1);
F2 = X(2);
F3 = X(3);

M1 = X(4);
M2 = X(5);
M3 = X(6);

E1 = X(7);
E2 = X(8);
E3 = X(9);

F1t = 0.5*P.psi*E1 - P.mu_f(1)*F1;
F2t = 0.5*P.psi*E2 - P.mu_f(2)*F2;
F3t = 0.5*P.psi*E3 - P.mu_f(3)*F3;

M1t = 0.5*P.psi*E1 - P.mu_m(1)*M1;
M2t = 0.5*P.psi*E2 - P.mu_m(2)*M2;
M3t = 0.5*P.psi*E3 - P.mu_m(3)*M3;

NM = M1+M2+M3;
NE = E1+E2+E3;

temp1 = (F1*M1/NM*P.phi(1,1) + 0.5*F1*M2/NM*P.phi(1,2) + 0.5*F2*M1/NM*P.phi(2,1)*P.mu_0 + 1/4*F2*M2/NM*P.phi(2,2)*P.mu_0);

temp2 = (0.5*F1*M2/NM*P.phi(1,2) + F1*M3/NM*P.phi(1,3) + 0.5*F2*M1/NM*P.phi(2,1) + 1/2*F2*M2/NM*P.phi(2,2)...
     + 1/2*F2*M3/NM*P.phi(2,3)+ F3*M1/NM*P.phi(3,1)*P.mu_1 + 1/2*F3*M2/NM*P.phi(3,2)*P.mu_1);

temp3 = (1/4*F2*M2/NM*P.phi(2,2) + 0.5*F2*M3/NM*P.phi(2,3) + 0.5*F3*M2/NM*P.phi(3,2) + F3*M3/NM*P.phi(3,3));

tempE = 1-NE/P.K;

E1t = temp1*tempE-P.psi*E1-P.mu_e(1)*E1;
E2t = temp2*tempE-P.psi*E2-P.mu_e(2)*E2;
E3t = temp3*tempE-P.psi*E3-P.mu_e(3)*E3;

dXdt = [F1t;F2t;F3t;M1t;M2t;M3t;E1t;E2t;E3t];
end 