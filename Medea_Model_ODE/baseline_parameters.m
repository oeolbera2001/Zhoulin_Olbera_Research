global P

%P.phi0 = 3; %OG
%P.vf = [0.8, 0.9, 1]; %OG 

%P.phi0 = 1.2; %G33 about 1 
%P.vf = [0.8, 0.9, 0.64]; %G33 about 1 

% P.phi0 = 1.5; %G33 about 2
% P.vf = [0.8, 0.9, 0.7]; %G33 about 2 
% P.vm = P.vf;
% P.ve = P.vf;
% 
% for i = 1:3
%     for j = 1:3
%         P.phi(i,j) = P.phi0*P.vf(i)*P.vm(j);
%     end
% end

P.phi11 = 3.7;
vf = 0.70;

P.vf = [1, vf, vf^2];
P.vm = [1, vf, vf^2];
P.ve = [1, vf, vf^2];

for i = 1:3
    for j = 1:3
        P.phi(i,j) = P.phi11 * P.vf(i) * P.vm(j);
    end
end

P.psi = 0.1;

P.mu_f = [1/14, 1/14, 1/14]; %G33 about 2
P.mu_m = [1/10, 1/10, 1/10];
P.mu_e = [0.088, 0.088, 0.088]; %G33 about 2

%P.mu_f = [1/14, 1/14, 1/14]; %OG 
%P.mu_e = [1/10, 1/10, 1/10]; %OG

%P.mu_f = [1/14, 1/14, 1/14]; %G33 about 1 
%P.mu_e = [1/10, 1/10, 1/5]; %G33 about 1

P.mu_0 = 0; %all non Medea offspring of Medea Het Mothers that live
P.mu_1 = 0.8; %all Het Medea offspring of Medea Homo Mothers that live

P.K = 100;

%calculate steady-state values 
E3_ss = P.K * (1 - (P.mu_f(3) * (P.psi + P.mu_e(3))/((1/2) * P.ve(3) * P.phi(3) * P.psi))); 
F3_ss = 0.5 * P.psi / P.mu_f(3) * E3_ss;
M3_ss = 0.5 * P.psi / P.mu_m(3) * E3_ss; 

disp(E3_ss)
disp(F3_ss)
disp(M3_ss)

%calcualte G33
G33 = (1/2) * P.ve(3) * (P.phi(3)/P.mu_f(3))* (P.psi / (P.psi + P.mu_e(3)));


%P.phi(1,1) = 0.5
%P.mu_f(1) = 0.84

%P.phi(3,3) = 0.5
%P.psi = 0.07
%P.mu_f(2) = 0.04


