% This is a file that runs the medea simulations with introducing MEDEA
% mosquitos in intervals.

clear;
clc;

Pf = baseline_parameters2;

%% Population Reproduction number G_000

G_000 = (Pf.phi(1,1) * Pf.psi) / (2 * Pf.mu_f(1) * (Pf.mu_e(1) + Pf.psi));

%% Initial conditions at the MFE

% M for Medea population that I am introducing
M = 10;

% Type up analytical expression for E1 later
E1_MFE = (1 - 1/G_000)*Pf.K;
E2_MFE = 0;
E3_MFE = 0;
F1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_f(1));
F2_MFE = 0;
F3_MFE = 0;
M1_MFE = (Pf.psi*E1_MFE)/(2*Pf.mu_m(1));
M2_MFE = 0;
M3_MFE = 0;
tfinal = 7;

%% 

vf_vec = 0.55:0.01:1; 
min_r = NaN(size(vf_vec)); 

for i = 1:length(vf_vec)

    MFE = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal, vf_vec(i));
    last_week = MFE(end,:);
    counter = 0;

    while last_week(2) > 1 && last_week(5) > 1

        new_week = medea_function(last_week(8), last_week(9), last_week(10), last_week(2), last_week(3) + 0.5*M, last_week(4), last_week(5), last_week(6) + 0.5*M, last_week(7), tfinal, vf_vec(i));
        last_week = new_week(end,:);
        counter = counter + M;
        disp(last_week(2));

    end
    
    min_r(i) = counter; 

end



%% Code testing for the loop above

% MFE_pert = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE + 20, F3_MFE, M1_MFE, M2_MFE+20, M3_MFE, tfinal, 0.7);
% last_week = MFE_pert(end,:);
% 
% MFE_pert2 = medea_function(last_week(8), last_week(9), last_week(10), last_week(2), last_week(3) + 20, last_week(4), last_week(5), last_week(6)+20, last_week(7), tfinal, 0.7);
% new_week = MFE_pert2(end,:);
% 
% last_week = new_week;




