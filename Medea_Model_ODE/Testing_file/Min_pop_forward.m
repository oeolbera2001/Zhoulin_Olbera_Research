% This script is used to find the minimum population of MEDEA individuals
% needed to overtake a wild-type population

clear;
clc;

Pf = baseline_parameters2;

%% Population Reproduction number G_000

G_000 = (Pf.phi(1,1) * Pf.psi) / (2 * Pf.mu_f(1) * (Pf.mu_e(1) + Pf.psi));

%% Initial conditions at the MFE

% M for Medea population that I am introducing
M = 400;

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
tfinal = 5000;

%% Testing the Medea function with the MFE 

% MFE = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal, 0.7);
% MFE(end,:);
% 
% MFE_perturbed = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE + M, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal, 0.7);
% MFE_perturbed(end,:);


%% Now we will do the same for the forward medea

vf_vec_forward = 0.55:0.05:1;
r_vec_forward = 1:1:2000;
min_r_forward = NaN(size(vf_vec_forward));

for i = 1:length(vf_vec_forward)
    disp(vf_vec_forward(i))
    for j = 1:length(r_vec_forward)
        
        perturbation = medea_function(E1_MFE,E2_MFE,E3_MFE,F1_MFE,F2_MFE + 0.5*r_vec_forward(j),F3_MFE,M1_MFE,M2_MFE + 0.5*r_vec_forward(j),M3_MFE,tfinal,vf_vec_forward(i));
        
        pert_E1 = perturbation(:,8);
        
        if (pert_E1(end) < 1)
            min_r = r_vec_forward(j);
            min_r_forward(vf_vec_forward(i)) = min_r;
            break;

        end

    end

end


%% This section is a sanity check.

% Between tfinal = 4000 and tfinal = 5000, our system stabalizes at the MFE

MFE_perturbed = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE + 0.5*7151, F3_MFE, M1_MFE, M2_MFE + 0.5*7151, M3_MFE, 4000, 0.55);
MFE_perturbed(end,:)

%% Saving what I got from the loop above: 

vf_plot = [0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.9];
min_pop = [1124, 587, 325, 183, 101, 52, 21 ,2];

plot (vf_plot, min_pop)

