% This file was created to find the minimum population required for both
% the forward and reverse process of the MEDEA gene-drive 

P = baseline_parameters2;

E1 = 0;
E2 = 23.1866;
E3 = 51.6948;
F1 = 0;
F2 = 0.5*P.psi/P.mu_f(2)*E2;
F3 = 0.5*P.psi/P.mu_f(3)*E3;
M1 = 0;
M2 = 0.5*P.psi/P.mu_m(2)*E2;
M3 = 0.5*P.psi/P.mu_m(3)*E3;
tfinal = 10000;

%% Testing WFE

% W for wild-type population I am introducing
% The loop and this one instance agree that at v = 0.64, the population
% will be succesfully replaced at W = 22.

W = 60;

WFE = medea_function(E1,E2,E3,F1,F2,F3,M1,M2,M3,tfinal,0.64);
last_vals = WFE(end,:)

WFE_perturbed = medea_function(E1,E2,E3,F1 + 0.5*W,F2,F3,M1 + 0.5*W,M2,M3,tfinal,0.64);
last_vals_pert = WFE_perturbed(end,:)

%% Now I will use the initial condition at the MFE and taking a point from the bifurcation

% M for Medea population that I am introducing
M = 400;
% Type up analytical expression for E1 later
E1_MFE = 92.7413;
E2_MFE = 0;
E3_MFE = 0;
F1_MFE = (P.psi*E1_MFE)/(2*P.mu_f(1));
F2_MFE = 0;
F3_MFE = 0;
M1_MFE = (P.psi*E1_MFE)/(2*P.mu_m(1));
M2_MFE = 0;
M3_MFE = 0;
tfinal = 2000;

MFE = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal, 0.7);
MFE(end,:)

MFE_perturbed = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE + M, F3_MFE, M1_MFE, M2_MFE, M3_MFE, tfinal, 0.7);
MFE_perturbed(end,:)

%% We use this block to find the minimum R while varying different vf values.
% This is for the reverse medea case, as we start at the wtfe, and we
% perturb by introducing a population R
% 
% We want to evaleate the minimum R at different vf values. 

vf_vec_reverse = 0.60:0.04:1;
r_vec_reverse = 1:1:2000;
min_r_reverse = [];

for i = 1:length(vf_vec_reverse)

    for j = 1:length(r_vec_reverse)

        perturbation = medea_function(E1,E2,E3,F1 + 0.5*r_vec_reverse(j),F2,F3,M1 + 0.5*r_vec_reverse(j),M2,M3,tfinal,vf_vec_reverse(i));
        
        pert_E1 = perturbation(:,2);
        pert_E2 = perturbation(:,3);
        pert_E3 = perturbation(:,4);

        if (pert_E1(end) > 1)
            min_r_reverse = [min_r_reverse, r_vec_reverse(j)];
            break;

        end

    end

end

%% Now we will do the same for the forward medea

vf_vec_forward = 0.55:0.05:1;
r_vec_forward = 1:1:2000;
min_r_forward = [];
%min_r_forward = NaN(size(vf_vec_forward));

%for i = 1:length(vf_vec_forward)
for i = length(vf_vec_forward)-1
    for j = 1:length(r_vec_forward)

        perturbation = medea_function(E1_MFE,E2_MFE,E3_MFE,F1_MFE,F2_MFE + 0.5*r_vec_forward(j),F3_MFE,M1_MFE,M2_MFE + 0.5*r_vec_forward(j),M3_MFE,tfinal,vf_vec_forward(i));
        
        pert_E1 = perturbation(:,2);
        pert_E2 = perturbation(:,3);
        pert_E3 = perturbation(:,4);
 
        if (pert_E2(end) > 1)
            min_r_forward = [min_r_forward, r_vec_forward(j)];
            break;

        end

    end

end


MFE_perturbed = medea_function(E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE + 0.5*20, F3_MFE, M1_MFE, M2_MFE + 0.5*20, M3_MFE, tfinal, 0.95);
MFE_perturbed(end,:)