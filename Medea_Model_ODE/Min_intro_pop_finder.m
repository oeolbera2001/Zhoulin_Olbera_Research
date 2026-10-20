%% This file was written to find the minimum introduction population for both forward and reverse medea scenarios

%% Set initial conditions

baseline_parameters;

E1 = 0;
E2 = 23.1866;
E3 = 51.6948;
F1 = 0;
F2 = 0.5*P.psi/P.mu_f(2)*E2;
F3 = 0.5*P.psi/P.mu_f(3)*E3;
M1 = 0;
M2 = 0.5*P.psi/P.mu_m(2)*E2;
M3 = 0.5*P.psi/P.mu_m(3)*E3;
tfinal = 2000;

%% We use this block to find the minimum R while varying different vf values.
% This is for the reverse medea case, as we start at the wtfe, and we
% perturb by introducing a population R

% We want to evaleate the minimum R at different vf values. 
vf_vec = 0.1:0.01:1;
r_vec = 1:1:50;
min_r = [];

for i = 1:length(vf_vec)
    
    for j = 1:length(r_vec)

        perturbation = forward_medea_function(0,E2,E3,0.5*r_vec(j),F2,F3,0.5*r_vec(j),M2,M3,tfinal,vf_vec(i));
        keyboard
        pert_E1 = perturbation(:,2);
        pert_E2 = perturbation(:,3);
        pert_E3 = perturbation(:,4);

        if (pert_E1(end) > 1)
            
            min_r = [min_r, r_vec(j)];
            min_r
            keyboard
            break;

        end

    end

end

