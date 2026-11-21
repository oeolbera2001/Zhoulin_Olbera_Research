% This file was created to find the minimum population required for the 
% reverse process of the MEDEA gene-drive 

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

% W = 60;
% 
% WFE = medea_function(E1,E2,E3,F1,F2,F3,M1,M2,M3,tfinal,0.64);
% last_vals = WFE(end,:)
% 
% WFE_perturbed = medea_function(E1,E2,E3,F1 + 0.5*W,F2,F3,M1 + 0.5*W,M2,M3,tfinal,0.64);
% last_vals_pert = WFE_perturbed(end,:)

%% We use this block to find the minimum R while varying different vf values.
% This is for the reverse medea case, as we start at the wtfe, and we
% perturb by introducing a population R
% 
% We want to evaleate the minimum R at different vf values. 

vf_vec_reverse = 0.60:0.04:1;
r_vec_reverse = 1:1:5000;
min_r_reverse = [];

for i = 1:length(vf_vec_reverse)
    for j = 1:length(r_vec_reverse)

        perturbation = medea_function(E1,E2,E3,F1 + 0.5*r_vec_reverse(j),F2,F3,M1 + 0.5*r_vec_reverse(j),M2,M3,tfinal,vf_vec_reverse(i));
        pert_E2 = perturbation(:,9);

        % Checks to see if in the last time step there is still a heterozygous population
        if (pert_E2(end) < 1)
            min_r_reverse = [min_r_reverse, r_vec_reverse(j)];
            disp(vf_vec_reverse(i))
            break;

        end

    end

end

% The loop stops at vf = 0.92
min_r_reverse

%% Saving result for min_r_reveerse

vf_plot = [0.6, 0.64, 0.68, 0.72, 0.76, 0.8, 0.84, 0.88, 0.92];
min_pop = [17,29,47,75,119,191,314,545,1055];

plot(vf_plot, min_pop)

%%

result = medea_function(E1,E2,E3,F1 + 0.5*8000,F2,F3,M1 + 0.5*8000,M2,M3,tfinal,1);

plot(result(:,1) , result(:, 9))

%% Implement bisection method in order to find minimum R population 
