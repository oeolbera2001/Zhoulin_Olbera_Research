%% Bisection method reversal 
clear;
clc;

% Calling Parameter function and naming it Pr for reversal 
Pr = baseline_parameters2;
Bifurcation2;

%% Initial Conditions from the WFE

E1_WFE = 0;
F1_WFE = 0;
M1_WFE = 0;
tfinal = 10000;

% Gathering plot values from Bifurcation2 to use as initiaul conditions
E2_init = E2_plot(4,:);
E3_init = E3_plot(4,:);

%% Bisection Method using WFE

% Creating the fitness vector and threshold value vector at each fitness.
vf_vec_reverseWFE = 0.55:0.01:0.9;
min_r_reverseWFE = NaN(size(vf_vec_reverseWFE));

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
iter = 0; % Keeps track of iterations in the while loop
E2_cut = E2_init(55:end);
E3_cut = E3_init(55:end);

E2_cut(isnan(E2_cut)) = 0;
E3_cut(isnan(E3_cut)) = 0; 

for i = 1:length(vf_vec_reverseWFE)
    disp(vf_vec_reverseWFE(i))
    % Choose an interval [a,b] to look for a threshold.
    a = 1;
    b = 30000;
    iter = 0; % Keeps track of iterations in the while loop

    % Initial conditions that change as vf changes
    F2_WFE = 0.5*Pr.psi/Pr.mu_f(2)*E2_cut(i);
    F3_WFE = 0.5*Pr.psi/Pr.mu_f(3)*E3_cut(i);
    M2_WFE = 0.5*Pr.psi/Pr.mu_m(2)*E2_cut(i);
    M3_WFE = 0.5*Pr.psi/Pr.mu_m(3)*E3_cut(i);

    % Reversal simulations using a and b as introduction values for Medea
    % mosquitoes.
    a_int = medea_function(E1_WFE,E2_cut(i),E3_cut(i),F1_WFE + 0.5*a, F2_WFE, F3_WFE, M1_WFE + 0.5*a, M2_WFE, M3_WFE, tfinal, vf_vec_reverseWFE(i));
    b_int = medea_function(E1_WFE,E2_cut(i),E3_cut(i),F1_WFE + 0.5*b,F2_WFE,F3_WFE,M1_WFE + 0.5*b,M2_WFE,M3_WFE,tfinal,vf_vec_reverseWFE(i));
    E2_a = a_int(:,9);
    E2_b = b_int(:,9);
    E3_a = a_int(:,10); 
    E3_b = a_int(:,10); 


    % If the a value succeeds, then there is no need to continue looking for a
    % threshold. If b fails, the same logic holds. We check the last value of
    % the heterozygous eggs. If they disapperar, population replacement is
    % successful.
    if E2_a(end) < 1 && E3_a(end) < 1
        min_r_reverseWFE(i) = a;
        continue
    elseif E2_b(end) >= 1 
        disp("There is no minimum population found in your interval [a,b]")
        break
    end

    while (b-a) > tol && iter < max_iteration
        mid = (a + b) / 2;
        mid_int = medea_function(E1_WFE,E2_cut(i),E3_cut(i),F1_WFE + 0.5*mid,F2_WFE,F3_WFE,M1_WFE + 0.5*mid,M2_WFE,M3_WFE,tfinal,vf_vec_reverseWFE(i));
        E2_mid = mid_int(:,9);
        E3_mid = mid_int(:,10); 

        if E2_mid(end) < 1 && E3_mid(end) < 1
            b = mid;   % mid succeeded, so threshold is in [a, mid]
        else
            a = mid;   % mid failed, so threshold is in [mid, b]
        end

        iter = iter + 1;
        
    end

    min_r_reverseWFE(i) = ceil(b); % Choose ceiling of b at the end of while loop
    disp(min_r_reverseWFE(i));

end

%% Plot for Medea reversal from the WFE

hold on;
plot(vf_vec_reverseWFE, min_r_reverseWFE);
plot(vf_vec_forward, min_r_forward);
%plot(vf_vec_forward, min_r_forwardh); 

% figure
% plot(b_int(1:100,1), b_int(1:100,5))

%% Testing
% F2_WFE = 0.5*Pr.psi/Pr.mu_f(2)*E2_cut(11);
% F3_WFE = 0.5*Pr.psi/Pr.mu_f(3)*E3_cut(11);
% M2_WFE = 0.5*Pr.psi/Pr.mu_m(2)*E2_cut(11);
% M3_WFE = 0.5*Pr.psi/Pr.mu_m(3)*E3_cut(11);
% 
% a_int = medea_function(E1_WFE,E2_cut(10),E3_cut(10),F1_WFE + 0.5*25, F2_WFE, F3_WFE, M1_WFE + 0.5*25, M2_WFE, M3_WFE, tfinal, 0.64);
% b_int = medea_function(E1_WFE,E2_cut(11),E3_cut(11),F1_WFE + 0.5*28, F2_WFE, F3_WFE, M1_WFE + 0.5*28, M2_WFE, M3_WFE, tfinal, 0.65);
% disp(a_int(end,:))
% disp(b_int(end,:))