% Bisection method reversal from the MCE 

clear;
clc; 

Pr = baseline_parameters2;

%% Setting initial conditions at the MCE 

G_222 = (Pr.phi(3,3) * Pr.psi) / (2 * Pr.mu_f(3) * (Pr.mu_e(3) + Pr.psi));
E1_MCE = 0;
E2_MCE = 0;
E3_MCE = (1 - 1/G_222)*Pr.K;
F1_MCE = 0;
F2_MCE = 0;
F3_MCE = (Pr.psi*E1_MCE)/(2*Pr.mu_f(3));
M1_MCE = 0;
M2_MCE = 0;
M3_MCE = (Pr.psi*E1_MCE)/(2*Pr.mu_m(3));
tfinal = 10000; 

%% Bisection Method MCE 

% Creating the fitness vector and threshold value vector at each fitness.
vf_vec_reverseMCE = 0.55:0.05:1;
min_r_reverseMCE = NaN(size(vf_vec_reverseMCE));

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
iter = 0; % Keeps track of iterations in the while loop

for i = 1:length(vf_vec_reverseMCE)
    disp(vf_vec_reverseMCE(i))
    % Choose an interval [a,b] to look for a threshold.
    a = 1;
    b = 200000;
    iter = 0; % Keeps track of iterations in the while loop

    % Reversal simulations using a and b as introduction values for Medea
    % mosquitoes.
    a_int = medea_function(E1_MCE,E2_MCE,E3_MCE,F1_MCE + 0.5*a, F2_MCE, F3_MCE, M1_MCE + 0.5*a, M2_MCE, M3_MCE, tfinal, vf_vec_reverseMCE(i));
    b_int = medea_function(E1_MCE,E2_MCE,E3_MCE,F1_MCE + 0.5*b,F2_MCE,F3_MCE,M1_MCE + 0.5*b,M2_MCE,M3_MCE,tfinal,vf_vec_reverseMCE(i));
    E2_a = a_int(:,9);
    E2_b = b_int(:,9);
    E3_a = a_int(:,10); 
    E3_b = a_int(:,10); 


    % If the a value succeeds, then there is no need to continue looking for a
    % threshold. If b fails, the same logic holds. We check the last value of
    % the heterozygous eggs. If they disapperar, population replacement is
    % successful.
    if E2_a(end) < 1 && E3_a(end) < 1
        min_r_reverseMCE(i) = a;
        continue
    elseif E2_b(end) >= 1 
        disp("There is no minimum population found in your interval [a,b]")
        break
    end

    while (b-a) > tol && iter < max_iteration
        mid = (a + b) / 2; % Mid for midpoint
        mid_int = medea_function(E1_MCE,E2_MCE,E3_MCE,F1_MCE + 0.5*mid,F2_MCE,F3_MCE,M1_MCE + 0.5*mid,M2_MCE,M3_MCE,tfinal,vf_vec_reverseMCE(i));
        E2_mid = mid_int(:,9);
        E3_mid = mid_int(:,10); 

        if E2_mid(end) < 1 && E3_mid(end) < 1
            b = mid;   % mid succeeded, so threshold is in [a, mid]
        else
            a = mid;   % mid failed, so threshold is in [mid, b]
        end

        iter = iter + 1;
        
    end

    min_r_reverseMCE(i) = ceil(b); % Choose ceiling of b at the end of while loop
    disp(min_r_reverseMCE(i));

end

%% Plot for Medea reversal from the MCE

plot(vf_vec_reverseMCE, min_r_reverseMCE);

result_MCE = [2,4,7,11,18,33,69,176,611,39708];



