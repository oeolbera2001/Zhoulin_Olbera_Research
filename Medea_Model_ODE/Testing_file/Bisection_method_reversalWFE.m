%% Bisection method reversal 

% Calling Parameter function and naming it Pr for reversal 
Pr = baseline_parameters2;

%% Initial Conditions from the WFE

E1_WFE = 0;
E2_WFE = 23.1866;
E3_WFE = 51.6948;
F1_WFE = 0;
F2_WFE = 0.5*Pr.psi/Pr.mu_f(2)*E2_WFE;
F3_WFE = 0.5*Pr.psi/Pr.mu_f(3)*E3_WFE;
M1_WFE = 0;
M2_WFE = 0.5*Pr.psi/Pr.mu_m(2)*E2_WFE;
M3_WFE = 0.5*Pr.psi/Pr.mu_m(3)*E3_WFE;
tfinal = 10000;


%% Initial Conditions from the MCE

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


%% Bisection Method using WFE

% Creating the fitness vector and threshold value vector at each fitness.
vf_vec_reverseWFE = 0.55:0.05:1;
min_r_reverseWFE = NaN(size(vf_vec_reverseWFE));

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
iter = 0; % Keeps track of iterations in the while loop

for i = 1:length(vf_vec_reverseWFE)
    disp(vf_vec_reverseWFE(i))
    % Choose an interval [a,b] to look for a threshold.
    a = 1;
    b = 200000;
    iter = 0; % Keeps track of iterations in the while loop

    % Reversal simulations using a and b as introduction values for Medea
    % mosquitoes.
    a_int = medea_function(E1_WFE,E2_WFE,E3_WFE,F1_WFE + 0.5*a, F2_WFE, F3_WFE, M1_WFE + 0.5*a, M2_WFE, M3_WFE, tfinal, vf_vec_reverseWFE(i));
    b_int = medea_function(E1_WFE,E2_WFE,E3_WFE,F1_WFE + 0.5*b,F2_WFE,F3_WFE,M1_WFE + 0.5*b,M2_WFE,M3_WFE,tfinal,vf_vec_reverseWFE(i));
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
        mid_int = medea_function(E1_WFE,E2_WFE,E3_WFE,F1_WFE + 0.5*mid,F2_WFE,F3_WFE,M1_WFE + 0.5*mid,M2_WFE,M3_WFE,tfinal,vf_vec_reverseWFE(i));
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

plot(vf_vec_reverseWFE, min_r_reverseWFE); 

a_int = medea_function(E1_WFE,E2_WFE,E3_WFE,F1_WFE + 0.5*105722, F2_WFE, F3_WFE, M1_WFE + 0.5*105722, M2_WFE, M3_WFE, tfinal, 1);
disp(a_int(end,:))