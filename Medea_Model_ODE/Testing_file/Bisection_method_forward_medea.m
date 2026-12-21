% Bisection Method Implementation for finding Min_pop

% clear;
% clc;

Pf = baseline_parameters2;

%% Population Reproduction number G_000

G_000 = (Pf.phi(1,1) * Pf.psi) / (2 * Pf.mu_f(1) * (Pf.mu_e(1) + Pf.psi));

%% Initial conditions at the MFE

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

%% Bisection method

%Choose an interval [a,b] to look for a threshold.
a = 1;
b = 100000000;

% Creating the fitness vector and threshold value vector at each fitness.
vf_vec_forward = 0.55:0.01:0.9;
min_r_forward = NaN(size(vf_vec_forward));

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
iter = 0; % Keeps track of iterations in the while loop

for i = 1:length(vf_vec_forward)
    disp(vf_vec_forward(i))
    % Choose an interval [a,b] to look for a threshold.
    a = 1;
    b = 10000;
    iter = 0; % Keeps track of iterations in the while loop

    % Forward simulations using a and b as introduction values for Medea
    % mosquitoes.
    a_int = medea_function(E1_MFE,E2_MFE,E3_MFE,F1_MFE,F2_MFE + 0.5*a,F3_MFE,M1_MFE,M2_MFE + 0.5*a,M3_MFE,tfinal,vf_vec_forward(i));
    b_int = medea_function(E1_MFE,E2_MFE,E3_MFE,F1_MFE,F2_MFE + 0.5*b,F3_MFE,M1_MFE,M2_MFE + 0.5*b,M3_MFE,tfinal,vf_vec_forward(i));
    E1_a = a_int(:,8);
    E1_b = b_int(:,8);

    % If the a value succeeds, then there is no need to continue looking for a
    % threshold. If b fails, the same logic holds. We check the last value of
    % the wild-type eggs. If they disapperar, population replacement is
    % successful.
    if E1_a(end) < 1
        min_r_forward(i) = a;
        continue
    elseif E1_b(end) >= 1
        disp("There is no minimum population found in your interval [a,b]")
        break
    end

    while (b-a) > tol && iter < max_iteration
        mid = (a + b) / 2;
        mid_int = medea_function(E1_MFE,E2_MFE,E3_MFE,F1_MFE,F2_MFE + 0.5*mid,F3_MFE,M1_MFE,M2_MFE + 0.5*mid,M3_MFE,tfinal,vf_vec_forward(i));
        E1_mid = mid_int(:,8);

        if E1_mid(end) < 1
            b = mid;   % mid succeeded, so threshold is in [a, mid]
        else
            a = mid;   % mid failed, so threshold is in [mid, b]
        end

        iter = iter + 1;
        
    end

    min_r_forward(i) = ceil(b); % Choose ceiling of b at the end of while loop
    disp(min_r_forward(i));

end

%% Plot for Forward Medea 
figure_setups2;
hold on;
plot(vf_vec_forward, min_r_forward); 

result_forward_heterozygous = [7153, 2432, 1124, 587, 326, 183, 102, 52, 21, 2];

%% Bisection method function test 

% forward_threshold_MFE = bisection_method(a, b, vf_vec_forward, min_r_forward, E1_MFE, E2_MFE, E3_MFE, F1_MFE, F2_MFE, F3_MFE, M1_MFE, M2_MFE, M3_MFE,tfinal);
% plot(forward_threshold_MFE(1,:), forward_threshold_MFE(2,:));


 