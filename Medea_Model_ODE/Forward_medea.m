clearvars
%close all
clc

global P

baseline_parameters;

%% initial conditions

R = 70; %The amount of wild-type released back into the population for reversal

E1 = 92.7413;
E2 = 0;
E3 = 0;
F1 = 0.5*P.psi/P.mu_f(1)*E1;
F2 = 0;
F3 = 0;
M1 = 0.5*P.psi/P.mu_m(1)*E1;
M2 = 0.;
M3 = 0;

X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
tfinal = 1500;
tspan = linspace(0,tfinal,1500); % output time points

%% time integration
[t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
%disp(X)
%% extract the solution variables 
F3 = X(:,3);
M3 = X(:,6);
E3 = X(:,9);

F2 = X(:,2);
M2 = X(:,5);
E2 = X(:,8);

F1 = X(:,1);
M1 = X(:,4);
E1 = X(:,7);
%% Conditions for stability MCE from analytical analysis

% % Conditions for A22 block 
% 
% % Det B11 value had to be less than 1 for stability
% detB11 = (P.mu_f(3)*P.phi(2,3)*(P.mu_e(3) + P.psi))/(2*P.mu_f(2)*P.phi(3,3)*(P.mu_e(2) + P.psi));
% 
% % has to be > 1 
% product_matrix = ((P.mu_f(3)*P.mu_m(2)*P.phi(2,3)+P.mu_1*P.mu_f(2)*P.mu_m(3)*P.phi(3,2))*(P.mu_e(3)+P.psi))/(2*P.phi(3,3)*P.mu_f(2)*P.mu_m(2)*(P.mu_e(2)+P.psi));
% 
% 
% % A22 matrix consitions
% 
% % G33 > 0 for stability condition to be met
% G33 = (P.phi(3,3)*P.psi)/(2*P.mu_f(3)*(P.mu_e(3) + P.psi));


%% ploting frequncies 
figure_setups; 
hold on
% Plot E3, F3, M3 with different colors
plot(t, E3, 'g-', 'LineWidth', 2, 'DisplayName', 'E3'); % Black for E3
plot(t, F3, 'b-', 'LineWidth', 2, 'DisplayName', 'F3'); % Blue for F3
plot(t, M3, 'r-', 'LineWidth', 2, 'DisplayName', 'M3'); % Red for M3

% Steady-state values
E3_ss = P.K * (-2*P.mu_e(3)*P.mu_f(3) + (-2*P.mu_f(3)+P.phi(3,3))*P.psi)/(P.phi(3,3)*P.psi); 
F3_ss = 0.5 * P.psi / P.mu_f(3) * E3_ss;
M3_ss = 0.5 * P.psi / P.mu_m(3) * E3_ss;

% Add horizontal lines for steady-state values with different colors
yline(E3_ss, 'g--', 'LineWidth', 1, 'Label', 'E3 Steady State', 'Color', 'g'); % Green for E3 SS
yline(F3_ss, 'b--', 'LineWidth', 1, 'Label', 'F3 Steady State', 'Color', 'b'); % Blue for F3 SS
yline(M3_ss, 'r--', 'LineWidth', 1, 'Label', 'M3 Steady State', 'Color', 'r'); % Red for M3 SS


xlabel('t')
ylabel('Population Size')
legend('E3', 'F3', 'M3');
hold off;

%% E2 plot

figure_setups; 
hold on
% Plot E2, F2, M2 with different colors
plot(t, E2, 'g-', 'LineWidth', 2, 'DisplayName', 'E2'); % Black for E2
plot(t, F2, 'b-', 'LineWidth', 2, 'DisplayName', 'F2'); % Blue for F2
plot(t, M2, 'r-', 'LineWidth', 2, 'DisplayName', 'M2'); % Red for M2

% Steady-state values
E2_ss = P.K * (-2*P.mu_e(2)*P.mu_f(2) + (-2*P.mu_f(2)+P.phi(2,2))*P.psi)/(P.phi(2,2)*P.psi); 
F2_ss = 0.5 * P.psi / P.mu_f(3) * E2_ss;
M2_ss = 0.5 * P.psi / P.mu_m(3) * E2_ss;

% Add horizontal lines for steady-state values with different colors
yline(E2_ss, 'g--', 'LineWidth', 1, 'Label', 'E2 Steady State', 'Color', 'g'); % Green for E2 SS
yline(F2_ss, 'b--', 'LineWidth', 1, 'Label', 'F2 Steady State', 'Color', 'b'); % Blue for F2 SS
yline(M2_ss, 'r--', 'LineWidth', 1, 'Label', 'M2 Steady State', 'Color', 'r'); % Red for M2 SS


xlabel('t')
ylabel('frequency')
legend('E2', 'F2', 'M2');
hold off;

%% Egg population plot

figure_setups; 
hold on
% Plot E2, F2, M2 with different colors
plot(t, E1, 'g-', 'LineWidth', 2, 'DisplayName', 'E0'); % Black for E2
plot(t, E2, 'b-', 'LineWidth', 2, 'DisplayName', 'F0'); % Blue for F2
plot(t, E3, 'r-', 'LineWidth', 2, 'DisplayName', 'M0'); % Red for M2

% Steady-state values
E1_ss = P.K * (-2*P.mu_e(1)*P.mu_f(1) + (-2*P.mu_f(1)+P.phi(1,1))*P.psi)/(P.phi(1,1)*P.psi); 
F1_ss = 0.5 * P.psi / P.mu_f(1) * E1_ss;
M1_ss = 0.5 * P.psi / P.mu_m(1) * E1_ss;

% Add horizontal lines for steady-state values with different colors
% yline(E1_ss, 'g--', 'LineWidth', 1, 'Label', 'E1 Steady State', 'Color', 'g'); % Green for E1 SS
% yline(F1_ss, 'b--', 'LineWidth', 1, 'Label', 'F1 Steady State', 'Color', 'b'); % Blue for F1 SS
% yline(M1_ss, 'r--', 'LineWidth', 1, 'Label', 'M1 Steady State', 'Color', 'r'); % Red for M1 SS


xlabel('$t$', 'Interpreter','latex')
ylabel('Population Size', 'Interpreter', 'latex')
legend('$E_{0}$', '$E_{1}$', '$E_{2}$','Interpreter', 'latex', 'Location','northwest');
hold off;

%% Simulation with equilibrium and perturbation combined

% eq_store = forward_medea_function(E1, E2, E3, F1, F2, F3, M1, M2, M3, tfinal);
% pert_store = forward_medea_function(E1, E2, E3, F1, R, F3, M1, R, M3, tfinal);



%% Ploting to find max introduction populations (R)
% 
% vf_vec = 0.02:0.02:1;
% r_vec = 1:1:50;
% 
% inf_vec = [];
% 
% for i = 1:length(r_vec) 
% 
% R = r_vec(i); %The amount of wild-type released back into the population for reversal
% vf = vf_vec(i);
% 
% E1 = 92.7413;
% E2 = 0;
% %E3 = P.K * (-2*P.mu_e(3)*P.mu_f(3) + (-2*P.mu_f(3)+P.phi(3,3))*P.psi)/(P.phi(3,3)*P.psi);
% E3 = 0;
% F1 = 0.5*P.psi/P.mu_f(1)*E1;
% F2 = 0.5*R;
% F3 = 0;
% M1 = 0.5*P.psi/P.mu_m(1)*E1;
% M2 = 0.5*R;
% M3 = 0;
% 
% X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
% tfinal = 1000;
% tspan = linspace(0,tfinal,1000); % output time points
% 
% [t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
% %disp(X)
% 
% E1_temp = X(:,7);
% 
%     if E1_temp(1000) == 0
% 
%         inf_vec = [inf_vec, 1]; % Infection is successful
% 
%     else
%         inf_vec = [inf_vec, 0];% Infection is not successful
% 
%     end
% disp(E1_temp(1000))
% end

