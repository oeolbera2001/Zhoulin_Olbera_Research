clearvars
%close all
clc

global P

baseline_parameters;

%% initial conditions
%E1 = P.K * (1 - (P.mu_f(1) * (P.psi + P.mu_e(1))/((1/2) * P.ve(1)*P.phi(1)*P.psi)));
%E1 = P.K*(-2*P.mu_e(1)*P.mu_f(1) + (-2*P.mu_f(1) + P.phi(1,1))*P.psi)/ (P.phi(1,1)*P.psi);
E1 = 9.5113;
%E2 = 0;
E2 = 46.9624;
%E3 = 0;
E3 = 21.9543;
F1 = 0.5*P.psi/P.mu_f(1)*E1;
F2 = 0.5*P.psi/P.mu_f(2)*E2;
F3 = 0.5*P.psi/P.mu_f(3)*E3;
M1 = 0.5*P.psi/P.mu_m(1)*E1;
M2 = 0.5*P.psi/P.mu_m(2)*E2;
M3 = 0.5*P.psi/P.mu_m(3)*E3;

X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
tfinal = 2000;
tspan = linspace(0,tfinal,200); % output time points

%% time integration
[t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
%disp(X)
%% extract the solution variables 
F1 = X(:,1);
M1 = X(:,4);
E1 = X(:,7);

F2 = X(:,2);
M2 = X(:,5);

E2 = X(:,8);
E3 = X(:,9);


%% Conditions taken from analytical analysis

% So far, everything matches, except for the value of R0 that I derived

% From Block A11 in stability conditions
G00 = (P.phi(1,1)*P.psi)/(2*P.mu_f(1)*(P.psi + P.mu_e(1))) % G00 > 1 for stability
G01 = 1/2*1/2*(P.phi(1,2)/P.mu_f(1))*(P.psi/(P.psi+P.mu_e(2)));
G10 = 1/2*1/2*(P.phi(2,1)/P.mu_f(2))*(P.psi/(P.psi+P.mu_e(2)));

% From block A22
% R0 < 1 is the condition for stability
R0 = ((P.mu_e(1) + P.psi)*(P.mu_f(2)*P.mu_m(1)*P.phi(1,2) + P.mu_f(1)*P.mu_m(2)*P.phi(2,1)))/(2*P.mu_f(2)*P.mu_m(2)*P.phi(1,1)*(P.mu_e(2) + P.psi))

% This has to be less than 1 to meet stability requirements
uval = P.mu_f(1)*P.phi(2,1)*(P.mu_e(1) + P.psi)/(2*P.phi(1,1)*P.mu_f(2)*(P.mu_e(2) + P.psi))

RG = (G01*P.mu_m(1) + G10*P.mu_m(2))/(G00*P.mu_m(2))

%% ploting frequncies 
figure_setups; 
hold on
% Plot E1, F1, M1 with different colors
plot(t, E1, 'g-', 'LineWidth', 2, 'DisplayName', 'E1'); % Black for E1
plot(t, E2, 'b-', 'LineWidth', 2, 'DisplayName', 'F1'); % Blue for F1
plot(t, E3, 'r-', 'LineWidth', 2, 'DisplayName', 'M1'); % Red for M1

% Steady-state values
E1_ss = P.K*(-2*P.mu_e(1)*P.mu_f(1) + (-2*P.mu_f(1) + P.phi(1,1))*P.psi)/ (P.phi(1,1)*P.psi); 
F1_ss = 0.5 * P.psi / P.mu_f(1) * E1_ss;
M1_ss = 0.5 * P.psi / P.mu_m(1) * E1_ss;

% Add horizontal lines for steady-state values with different colors
% yline(E1_ss, 'g--', 'LineWidth', 1, 'Label', 'E1 Steady State', 'Color', 'g'); % Green for E1 SS
% yline(F1_ss, 'b--', 'LineWidth', 1, 'Label', 'F1 Steady State', 'Color', 'b'); % Blue for F1 SS
% yline(M1_ss, 'r--', 'LineWidth', 1, 'Label', 'M1 Steady State', 'Color', 'r'); % Red for M1 SS

xlabel('t')
ylabel('frequency')
legend('E1', 'E2', 'E3');
hold off;


%% Figure Heterozygotes

figure_setups; 
hold on
% Plot E1, F1, M1 with different colors
plot(t, E2, 'g-', 'LineWidth', 2, 'DisplayName', 'E1'); % Black for E1
plot(t, F2, 'b-', 'LineWidth', 2, 'DisplayName', 'F1'); % Blue for F1
plot(t, M2, 'r-', 'LineWidth', 2, 'DisplayName', 'M1'); % Red for M1


xlabel('t')
ylabel('frequency')
legend('E2', 'F2', 'M2');
hold off;


