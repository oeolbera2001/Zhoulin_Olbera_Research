clearvars
close all
clc

global P

baseline_parameters;

%% initial conditions
%E1 = P.K * (1 - (P.mu_f(3) * (P.psi + P.mu_e(1))/((1/2) * P.ve(1)*P.phi(1)*P.psi)))*0.8;
E1 = (P.K*(-2*P.mu_e(1)*P.mu_f(1) + (-2*P.mu_f(1) + P.phi(1,1)*P.psi))/ (P.phi(1,1)*P.psi));
E2 = 0;
E3 = 0;
F1 = 0.5*P.psi/P.mu_f(3)*E1*0.8;
F2 = 0;
F3 = 0;
M1 = 0.5*P.psi/P.mu_m(3)*E1*0.8;
M2 = 0;
M3 = 0;

X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
tfinal = 1000;
tspan = linspace(0,tfinal,500); % output time points

%% time integration
[t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
%disp(X)
%% extract the solution variables 
F1 = X(:,1);
M1 = X(:,4);
E1 = X(:,7);

%% calcualte G33
%G33 = (1/2) * P.ve(3) * (P.phi(3)/P.mu_f(3))* (P.psi / (P.psi + P.mu_e(3)))



%% ploting frequncies 
figure_setups; 
hold on
% Plot E1, F1, M1 with different colors
plot(t, E1, 'g-', 'LineWidth', 2, 'DisplayName', 'E3'); % Black for E3
plot(t, F1, 'b-', 'LineWidth', 2, 'DisplayName', 'F3'); % Blue for F3
plot(t, M1, 'r-', 'LineWidth', 2, 'DisplayName', 'M3'); % Red for M3

% Steady-state values
E1_ss = P.K * (1 - (P.mu_f(1) * (P.psi + P.mu_e(1))/((1/2) * P.ve(1) * P.phi(1) * P.psi))); 
F1_ss = 0.5 * P.psi / P.mu_f(1) * E1_ss;
M1_ss = 0.5 * P.psi / P.mu_m(1) * E1_ss;

% Add horizontal lines for steady-state values with different colors
yline(E1_ss, 'g--', 'LineWidth', 1, 'Label', 'E1 Steady State', 'Color', 'g'); % Green for E1 SS
yline(F1_ss, 'b--', 'LineWidth', 1, 'Label', 'F1 Steady State', 'Color', 'b'); % Blue for F1 SS
yline(M1_ss, 'r--', 'LineWidth', 1, 'Label', 'M1 Steady State', 'Color', 'r'); % Red for M1 SS


xlabel('t')
ylabel('frequency')
legend('E1', 'F1', 'M1');
hold off;


%% Checking stability via jacobian: 

