clearvars
%close all
clc

global P

baseline_parameters;
%Bifurcation_plot_MEDEA;

%% initial conditions

%For the reversal, I chose vf = 0.64, E2 = 24.9075, E3 = 42.7556 from the
%bifrucation diagram in the MM, M+ equilibrium.
% For the reversal, R = 26 at vf = 0.64 caused a the populations to move
% towards the MFE
R = 26; %The amount of wild-type released back into the population for reversal

E1 = 0;
E2 = 24.9075;
E3 = 42.7556;
F1 = 0;
F2 = 0.5*P.psi/P.mu_f(2)*E2;
F3 = 0.5*P.psi/P.mu_f(3)*E3;
M1 = 0;
M2 = 0.5*P.psi/P.mu_m(2)*E2;
M3 = 0.5*P.psi/P.mu_m(3)*E3;

X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
tfinal = 2000;
tspan = linspace(0,tfinal,1000); % output time points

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
% Conditions for stability MCE from analytical analysis

% Conditions for A22 block 

% Det B11 value had to be less than 1 for stability
detB11 = (P.mu_f(3)*P.phi(2,3)*(P.mu_e(3) + P.psi))/(2*P.mu_f(2)*P.phi(3,3)*(P.mu_e(2) + P.psi))

% has to be > 1 
product_matrix = ((P.mu_f(3)*P.mu_m(2)*P.phi(2,3)+P.mu_1*P.mu_f(2)*P.mu_m(3)*P.phi(3,2))*(P.mu_e(3)+P.psi))/(2*P.phi(3,3)*P.mu_f(2)*P.mu_m(2)*(P.mu_e(2)+P.psi))


% A22 matrix consitions

% G33 > 0 for stability condition to be met
G33 = (P.phi(3,3)*P.psi)/(2*P.mu_f(3)*(P.mu_e(3) + P.psi))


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

plot(t, E1, 'g-', 'LineWidth', 2, 'DisplayName', 'E0'); % Black for E2
plot(t, E2, 'b-', 'LineWidth', 2, 'DisplayName', 'E1'); % Blue for F2
plot(t, E3, 'r-', 'LineWidth', 2, 'DisplayName', 'E2'); % Red for M2

% Steady-state values
E1_ss = P.K * (-2*P.mu_e(1)*P.mu_f(1) + (-2*P.mu_f(1)+P.phi(1,1))*P.psi)/(P.phi(1,1)*P.psi); 
F1_ss = 0.5 * P.psi / P.mu_f(1) * E1_ss;
M1_ss = 0.5 * P.psi / P.mu_m(1) * E1_ss;

% Add horizontal lines for steady-state values with different colors
%yline(E1_ss, 'g--', 'LineWidth', 1, 'Label', 'E1 Steady State', 'Color', 'g'); % Green for E1 SS
%yline(F1_ss, 'b--', 'LineWidth', 1, 'Label', 'F1 Steady State', 'Color', 'b'); % Blue for F1 SS
%yline(M1_ss, 'r--', 'LineWidth', 1, 'Label', 'M1 Steady State', 'Color', 'r'); % Red for M1 SS


xlabel('$t$', 'Interpreter','latex')
ylabel('Population Size', 'Interpreter', 'latex')
legend('$E0$', '$E1$', '$E2$','Interpreter', 'latex', 'Location','northwest');
hold off;


%% Plotting reversal

% Call Forward medea function and place initial conditions.

wtfe = forward_medea_function(0, E2, E3, 0, F2, F3, 0, M2, M3, tfinal, 0.64);

% Data for the wild-type free equilibrium
time_sim_w = wtfe(:,1);
E1_w = wtfe(:,2); 
E2_w = wtfe(:,3); 
E3_w = wtfe(:,4);
F1_w = wtfe(:,5);
F2_w = wtfe(:,6);
F3_w = wtfe(:,7);
M1_w = wtfe(:,8);
M2_w = wtfe(:,9);
M3_w = wtfe(:,10);


pert_store = forward_medea_function(E1_w(end),E2_w(end),E3_w(end),0.5*R+F1_w(end),F2_w(end),F3_w(end),0.5*R+M1_w(end),M2_w(end),M3_w(end),tfinal,0.64);


% Data from the perturbed wtfe simulation
time_sim_p = pert_store(:,1);
E1_p = pert_store(:,2); 
E2_p = pert_store(:,3); 
E3_p = pert_store(:,4);

% Cut up vectors
time_sim_wnew = time_sim_w(1:end);
E1_wnew = E1_w(1:end);
E2_wnew = E2_w(1:end);
E3_wnew = E3_w(1:end);

time_sim_pnew = time_sim_p(1:end);
E1_pnew = E1_p(1:end);
E2_pnew = E2_p(1:end);
E3_pnew = E3_p(1:end);

% Append cut up vectors into new vector 
time_sim = [time_sim_wnew; time_sim_wnew(end) + time_sim_pnew];
E1_last = [E1_wnew;E1_pnew];
E2_last = [E2_wnew;E2_pnew];
E3_last = [E3_wnew;E3_pnew];

% Plot 
figure_setups; 
hold on
% Plot E1_last, E2_last, E3_last 
plot(time_sim, E1_last, 'g-', 'LineWidth', 2, 'DisplayName', 'E0'); % Green for E0_last
plot(time_sim, E2_last, 'b-', 'LineWidth', 2, 'DisplayName', 'E1'); % Blue for E1_last
plot(time_sim, E3_last, 'r-', 'LineWidth', 2, 'DisplayName', 'E2'); % Red for E2_last

xlabel('$t$', 'Interpreter','latex')
ylabel('Population Size', 'Interpreter', 'latex')
legend('$E0$', '$E1$', '$E2$','Interpreter', 'latex', 'Location','northwest');
hold off;

%% Ploting to find min introduction populations (R)

% vf_vec = 0.64;
% r_vec = 1:1:50;
% min_r = [];
% 
% 
% for i = 1:length(vf_vec)
%     vf = vf_vec(i);
%     P.vf = [1,vf,vf^2]; %UPdate other v values and phis
%     P.vm = [1, vf, vf^2];
%     P.ve = [1, vf, vf^2];
% 
%     for i = 1:3
%         for j = 1:3
%             P.phi(i,j) = P.phi11 * P.vf(i) * P.vm(j);
%         end
%     end
%     disp(P.vf)
%     for j = 1:length(r_vec) 
% 
%         r_temp = r_vec(j); %The amount of wild-type released back into the population for reversal
% 
%         E1 = 0;
%         E2 = 24.9075;
%         E3 = 42.7556;
%         F1 = 0.5*r_temp;
%         F2 = 0.5*P.psi/P.mu_f(2)*E2;
%         F3 = 0.5*P.psi/P.mu_f(3)*E3;
%         M1 = 0.5*r_temp;
%         M2 = 0.5*P.psi/P.mu_m(2)*E2;
%         M3 = 0.5*P.psi/P.mu_m(3)*E3;
% 
% 
%         X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
%         tfinal = 1000;
%         tspan = linspace(0,tfinal,1000); % output time points
% 
%         [t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
%         disp(X)
% 
%         E1_temp = X(:,7);
%         E3_temp = X(:,9);
% 
% 
% 
%         if (E1_temp(1000) > 1) && (E3_temp(1000) < 1e-2)
%             min_r = [min_r, r_temp];
%             break;
% 
%         end
%     end
% end