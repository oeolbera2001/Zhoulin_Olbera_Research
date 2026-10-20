%% Variables
clear;clc
close all
syms E1 E2 E3 F1 F2 F3 M1 M2 M3 NM NE 

% Parameters
syms psi mu_f1 mu_f2 mu_f3 mu_m1 mu_m2 mu_m3 phi11 phi12 phi21 phi22 phi13 phi23 phi32 phi33 phi31 mu_e1 mu_e2 mu_e3 K vf

%% Assumptions

mu_e2 = mu_e1;
mu_e3 = mu_e1;
mu_f2 = mu_f1;
mu_f3 = mu_f1;
mu_m2 = mu_m1;
mu_m3 = mu_m1;
mu_0 = 0;
mu_1 = 4/5;

%phi11 = 1;
%vf = 0.8;

phi12 = phi11*vf; 
phi21 = phi12; 

phi22 = phi11*vf^2;

phi13 = phi11*vf^2;
phi31 = phi13;

phi23 = phi11*vf^3;
phi32 = phi23;

phi33 = phi11*vf^4;



%% Smaller equations solved 

F1 = (psi*E1)/(2*mu_f1);
F2 = (psi*E2)/(2*mu_f2);
F3 = (psi*E3)/(2*mu_f3); 
M1 = (psi*E1)/(2*mu_m1);
M2 = (psi*E2)/(2*mu_m2);
M3 = (psi*E3)/(2*mu_m3);


%% Ei set up 

NM = M1 + M2 + M3;
NE = E1 + E2 + E3; 
tempE = 1 - NE/K;

E1t = (F1*M1/NM*phi11 + (0.5)*F1*M2/NM*phi12 + (0.5)*F2*M1/NM*phi21*mu_0 + 0.25*F2*M2/NM*phi22*mu_0)*tempE - psi*E1 - mu_e1*E1;

E2t = (0.5*F1*M2/NM*phi12 + F1*M3/NM*phi13 + 0.5*F2*M1/NM*phi21 + 0.5*F2*M2/NM*phi22...
     + 0.5*F2*M3/NM*phi23+ F3*M1/NM*phi31*mu_1 + 0.5*F3*M2/NM*phi32*mu_1) * tempE - psi*E2 - mu_e2*E2;

E3t = (0.25*F2*M2/NM*phi22 + 0.5*F2*M3/NM*phi23 + 0.5*F3*M2/NM*phi32 + F3*M3/NM*phi33)*tempE - psi*E3 - mu_e3*E3; 



%% Solve steady state for Ei 

% Creates a struct storing steady states. 
out = solve([E1t==0,E2t==0,E3t==0], [E1,E2,E3]);

%% Jacobian Calculation

%Set symbolic vector
X = [E1,E2,E3];

% RHS equations matching X vector
F = [E1t,E2t,E3t];

%Calculate Jacobian 

J = jacobian(F,X);


%% First call and set parameter values
baseline_parameters;
param_syms = [psi,mu_f1, mu_m1, ...
              mu_e1, phi11, K];

param_vals = [P.psi, P.mu_f(1), P.mu_m(1), ...
    P.mu_e(1), P.phi(1,1), P.K];

% Testing jacobian stuff for plotting
%njac = subs(J,[E1,E2,E3],[out.E1(1),out.E2(1),out.E3(1)])
%njacn = subs(njac , [param_syms,vf], [param_vals,vf_vals(1)])
%njacnn = double(njacn)
%rho = abs(real(eig(njacnn)))

%% Evaluate

vf_vals = linspace(0.01,1,100);
E1_ss = out.E1;
E2_ss = out.E2;
E3_ss = out.E3;

E1_num = subs(E1_ss, param_syms, param_vals);
E2_num = subs(E2_ss, param_syms, param_vals);
E3_num = subs(E3_ss, param_syms, param_vals);

%% Filtering

n = length(E2_num);

E1_plot = NaN(4, length(vf_vals));
E2_plot = NaN(4, length(vf_vals));
E3_plot = NaN(4, length(vf_vals));
stab13 = NaN(4,length(vf_vals));
stab23 = NaN(4, length(vf_vals));

for i = 1:n
    for k = 1:length(vf_vals)

        %try
        tempE1 = subs(E1_num(i), vf, vf_vals(k));
        tempE2 = subs(E2_num(i), vf, vf_vals(k));
        tempE3 = subs(E3_num(i), vf, vf_vals(k));
        
        leftE1 = symvar(tempE1);
        leftE2 = symvar(tempE2);
        leftE3 = symvar(tempE3);
        
        tempE1 = subs(tempE1, leftE1, vf_vals(k));
        tempE2 = subs(tempE2, leftE2, vf_vals(k));
        tempE3 = subs(tempE3, leftE3, vf_vals(k));

        E1_plot(i,k) = double(tempE1);
        E2_plot(i,k) = double(tempE2);
        E3_plot(i,k) = double(tempE3);

        if E1_plot(i,k) < 0 || E2_plot(i,k) < 0 || E3_plot(i,k) < 0
            E1_plot(i,k) = NaN;
            E2_plot(i,k) = NaN;
            E3_plot(i,k) = NaN;
        end
        
        % Jacobian 
        njac = subs(J,[E1,E2,E3],[E1_plot(i,k),E2_plot(i,k), E3_plot(i,k) ]);
        njac = subs(njac , param_syms, param_vals);
        leftover = symvar(njac);
        njac = subs(njac, leftover, vf_vals(k));
        
        % Spectral radius
        rho = max(real(eig(double(njac))));
        
        % Check for stability
        if rho < 0
            stab23(i,k) = 1; % Stable
        else 
            stab23(i,k) = 0; % Unstable
        end

        % Check for stability
        if rho < 0
            stab13(i,k) = 1; % Stable
        else 
            stab13(i,k) = 0; % Unstable
        end



        % catch
        % 
        %     E2_plot(i,k) = NaN;
        %     E3_plot(i,k) = NaN;
        % 
        % end

    end

   
end

% figure
% hold on
% grid on
% view(3)
% 
% for i = 1:n
%     % Stable
%     E2_stable = E2_plot(i,:);
%     E3_stable = E3_plot(i,:);
%     vf_stable = vf_vals;
% 
%     E2_stable(stab23(i,:) ~= 1) = NaN;
%     E3_stable(stab23(i,:) ~= 1) = NaN;
%     vf_stable(stab23(i,:) ~= 1) = NaN;
% 
%     plot3(vf_vals, E2_stable, E3_stable, 'b-', 'LineWidth', 2)
% 
% 
%     % Unstable
%     E2_unstable = E2_plot(i,:);
%     E3_unstable = E3_plot(i,:);
%     vf_unstable = vf_vals;
% 
%     E2_unstable(stab23(i,:) ~= 0) = NaN;
%     E3_unstable(stab23(i,:) ~= 0) = NaN;
%     vf_unstable(stab23(i,:) ~= 0) = NaN;
% 
%     plot3(vf_vals, E2_unstable, E3_unstable, 'r--', 'LineWidth', 2)
% 
% end
% 
% axis([0, 1, -1, 100, -1, 92])
% xlabel('$v_f$','Interpreter','latex','FontSize',25)
% ylabel('$E_1$','Interpreter','latex','FontSize',25)
% zlabel('$E_2$','Interpreter','latex','FontSize',25)
% title('$E_1$ vs $E_2$','Interpreter', 'latex', 'FontSize',30)





%% Plot for vf vs E_1 vs E_3

% figure
% hold on
% grid on
% view(3)
% 
% for i = 1:n
%     % Stable
%     E1_stable = E1_plot(i,:);
%     E3_stable = E3_plot(i,:);
%     vf_stable = vf_vals;
% 
%     E1_stable(stab13(i,:) ~= 1) = NaN;
%     E3_stable(stab13(i,:) ~= 1) = NaN;
%     vf_stable(stab13(i,:) ~= 1) = NaN;
% 
%     plot3(vf_vals, E1_stable, E3_stable, 'b-', 'LineWidth', 2)
% 
% 
%     % Unstable
%     E1_unstable = E1_plot(i,:);
%     E3_unstable = E3_plot(i,:);
%     vf_unstable = vf_vals;
% 
%     E1_unstable(stab13(i,:) ~= 0) = NaN;
%     E3_unstable(stab13(i,:) ~= 0) = NaN;
%     vf_unstable(stab13(i,:) ~= 0) = NaN;
% 
%     plot3(vf_vals, E1_unstable, E3_unstable, 'r--', 'LineWidth', 2)
% 
% end
% 
% axis([0, 1, -1, 100, -1, 100])
% xlabel('v_f','Interpreter','none')
% ylabel('E_1','Interpreter','none')
% zlabel('E_3','Interpreter','none')
% title('Bifurcation Plot')

%% vf vs E1 vs E2 using RGB colors 
figure
hold on
grid on
view(3)

% Predefine 4 distinct RGB colors (one per steady-state line)
colors = [
    0.00, 0.10, 0.99;  % Medea Free color
    0.00, 0.00, 0.00;  % Coexistence 
    0.47, 0.67, 0.00;  % Medea complete 
    0.99, 0.70, 0.99;  % Wild-type free 
];
% Alternatively: colors = lines(n);

for i = 1:n
    % Pick color for current steady state
    currentColor = colors(i, :);
    
    % --- Stable (Solid Line) ---
    E2_stable = E2_plot(i,:);
    E3_stable = E3_plot(i,:);
    vf_stable = vf_vals;
    
    mask_stable = (stab23(i,:) ~= 1);
    E2_stable(mask_stable) = NaN;
    E3_stable(mask_stable) = NaN;
    vf_stable(mask_stable) = NaN;
    
    plot3(vf_stable, E2_stable, E3_stable, '-', ...
          'Color', currentColor, 'LineWidth', 2);
    
    % --- Unstable (Dashed Line) ---
    E2_unstable = E2_plot(i,:);
    E3_unstable = E3_plot(i,:);
    vf_unstable = vf_vals;
    
    mask_unstable = (stab23(i,:) ~= 0);
    E2_unstable(mask_unstable) = NaN;
    E3_unstable(mask_unstable) = NaN;
    vf_unstable(mask_unstable) = NaN;
    
    plot3(vf_unstable, E2_unstable, E3_unstable, '--', ...
          'Color', currentColor, 'LineWidth', 2);
end

axis([0, 1, -1, 100, -1, 92])
xlabel('$v_f$', 'Interpreter', 'latex', 'FontSize', 25)
ylabel('$E_1$', 'Interpreter', 'latex', 'FontSize', 25)
zlabel('$E_2$', 'Interpreter', 'latex', 'FontSize', 25)
title('$E_1$ vs $E_2$', 'Interpreter', 'latex', 'FontSize', 30)

%% Plot vf vs E1 vs E2

figure
hold on
grid on
view(3)

for i = 1:n
    % Stable
    E1_stable = E1_plot(i,:);
    E2_stable = E2_plot(i,:);
    vf_stable = vf_vals;
    
    E1_stable(stab13(i,:) ~= 1) = NaN;
    E2_stable(stab13(i,:) ~= 1) = NaN;
    vf_stable(stab13(i,:) ~= 1) = NaN;

    plot3(vf_vals, E1_stable, E2_stable, 'b-', 'LineWidth', 2)

    % Unstable
    E1_unstable = E1_plot(i,:);
    E2_unstable = E2_plot(i,:);
    vf_unstable = vf_vals;

    E1_unstable(stab13(i,:) ~= 0) = NaN;
    E2_unstable(stab13(i,:) ~= 0) = NaN;
    vf_unstable(stab13(i,:) ~= 0) = NaN;

    plot3(vf_vals, E1_unstable, E2_unstable, 'r--', 'LineWidth', 2)

end

axis([0, 1, -1, 100, -1, 50])
xlabel('$v_f$','Interpreter','latex','FontSize', 20)
ylabel('$E_0$','Interpreter','latex','FontSize', 20)
zlabel('$E_1$','Interpreter','latex','FontSize', 20)
title('$E_0$ vs $E_1$','Interpreter','latex','FontSize', 30)


%% vf vs E_1 vs E_3

% vf_vals = linspace(0,1,200);
% E1_ss = out.E1;
% 
% E1_num = subs(E1_ss, param_syms, param_vals);
% E3_num = subs(E3_ss, param_syms, param_vals);
% 
% n = length(E2_num);
% 
% figure
% hold on
% grid on 
% view(3)
% 
% for i = 1:n
% 
%     E1_plot = NaN(size(vf_vals));
%     E3_plot = NaN(size(vf_vals));
% 
%     for k = 1:length(vf_vals)
%         try
%             E1_plot(k) = double(subs(E1_num(i), vf, vf_vals(k)));
%             E3_plot(k) = double(subs(E3_num(i), vf, vf_vals(k)));
%         catch
%             E1_plot(k) = NaN;
%             E3_plot(k) = NaN;
%         end
%     end
% 
%     plot3(vf_vals, E1_plot, E3_plot)
% end
% 
% axis([0 1 0 66 0 66])
% xlabel('v_f')
% ylabel('E_1')
% zlabel('E_3')
% title('Bifurcation plot')

%% Updaated vf vs. E1 vs. E3

% vf_vals = linspace(0.01,1,100);
% E1_ss = out.E1;
% E3_ss = out.E3;
% 
% E1_num = subs(E1_ss, param_syms, param_vals);
% E3_num = subs(E3_ss, param_syms, param_vals);
% 
% n = length(E2_num);
% 
% E1_plot = NaN(size(vf_vals));
% E3_plot = NaN(size(vf_vals));
% stab13 = NaN(size(vf_vals));
% 
% 
% for i = 1:n
%     for k = 1:length(vf_vals)
% 
%         %try
% 
%         tempE1 = subs(E1_num(i), vf, vf_vals(k));
%         tempE3 = subs(E3_num(i), vf, vf_vals(k));
% 
%         leftE1 = symvar(tempE1);
%         leftE3 = symvar(tempE3);
% 
%         tempE1 = subs(tempE1, leftE1, vf_vals(k));
%         tempE3 = subs(tempE3, leftE3, vf_vals(k));
% 
%         E1_plot(i,k) = double(tempE1);
%         E3_plot(i,k) = double(tempE3);
% 
%         njac = subs(J,[E1,E2,E3],[out.E1(i),out.E2(i),out.E3(i)]);
%         njac = subs(njac , param_syms, param_vals);
%         leftover = symvar(njac);
%         njac = subs(njac, leftover, vf_vals(k));
% 
%         rho = max(real(eig(double(njacn))));
% 
%         disp(rho)
% 
%         if rho < 0
%             stab13(i,k) = 1; % Stable
%         else 
%             stab13(i,k) = 0; % Unstable
%         end
% 
%         % catch
%         % 
%         %     E1_plot(i,k) = NaN;
%         %     E3_plot(i,k) = NaN;
%         % 
%         % end
% 
%     end
% 
% 
% end
% 
% figure
% hold on
% grid on
% view(3)
% 
% for i = 1:n
% 
%     % Stable
%     E1_stable = E1_plot(i,:);
%     E3_stable = E3_plot(i,:);
%     vf_stable = vf_vals;
% 
%     E1_stable(stab13(i,:) ~= 1) = NaN;
%     E3_stable(stab13(i,:) ~= 1) = NaN;
%     vf_stable(stab13(i,:) ~= 1) = NaN;
% 
%     plot3(vf_stable, E1_stable, E3_stable, 'b-', 'LineWidth', 2)
% 
%     % Unstable
%     E1_unstable = E1_plot(i,:);
%     E3_unstable = E3_plot(i,:);
%     vf_unstable = vf_vals;
% 
%     E1_unstable(stab13(i,:) ~= 0) = NaN;
%     E3_unstable(stab13(i,:) ~= 0) = NaN;
%     vf_unstable(stab13(i,:) ~= 0) = NaN;
% 
%     plot3(vf_unstable, E1_unstable, E3_unstable, 'r--', 'LineWidth', 2)
% 
% end
% 
% axis([0, 1, -1, 72, -1, 72])
% xlabel('v_f')
% ylabel('E_1')
% zlabel('E_3')
% title('Bifurcation Plot')
% legend('Stable','Unstable')




%% Eigenvalues and stability

% Xeq = [out.E1;out.E2;out.E3];
% eig_val = sym(zeros(3,4));
% 
% for i = 1:4
% 
%     temp_Xeq = [Xeq(i), Xeq(i+4), Xeq(i+8)];
%     J_eq2 = simplify(subs(J,X,temp_Xeq));
%     eig_temp = eig(J_eq2);
%     eig_val(:,i) = eig_temp;
% 
% end


%% This has not been verified
% tol = 1e-6;

% for a = 1:4
%     for b = a+1:4
% 
%         dist = sqrt((E2_plot(a,:) - E2_plot(b,:)).^2 + ...
%                     (E3_plot(a,:) - E3_plot(b,:)).^2);
% 
%         idx = find(dist < tol);
% 
%         if ~isempty(idx)
%             fprintf('Branches %d and %d meet near:\n', a, b)
% 
%             for j = idx
%                 fprintf('vf = %.6f, E2 = %.6f, E3 = %.6f\n', ...
%                         vf_vals(j), E2_plot(a,j), E3_plot(a,j));
%             end
%         end
%     end
% end




