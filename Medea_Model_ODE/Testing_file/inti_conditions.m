% This file was created because in order to accurately attain a threshold
% for the medea reversal process, we need to make sure we have the correct
% initial conditions starting at the WFE as vf varies. 

function output = inti_conditions(vf) 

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
    P = baseline_parameters2;
    param_syms = [psi,mu_f1, mu_m1, ...
                  mu_e1, phi11, K];
    
    param_vals = [P.psi, P.mu_f(1), P.mu_m(1), ...
        P.mu_e(1), P.phi(1,1), P.K];
    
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
    
    for k = 1:length(vf_vals)
    
            tempE1 = subs(E1_num(4), vf, vf_vals(k));
            tempE2 = subs(E2_num(4), vf, vf_vals(k));
            tempE3 = subs(E3_num(4), vf, vf_vals(k));
            
            leftE1 = symvar(tempE1);
            leftE2 = symvar(tempE2);
            leftE3 = symvar(tempE3);
            
            tempE1 = subs(tempE1, leftE1, vf_vals(k));
            tempE2 = subs(tempE2, leftE2, vf_vals(k));
            tempE3 = subs(tempE3, leftE3, vf_vals(k));
    
            E1_plot(k) = double(tempE1);
            E2_plot(k) = double(tempE2);
            E3_plot(k) = double(tempE3);
    
            if E1_plot(k) < 0 || E2_plot(k) < 0 || E3_plot(k) < 0
                E1_plot(k) = NaN;
                E2_plot(k) = NaN;
                E3_plot(k) = NaN;
            end
    end
    


end