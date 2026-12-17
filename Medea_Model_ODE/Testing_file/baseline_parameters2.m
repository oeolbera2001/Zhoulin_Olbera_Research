% It is not good practice to use global P when using structs across
% different files, so this file was created in order to have established
% parameters for individual files. When using this function, just call it
% inside of a file, and you will have a set of parameters to work with in
% that individual file without messing with the base parameters in this
% file. 

function P = baseline_parameters2()
    P.phi11 = 3.7;
    vf = 0.64;
    
    P.vf = [1, vf, vf^2];
    P.vm = [1, vf, vf^2];
    P.ve = [1, vf, vf^2];
    
    for i = 1:3
        for j = 1:3
            P.phi(i,j) = P.phi11 * P.vf(i) * P.vm(j);
        end
    end
    
    P.psi = 0.1;
    
    P.mu_f = [1/14, 1/14, 1/14]; %G33 about 2
    P.mu_m = [1/10, 1/10, 1/10];
    P.mu_e = [0.088, 0.088, 0.088]; %G33 about 2
    
    %P.mu_f = [1/14, 1/14, 1/14]; %OG 
    %P.mu_e = [1/10, 1/10, 1/10]; %OG
    
    %P.mu_f = [1/14, 1/14, 1/14]; %G33 about 1 
    %P.mu_e = [1/10, 1/10, 1/5]; %G33 about 1
    
    P.mu_0 = 0.1; %all non Medea offspring of Medea Het Mothers that live
    P.mu_1 = 1; %all Het Medea offspring of Medea Homo Mothers that live

P.K = 100;
end 
