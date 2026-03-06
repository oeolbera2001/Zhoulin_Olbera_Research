%% This script serves as practicing the next generation method to calculation Ro values
% I used the SEIR model from An introduction to compartmental modeling for
%the budding infectious disease modeler Julie C. Blackwood & Lauren M. Childs

%% Good practice to write this at the top of a script from what I have seen
clear; clc;

%% Define symbolic variables
syms beta sigma gamma mu N S E I real

%% Disease-state vector
x = [E; I];

%% Define F(x) 
% This is supposed to be the compartment that takes in the new infections.
% According to the paper, the second component is 0 becuase I is not
% receiving new infections, just transitioned infections from E?
% This was a point of confusion for me.

F_vec = [beta*(I/N)*S;
         0];

%% Define V(x) 
%This component takes into account all the other inputs and outputs that
%are going on (mortality and transitions between different states)

V_vec = [(sigma + mu)*E;
         (gamma + mu)*I - sigma*E];

%% Compute Jacobians 

JF = jacobian(F_vec, x);
JV = jacobian(V_vec, x);

%% Disease free equilibrium (DFE) is (N,0,0,0)
% Only need (N,0,0) since R was not included in calculation.

F_mat = simplify(subs(JF, [S, E, I], [N, 0, 0]));
V_mat = simplify(subs(JV, [S, E, I], [N, 0, 0]));

F_mat;
V_mat;

%% Next generation matrix F * inv(V)

next_gen_m = simplify(F_mat*inv(V_mat));   

%% Compute eigenvalues 

eigNGM = simplify(eig(next_gen_m));
disp(eigNGM)

%% Spectral radius = R0

R0 = simplify(max(abs(eigNGM)));
disp(R0)

