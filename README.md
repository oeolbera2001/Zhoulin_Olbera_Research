# ODE MEDEA modeling project 

This project focuses on the modeling of the Maternal-effect dominant embryonic arrest (MEDEA) gene-drive system in mosquitoes.
Matlab and Mathematica were used to run this project. 

ODE.m and baseline_parameters.m store the ODE model and parameters for the model. These need to be in any folder wants to run simulations with the model.

## Results
To create the bifurcation diagram, use Bifurcation_plot_MEDEA.m. You can use the initial conditions here to run simulations. 

To verify the numerical stability, use MFE_numerical_stability.m.

For the stability analysis of the MEDEA free equilibrium and MEDEA complete equilibrium, go to Zhuolin_Olbera_Research/Model_Analysis/MCE_Stability_analysis.nb and Zhuolin_Olbera_Research/Model_Analysis/Stability_calculation_MFE.nb

## Ongoing work

Under Testing_file, you can see some ongoing work. 

bisection_method.m can be used to reduce computation time to find a minimum population threshold of mosquitoes to introduce depending on the initial conditions and fitness. Details on the set up can be found in the file. 

medea_function.m takes in initial conditions and fitness parameter v_f to run a simulation with the MEDEA model. This file stores the simulation values in a vector allowing you to work with other simulation scenarios at the same time.

Under Forward_medea_homozygous.m, and Bisection_method_forward_medea.m you can find the minimum threshold for a MEDEA population being introduced into a wild-type population. The file with the homozygous label simulates the case where we only introduce homozygous individuals, while the other files describes the heterozygous case. 

Under Bisection_method_reversalWFE.m, you can find the reversal scenario being simulated. The reversal scenario is the case in which the gene-drive is successful, and we want to reverse the result by introducing wild-type mosquitoes to return to a wild-type population. 







