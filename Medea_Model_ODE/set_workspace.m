%% Set the MATLAB path to the libraries in this file's path
% (run this script first to change to the correct folder)
disp('Restoring default MATLAB path')
restoredefaultpath %

disp('Adding paths for local libraries')
prefix = mfilename('fullpath');
dirs = regexp(prefix,'[\\/]');
% this expects this file to be in lib's parent dir
addpath(genpath([prefix(1:dirs(end))]))