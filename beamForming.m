clear all;
close all;
addpath('/Users/jayotsana/Documents/sem_3_labs/BIOSIM');
load('RF_phased.mat')
% figure;
% plot(RF)
param = struct();
param.fc        = 2.72e6;
param.kerf      = 5.0e-05;
param.width     = 2.5e-04;
param.pitch     = 3.0e-04;
param.Nelements = 64;
param.bandwidth = 74;
param.radius    = Inf;
param.height    = 0.0140;
param.focus     = 0.0600;
param.fs        = 10.88e6; 
disp(param)


%%

[x,z] = impolgrid([256 256],10e-2,pi/3,param);