%% Ultrasound RF Processing & Beamforming
close all;
clear;
clc;

addpath('/Users/jayotsana/Documents/sem_3_labs/BIOSIM');

%% Load RF data
load('RF_phased.mat');     % Variable RF: [Nt x Nchannels]

% figure; plot(RF); title('Raw RF data');

%% Define acquisition / probe parameters
param = struct();
param.fc        = 2.72e6;      % [Hz] center frequency
param.kerf      = 5.0e-05;     % [m]
param.width     = 2.5e-04;     % [m]
param.pitch     = 3.0e-04;     % [m]
param.Nelements = 64;
param.bandwidth = 74;          % [%] (assumed fractional)
param.radius    = Inf;         % [m] linear array
param.height    = 0.0140;      % [m]
param.focus     = 0.0600;      % [m]
param.fs        = 10.88e6;     % [Hz] sampling frequency
param.c         = 1540;        % [m/s] speed of sound

disp(param);

%% Time axis & RF spectrum
[Nt, ~] = size(RF);
t  = (0:Nt-1).' / param.fs;               % [s]

Y = fft(RF, [], 1);                       % FFT along time, per channel
S = mean(abs(Y), 2);                      % average magnitude spectrum
f = (0:Nt-1).' * (param.fs / Nt) / 1e6;   % frequency axis in MHz

half = 1:floor(Nt/2);

figure;
plot(f(half), S(half));
xlabel('Frequency (MHz)');
ylabel('Average |FFT|');
grid on;
title('Average spectrum of RF');
exportgraphics(gcf, 'fftRF.png', 'Resolution', 300);

%% IQ demodulation & comparison in time
IQ = rf2iq(RF, param);

figure;
plot(t, RF(:,1), 'b');            
hold on;
plot(t, abs(IQ(:,1)), 'r');    
hold off;

xlabel('Time (s)');
ylabel('Amplitude');
legend('RF', 'abs(IQ)');
title('Comparison of RF and IQ Signal');
grid on;
% exportgraphics(gcf, 'RFIQcomparison.png', 'Resolution', 300);

%% Downsample IQ & compare spectra
IQ_sub   = resample(IQ, 1, 4);    % decimate by 4
param.fs = param.fs / 4;          % update sampling frequency

[Nts, ~] = size(IQ_sub);
Y_IQ     = fft(IQ_sub, [], 1);
S_IQ     = mean(abs(Y_IQ), 2);
f_IQ     = (0:Nts-1).' * (param.fs / Nts) / 1e6;   % in MHz

half_IQ = 1:floor(Nts/2);

figure;
plot(f(half),    S(half),    'b'); hold on;
plot(f_IQ(half_IQ), S_IQ(half_IQ), 'r');
grid on;
xlabel('Frequency (MHz)');
ylabel('Average |FFT|');
legend('RF', 'IQ (after rf2iq & /4)');
title('Comparison of RF and IQ Signal');
% exportgraphics(gcf, 'compare.png', 'Resolution', 300);

%% Transmit delays for two steering angles
width = 60/180*pi;     % transmit aperture width [rad]
tilt1 = 0;
tilt2 = 60;            % degrees (check expected units for txdelay)

delays1 = txdelay(param, tilt1, width);
delays2 = txdelay(param, tilt2, width);

figure;
plot(delays1, 'b'); hold on;
plot(delays2, 'r');
xlabel('Element index');
ylabel('Delay (s)');
title('Transmit delays');
legend('Tilt 1', 'Tilt 2');
grid on;
% exportgraphics(gcf, 'delays.png', 'Resolution', 300);

%% Polar grid for beamforming
[x, z] = impolgrid([256 256], 10e-2, pi/3, param);   % [m]

figure;
plot(x*1e2, z*1e2, 'ko', 'MarkerFaceColor', 'k');
xlabel('[cm]');
ylabel('[cm]');
title('Polar-type grid for a cardiac phased-array');
axis equal ij tight;
% exportgraphics(gcf, 'polarGrid.png', 'Resolution', 300);

Nx = numel(x);
Nz = numel(z);

%% Matrix-based DAS beamforming
tic;
M = dasmtx(IQ_sub, x, z, delays2, param);
toc;

% Beamformed IQ image (matrix formulation)
IQb = M * IQ_sub(:);
IQb = reshape(IQb, size(x));

DR = 30;   % [dB] dynamic range

B = abs(IQb);
B = 20*log10(B / (max(B,[],'all') + eps)) + DR;
B = uint8(255 * B / DR);

figure;
pcolor(x*100, z*100, B);
shading interp;
colormap gray;
c = colorbar;
c.YTick = [0 255];
c.YTickLabel = {'-30 dB','0 dB'};
title('Simulated ultrasound image (matrix DAS)');
ylabel('[cm]');
axis equal ij tight;
set(gca,'XColor','none','box','off');
exportgraphics(gcf, 'bmodeImg.png', 'Resolution', 300);

% Memory estimate for M (assuming double precision)
mem_bytes = numel(M) * 8;
mem_M_GB  = mem_bytes / 1024^3;

%% Iterative (sampled) DAS beamforming
c       = param.c;
Nch     = param.Nelements;
t       = (0:Nts-1).' / param.fs;             % time axis for IQ_sub
center  = (Nch+1)/2;
x_ch    = ((1:Nch) - center) * param.pitch;   % element positions [m]

beam    = zeros(size(x));
delyMat = zeros(size(x));

tic;
for e = 1:Nch
    fprintf('Channel %d / %d\n', e, Nch);
    r   = sqrt((x_ch(e) - x).^2 + z.^2);      % distance Tx+Rx
    t_rx = 2 * r / c;                          % two-way time-of-flight
    t_tx = delays2(65-e);
    tof = t_rx+t_tx;
    rfE = IQ_sub(:, e);                       % channel data
   
    % Interpolate along time using PCHIP
    delyMat = interp1(t, rfE, tof, 'linear', 0);
   
    beam = beam + delyMat;
end
toc;

B2 = abs(beam);
B2 = 20*log10(B2 / (max(B2(:)) + eps)) + DR;
B2 = uint8(255 * B2 / DR);

figure;
pcolor(x*100, z*100, B2);
shading interp;
colormap gray;
c = colorbar;
c.YTick = [0 255];
c.YTickLabel = {'-30 dB','0 dB'};
title('Simulated ultrasound image (iterative DAS)');
ylabel('[cm]');
axis equal ij tight;
set(gca,'XColor','none','box','off');
exportgraphics(gcf, 'itrbmodeImg.png', 'Resolution', 300);

% Memory estimate for one delay matrix (iterative) - also double
mem_iter_bytes = numel(delyMat) * 8;
mem_iter_GB    = mem_iter_bytes / 1024^3;