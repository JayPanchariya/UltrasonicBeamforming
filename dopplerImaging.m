
clear; clc;

load('PWI_disk.mat');  

% y: Nt x Nelements x Nacq (real RF)
[Nt, Ne, Nacq] = size(RF);

iq = zeros(Nt, Ne, Nacq, 'like', 1+1j);

for k = 1:Nacq
    iq(:,:,k) = rf2iq(RF(:,:,k), param.fs, param.fc);
end

dx = 1e-4;  
dz = 1e-4; 

[x, z] = meshgrid(-1.25e-2:dx:1.25e-2, 1e-2:dz:3.5e-2);
[Nz, Nx] = size(x);
Npix = Nz * Nx;

Ne = param.Nelements;
Nt = size(iq,1);

% Element x positions
x_e = ((0:Ne-1) - (Ne-1)/2) * param.pitch;   % 1 x Ne
z_e = zeros(1, Ne);                           % flat array

% Flatten grid
xv = x(:);    % Npix x 1
zv = z(:);    % Npix x 1

% Delay index table: Nt x Ne
delay_idx = zeros(Npix, Ne, 'uint32');

for e = 1:Ne
    dx_e = xv - x_e(e);
    dz_e = zv - z_e(e);
    dist  = sqrt(dx_e.^2 + dz_e.^2);   % one-way distance
    tof   = 2 * dist / param.c;             % two-way time
    idx   = round(tof * param.fs) + 1;

    % Clamp to valid samples
    idx(idx < 1)  = 1;
    idx(idx > Nt) = Nt;

    delay_idx(:, e) = uint32(idx);
end

k = 1;  % first acquisition
bf = zeros(Npix, 1, 'like', 1+1j);

for e = 1:Ne
    % IQ line for element e, acquisition k
    line_e = iq(:, e, k);   % Nt x 1
   
    % For each pixel p, pick sample line_e(delay_idx(p,e))
    idx_e = delay_idx(:, e);  % Npix x 1
   
    bf = bf + line_e(idx_e);
end

% Reshape to image
bf_img = reshape(bf, [Nz, Nx]);


env = abs(bf_img);
env = env / max(env(:) + eps);            % normalize
bmode = 20 * log10(env + 1e-6);           % log compression

figure;
imagesc(x(1,:)*1e3, z(:,1)*1e3, bmode);   % mm
colormap gray; axis image; xlabel('x (mm)'); ylabel('z (mm)');
title('B-mode image, acquisition 1');
caxis([-60 0]);   % dynamic range (adapt if needed)
colorbar;
exportgraphics(gcf, 'BmodeACQ_1.png', 'Resolution', 300); 



%% Doppler image
bf_all = zeros(Nz, Nx, Nacq, 'like', 1+1j);

for k = 1:Nacq
    bf = zeros(Npix,1,'like', 1+1j);
    for e = 1:Ne
        % IQ line for element e, acquisition k
        line_e = iq(:, e, k);   % Nt x 1
       
        % For each pixel p, pick sample line_e(delay_idx(p,e))
        idx_e = delay_idx(:, e);  % Npix x 1
       
        bf = bf + line_e(idx_e);
    end
    bf_all(:,:,k)=reshape(bf, [Nz, Nx]);
end

PRF = param.PRF;        % Hz, if available
fc  = param.fc;         % Hz

s = bf_all;             % Nz x Nx x Nacq

R1 = zeros(Nz, Nx, 'like', 1+1j);

for k = 1:(Nacq-1)
    R1 = R1 + s(:,:,k) .* conj(s(:,:,k+1));
end

delta_phi = angle(R1);   % mean phase shift
T = 1 / PRF;
c = param.c
v = (c ./ (4*pi*fc*T)) .* delta_phi;   % axial velocity map (m/s)


figure;
imagesc(x(1,:)*1e3, z(:,1)*1e3, v);
axis image; xlabel('x (mm)'); ylabel('z (mm)');
title('Doppler velocity (m/s)');
colormap jet; colorbar;
exportgraphics(gcf, 'Doppler_1.png', 'Resolution', 300); 


%%
% Optionally clip for nicer display:
% clim([-vmax vmax]);


% IQb: [Nz x Nx x Nacq] complex beamformed IQ images
% param: struct with at least fc, c, PRF, etc.
% [11 11] = size of the averaging kernel used by the estimator
%           (spatial smoothing in axial/lateral or axial/time depending on implementation)

Vd = iq2doppler(iq, param, [11 11]);   % Doppler velocity (m/s)

figure;
% Convert x,z to mm for nicer axes
x_mm = x(1,:) * 1e3;
z_mm = z(:,1) * 1e3;

% Choose a symmetric velocity range for display (e.g. ±0.2 m/s)
vmax = 0.2;   % adapt to your data

imagesc(x_mm, z_mm, Vd);
axis image;
xlabel('x (mm)');
ylabel('z (mm)');
title('Doppler velocity (m/s)');
colormap jet;
colorbar;
caxis([-vmax vmax]);  % symmetric color scale around 0
exportgraphics(gcf, 'Doppler_2.png', 'Resolution', 300); 

