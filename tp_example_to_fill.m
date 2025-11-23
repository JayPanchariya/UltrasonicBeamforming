fi([], 1, 16)clear all;
close all;

%% Geometry (mm)
x = [1 1 1  2 2 2  3 3 3];
z = [1 2 3  1 2 3  1 2 3];

%% Object reflectivity
o = [0 0 2  1 0 0  0 0 0]';
N = length(o(:));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Display de the object using imshow
O = zeros(3,3);
for n = 1:N, O(z(n), x(n)) = o(n); end
O_big = imresize(O, 100, 'nearest');  % scale by 100×
figure;
imshow(O_big);
title('Ground-truth reflectivity'); xlabel('x'); ylabel('z');
exportgraphics(gcf,'GT1.png','Resolution',300);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Transducers
xt = [1 2 3];
zt = 0;
L = length(xt);

%% Time parameters
fs = 10 %(MHz)
Dt = 1/fs %(us)
c = 1.5	%(mm/us)

K = 50;

%% Direct problem
H = [];
y = zeros(K, L);
kd_all  = zeros(N, L);
for l = 1:L

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Calculate the tof (time of flight) from transducer l
    t = sqrt( (x - xt(l)).^2 + (z - zt).^2 );
    tof = (t*2)/c;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    kd = round(tof(:)'/Dt);
    kd(kd < 1) = 1; kd(kd > K) = K;
    kd_all(:, l) = kd;

    %% Building Hl matrix
    Hl = zeros(K,N);
    for n = 1:N
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Fill the Hl matrix for transducer l
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        k = kd(n);
        Hl(k, n) = 1;
    end
    H = [H;Hl];

    %% Linear simulation
    y(:,l) = Hl*o(:);

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Add to y a gaussien white noise of variance 0.01
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rng(0);
noise_var = 0.01;
y = y + sqrt(noise_var)* randn(size(y));

figure;
subplot(3,1,1),plot(y(:,1)),grid on, title('Channel 1'), xlabel('sample')
subplot(3,1,2),plot(y(:,2)),grid on, title('Channel 2'), xlabel('sample')
subplot(3,1,3),plot(y(:,3)),grid on, title('Channel 3'), xlabel('sample')
exportgraphics(gcf, 'channel.png', 'Resolution', 300)
%% Inverse problem
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Define Mdas, the DAS (delay and sum) matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Mdas = zeros(N, K*L);
for n = 1:N
    for l = 1:L
        k = kd_all(n, l);                    % sample to pick for voxel n from channel l
        col = (l-1)*K + k;                   % column in stacked y(:)
        Mdas(n, col) = Mdas(n, col) + 1;     % sum contributions across channels
    end
end
Mdas = Mdas / L;
o_est = Mdas*y(:);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Display the estimated object
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
O_est = zeros(3,3);
for n = 1:N
    O_est(z(n), x(n)) = o_est(n);
end

figure;
subplot(1,2,1); imshow(O);title('Ground-truth'); xlabel('x'); ylabel('z');
subplot(1,2,2); imshow(O_est);title('DAS reconstruction'); xlabel('x'); ylabel('z');

exportgraphics(gcf, 'GTvsreconstructed.png', 'Resolution', 300)



