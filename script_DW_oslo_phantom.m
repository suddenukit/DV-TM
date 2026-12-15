clear;
clc;

%% Load the zero-angle DW acquisition
rootID = fileparts(mfilename('fullpath'));
S = load(fullfile(rootID,'data','L7_DW_TheGB.mat'));
scan   = S.scan;
probe  = S.probe;

[~, ia] = min(abs(scan.polar_angles));
RFdata = double(S.RFdata(:,:,ia));   % samples x receive elements
[Nt,Nx] = size(RFdata);

%% Get acquisition parameters and define the homogeneous medium
fs = double(scan.sampling_frequency);
fc = double(scan.center_frequency);
c1 = double(scan.sound_speed);
dt = 1/fs;

elementPos = double(probe.probe_geometry);  % x,y,z in meters
x_axis = elementPos(:,1);
dx = mean(diff(x_axis));
theta = double(scan.polar_angles(ia));
azimuth = double(scan.azimuth_angles(ia));
txDelay = double(scan.t0_delays(ia,:)).';
txApod = double(scan.tx_apodizations(ia,:)).';
txOrigin = double(scan.transmit_origins(ia,:));
focusDistance = double(scan.focus_distances(ia));
initialTime = double(scan.initial_times(ia));
t_axis = initialTime + dt*(0:Nt-1).';


%% Define the image grid
zMin = 3e-3;
zMax = 50e-3;
dz1 = c1*dt/2;
z1_axis = (zMin:dz1:zMax).';
Nz1 = numel(z1_axis);

%% Calculate the DW transmit travel distance
direction = [sin(theta)*cos(azimuth), ...
             sin(theta)*sin(azimuth), cos(theta)];
virtualSource = txOrigin + focusDistance*direction;
sourceToElements = sqrt(sum((elementPos-virtualSource).^2,2));
active = txApod ~= 0;

% tau_e = (distance(source,element_e) - referenceDistance)/c1.
% Fit only the common time reference, not the source position or sound speed.
referenceDistance = median(sourceToElements(active)-c1*txDelay(active));

[X,Z] = meshgrid(x_axis,z1_axis);
qAcq = sqrt((X-virtualSource(1)).^2 + virtualSource(2)^2 ...
            + (Z-virtualSource(3)).^2) - referenceDistance;

%% Define the Fourier grid
NtFFT = pow2(nextpow2(Nt+1)+2);     % Same padding as the pipe script
NxFFT = pow2(nextpow2(Nx+1)+1);
F0 = (0:NtFFT/2-1)/dt/NtFFT;
Kx0 = (-NxFFT/2:NxFFT/2-1)/dx/NxFFT;
[Kx,F] = meshgrid(Kx0,F0);

%% Beamform using TM migration and the DW warp
D_t_x = RFdata;

% The FFT starts sample 1 at zero, but the acquisition starts at initialTime.
% exp(-i*2*pi*f*initialTime) restores the recorded transmit time reference.
t0_offset = -initialTime;
tShiftMig = x_axis*sin(theta)/c1 + t0_offset;
Filter_F_x = zeros(NtFFT/2,Nx);
for ix = 1:Nx
    Filter_F_x(:,ix) = exp(1i*2*pi*tShiftMig(ix)*F0');
end

D_F_x = fft(D_t_x,NtFFT,1);
D_F_x = D_F_x(1:NtFFT/2,:);
D_F_x = D_F_x.*Filter_F_x;
D_F_Kx = fftshift(fft(D_F_x,NxFFT,2),2);

params.Nt = Nt;
params.Nx = Nx;
params.dt = dt;
params.dx = dx;
params.NtFFT = NtFFT;
params.NxFFT = NxFFT;
params.F = F;
params.Kx = Kx;
params.x_axis = x_axis;
params.z_axis = z1_axis;
params.Nz = Nz1;
params.theta0 = theta;
params.c0 = c1;
params.cB = c1;
params.qTheta = qAcq;              
params.virtualSource = virtualSource;
params.referenceDistance = referenceDistance;

% Compatibility fields for the existing function; no pipe or second layer.
params.layer = 0;

tic;
[IQdata1,~,params] = f_LayerTMa_BdB1_DW(D_F_Kx,params);
migrationTime = toc;
assert(all(isfinite(IQdata1),'all') && any(abs(IQdata1(:)) > 0), ...
    'Migration returned an invalid or empty image.');

%% Display the normalized envelope and B-mode image
env1 = abs(IQdata1);
env1 = env1/max(env1(:));
bmode1 = 20*log10(max(env1,eps));

fig = figure('Name','Oslo phantom: zero-angle TM + warp', ...
             'Position',[100,100,1000,650]);
subplot(1,2,1);
imagesc(x_axis*1e3,z1_axis*1e3,env1);
clim([0 0.5]); colormap(gca,'hot'); axis image; colorbar;
xlabel('x (mm)'); ylabel('z (mm)');
title('Normalized Envelope: TM + DW Warp');

subplot(1,2,2);
imagesc(x_axis*1e3,z1_axis*1e3,bmode1);
clim([-60 0]); colormap(gca,'gray'); axis image; colorbar;
xlabel('x (mm)'); ylabel('z (mm)');
title('B-Mode: TM + DW Warp (dB)');

%% Save results
outputID = fullfile(rootID,'output','oslo_phantom');
if ~isfolder(outputID)
    mkdir(outputID);
end
savefig(fig,fullfile(outputID,'oslo_TM_warp_0angle.fig'));
exportgraphics(fig,fullfile(outputID,'oslo_TM_warp_0angle.png'),'Resolution',180);
save(fullfile(outputID,'oslo_TM_warp_0angle.mat'), ...
    'IQdata1','env1','bmode1','x_axis','z1_axis','ia','theta', ...
    'c1','fc','fs','virtualSource','referenceDistance','initialTime', ...
    't0_offset','migrationTime');

fprintf('TX %d: angle %.6f deg, source [%.4f %.4f %.4f] mm\n', ...
    ia,rad2deg(theta),virtualSource*1e3);
fprintf('Image: %d x %d; TM + warp: %.3f s\n',Nz1,Nx,migrationTime);
fprintf('Results saved in %s\n',outputID);
