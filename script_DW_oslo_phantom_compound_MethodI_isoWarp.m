clear;
clc;

%% Load all DW acquisitions
rootID = fileparts(mfilename('fullpath'));
S = load(fullfile(rootID,'data','L7_DW_TheGB.mat'));
scan = S.scan;
probe = S.probe;
[Nt,Nx,Na] = size(S.RFdata);
aInd = 1:Na;                       % Transmit events to compound
angles = double(scan.polar_angles(aInd));

%% Get acquisition parameters and define the homogeneous medium
fs = double(scan.sampling_frequency);
fc = double(scan.center_frequency);
c1 = double(scan.sound_speed);
dt = 1/fs;

elementPos = double(probe.probe_geometry);
x_axis = elementPos(:,1);
dx = mean(diff(x_axis));
assert(dx > 0 && max(abs(diff(x_axis)-dx)) < 1e-8 ...
    && max(abs(elementPos(:,2:3)),[],'all') < 1e-8, ...
    'TM expects an ordered, uniformly spaced linear array at y=z=0.');

%% Define the image grid (shared by all angles)
zMin = 3e-3;
zMax = 50e-3;
dz1 = c1*dt/2;
z1_axis = (zMin:dz1:zMax).';
Nz1 = numel(z1_axis);
[X,Z] = meshgrid(x_axis,z1_axis);

%% Define the Fourier grid
NtFFT = pow2(nextpow2(Nt+1)+2);
NxFFT = pow2(nextpow2(Nx+1)+1);
F0 = (0:NtFFT/2-1)/dt/NtFFT;
Kx0 = (-NxFFT/2:NxFFT/2-1)/dx/NxFFT;
[Kx,F] = meshgrid(Kx0,F0);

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
params.c0 = c1;
params.cB = c1;
params.layer = 0;                  % No second-layer propagation

%% Reconstruct each transmit using TM and the DW warp
IQdataAngles = complex(zeros(Nz1,Nx,Na));
virtualSources = zeros(Na,3);
referenceDistances = zeros(Na,1);
initialTimes = zeros(Na,1);
txDelayErrors = zeros(Na,1);
migrationTimes = zeros(Na,1);

totalTimer = tic;
for ia = 1:Na
    RFdata = double(S.RFdata(:,:,ia));
    theta = double(scan.polar_angles(ia));
    azimuth = double(scan.azimuth_angles(ia));
    txDelay = double(scan.t0_delays(ia,:)).';
    txApod = double(scan.tx_apodizations(ia,:)).';
    txOrigin = double(scan.transmit_origins(ia,:));
    focusDistance = double(scan.focus_distances(ia));
    initialTime = double(scan.initial_times(ia));
    assert(focusDistance < 0 && abs(azimuth) < 1e-5 && abs(theta) < pi/2, ...
        'This script expects DW steering in the x-z plane.');

    % The virtual source and its time reference change with the transmit.
    direction = [sin(theta)*cos(azimuth), ...
                 sin(theta)*sin(azimuth), cos(theta)];
    virtualSource = txOrigin + focusDistance*direction;
    sourceToElements = sqrt(sum((elementPos-virtualSource).^2,2));
    active = txApod ~= 0;
    referenceDistance = median(sourceToElements(active)-c1*txDelay(active));
    txDelayError = max(abs((sourceToElements(active)-referenceDistance)/c1 ...
                          - txDelay(active)));
    assert(txDelayError < dt/10, ...
        'The virtual-source model does not match the recorded transmit delays.');

    qAcq = sqrt((X-virtualSource(1)).^2 + virtualSource(2)^2 ...
                + (Z-virtualSource(3)).^2) - referenceDistance;

    % Restore each event's time reference, then apply linear angle compensation.
    t0_offset = -initialTime;
    tShiftMig = t0_offset * ones(size(x_axis));
    Filter_F_x = zeros(NtFFT/2,Nx);
    for ix = 1:Nx
        Filter_F_x(:,ix) = exp(1i*2*pi*tShiftMig(ix)*F0');
    end

    D_F_x = fft(RFdata,NtFFT,1);
    D_F_x = D_F_x(1:NtFFT/2,:).*Filter_F_x;
    D_F_Kx = fftshift(fft(D_F_x,NxFFT,2),2);

    params.theta0 = theta;
    params.qTheta = qAcq;          
    params.virtualSource = virtualSource;
    params.referenceDistance = referenceDistance;
    migrationTimer = tic;
    [IQdata1,~,params] = f_LayerTMa_BdB1_DW_PWTM_MethdI_isoWarp(D_F_Kx,params);
    migrationTimes(ia) = toc(migrationTimer);
    assert(all(isfinite(IQdata1),'all') && any(abs(IQdata1(:)) > 0), ...
        'Migration returned an invalid or empty image.');

    IQdataAngles(:,:,ia) = IQdata1;
    virtualSources(ia,:) = virtualSource;
    referenceDistances(ia) = referenceDistance;
    initialTimes(ia) = initialTime;
    fprintf('TX %2d: angle %7.3f deg; TM + warp %.3f s\n', ...
        ia,rad2deg(theta),migrationTimes(ia));
end

%% Coherent compounding (before envelope detection or normalization)
IQdata1 = mean(IQdataAngles,3);
totalTime = toc(totalTimer);
env1 = abs(IQdata1);
assert(max(env1(:)) > 0, 'The compounded image is empty.');
env1 = env1/max(env1(:));
bmode1 = 20*log10(max(env1,eps));

%% Display the compounded envelope and B-mode image
% fig = figure('Name','Oslo phantom: all-angle TM + warp', ...
%              'Position',[100,100,1000,650]);
% subplot(1,2,1);
% imagesc(x_axis*1e3,z1_axis*1e3,env1);
% clim([0 0.5]); colormap(gca,'hot'); axis image; colorbar;
% xlabel('x (mm)'); ylabel('z (mm)');
% title(sprintf('Normalized Envelope: %d DW Transmits',Na));
% 
% subplot(1,2,2);
% imagesc(x_axis*1e3,z1_axis*1e3,bmode1);
% clim([-60 0]); colormap(gca,'gray'); axis image; colorbar;
% xlabel('x (mm)'); ylabel('z (mm)');
% title('B-Mode: Coherent TM + DW Warp (dB)');

fig = figure('Name','Oslo phantom: all-angle TM + warp');
imagesc(x_axis*1e3,z1_axis*1e3,bmode1);
clim([-60 0]); colormap(gca,'gray'); axis image; colorbar;
xlabel('x (mm)'); ylabel('z (mm)');
title(sprintf('Normalized Envelope: %d DW Transmits',Na));
outputID = fullfile(rootID,'output','oslo_phantom');
savefig(fig,[outputID '.fig']);

%% Save individual complex images and the compounded result
% outputID = fullfile(rootID,'output','oslo_phantom');
% if ~isfolder(outputID)
%     mkdir(outputID);
% end
% savefig(fig,fullfile(outputID,'oslo_TM_warp_compound.fig'));
% exportgraphics(fig,fullfile(outputID,'oslo_TM_warp_compound.png'),'Resolution',180);
% save(fullfile(outputID,'oslo_TM_warp_compound.mat'), ...
%     'IQdataAngles','IQdata1','env1','bmode1','x_axis','z1_axis','aInd','angles', ...
%     'c1','fc','fs','virtualSources','referenceDistances','initialTimes', ...
%     'txDelayErrors','migrationTimes','totalTime');
% 
% fprintf('%d transmits; image %d x %d; reconstruction + compounding %.3f s\n', ...
%     Na,Nz1,Nx,totalTime);
% fprintf('Results saved in %s\n',outputID);
