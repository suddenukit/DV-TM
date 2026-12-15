clear;
clc;

%% Load the zero-angle DW acquisition
rootID = fileparts(mfilename('fullpath'));
S = load(fullfile(rootID,'data','L7_DW_TheGB.mat'));
scan = S.scan;
probe = S.probe;

[~, ia] = min(abs(scan.polar_angles));
RFdata = double(S.RFdata(:,:,ia));   % samples x receive elements
[Nt,Nx] = size(RFdata);

%% Get acquisition parameters and define the homogeneous medium
fs = double(scan.sampling_frequency);
fc = double(scan.center_frequency);
c1 = double(scan.sound_speed);
dt = 1/fs;

elementPos = double(probe.probe_geometry);
x_axis = elementPos(:,1);
theta = double(scan.polar_angles(ia));
azimuth = double(scan.azimuth_angles(ia));
txDelay = double(scan.t0_delays(ia,:)).';
txApod = double(scan.tx_apodizations(ia,:)).';
txOrigin = double(scan.transmit_origins(ia,:));
focusDistance = double(scan.focus_distances(ia));
initialTime = double(scan.initial_times(ia));
t_axis = initialTime + dt*(0:Nt-1).';

assert(abs(theta) < 1e-5 && focusDistance < 0, ...
    'This script expects a zero-angle diverging-wave acquisition.');

%% Define the image grid (same as script_DW_oslo_phantom.m)
zMin = 3e-3;
zMax = 50e-3;
dz1 = c1*dt/2;
z1_axis = (zMin:dz1:zMax).';
Nz1 = numel(z1_axis);
[X,Z] = meshgrid(x_axis,z1_axis);

%% Calculate the DW transmit travel time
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
tTx = qAcq/c1;

%% Beamform using geometric delay-and-sum
% Analytic RF retains the carrier; this is not demodulated baseband IQ.
% Use the same temporal padding as TM before forming the analytic signal.
NtFFT = pow2(nextpow2(Nt+1)+2);
D_t_x = hilbert(RFdata,NtFFT);
D_t_x = D_t_x(1:Nt,:);

% Full receive aperture, equal weights, one transmit: no compounding or warp.
% This is a local TM comparator, not a reproduction of USTB's Hamming/f#=1.7
% reference: https://unioslo.github.io/USTB/generalized_beamformer.html
IQdata1 = complex(zeros(Nz1,Nx));
tic;
for ix = 1:Nx
    receiveDistance = sqrt((X-elementPos(ix,1)).^2 ...
        + elementPos(ix,2)^2 + (Z-elementPos(ix,3)).^2);
    tQuery = tTx + receiveDistance/c1;
    % initialTime is already in t_axis; do not apply another t0 shift.
    IQdata1 = IQdata1 + interp1(t_axis,D_t_x(:,ix),tQuery,'linear',0);
end
beamformingTime = toc;
assert(all(isfinite(IQdata1),'all') && any(abs(IQdata1(:)) > 0), ...
    'DAS returned an invalid or empty image.');

%% Display the normalized envelope and B-mode image
env1 = abs(IQdata1);
env1 = env1/max(env1(:));
bmode1 = 20*log10(max(env1,eps));

fig = figure('Name','Oslo phantom: zero-angle DAS', ...
             'Position',[100,100,1000,650]);
subplot(1,2,1);
imagesc(x_axis*1e3,z1_axis*1e3,env1);
clim([0 0.5]); colormap(gca,'hot'); axis image; colorbar;
xlabel('x (mm)'); ylabel('z (mm)');
title('Normalized Envelope: DAS');

subplot(1,2,2);
imagesc(x_axis*1e3,z1_axis*1e3,bmode1);
clim([-60 0]); colormap(gca,'gray'); axis image; colorbar;
xlabel('x (mm)'); ylabel('z (mm)');
title('B-Mode: DAS (dB)');

%% Save standalone DAS results
outputID = fullfile(rootID,'output','oslo_phantom');
if ~isfolder(outputID)
    mkdir(outputID);
end
savefig(fig,fullfile(outputID,'oslo_DAS_0angle.fig'));
exportgraphics(fig,fullfile(outputID,'oslo_DAS_0angle.png'),'Resolution',180);
save(fullfile(outputID,'oslo_DAS_0angle.mat'), ...
    'IQdata1','env1','bmode1','x_axis','z1_axis','ia','theta', ...
    'c1','fc','fs','virtualSource','referenceDistance','initialTime', ...
    'txDelayError','beamformingTime');

fprintf('TX %d: angle %.6f deg, source [%.4f %.4f %.4f] mm\n', ...
    ia,rad2deg(theta),virtualSource*1e3);
fprintf('Image: %d x %d; DAS: %.3f s\n',Nz1,Nx,beamformingTime);
fprintf('Results saved in %s\n',outputID);
