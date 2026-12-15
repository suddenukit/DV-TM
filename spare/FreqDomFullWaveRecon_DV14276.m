clear
clc

% Minimal adapter for Rehman Ali's FreqDomFullWaveRecon.m.
% The frequency-domain propagation and imaging code below is intentionally
% kept close to the downloaded example. Only the dataset-loading section and
% the transmit-delay source are changed for this Verasonics pipe dataset.

addpath(genpath(fullfile(pwd, ...
    'FourierDomainBeamformer-main', 'FourierDomainBeamformer-main')));

%% Load DV14276 data and convert it to the variables used by Ali's example

dataFile = fullfile('data', 'DV14276-C_256_2V_PRF_600_5sec.mat');
load(dataFile, 'P', 'Trans', 'TX', 'Receive', 'RcvData');

frameNum = 191;     % Valid pipe segment in the existing DV scripts.
tx_evts = 1:3;        % Zero-angle transmit. Change to 1:3 to compound all DWs.

cbfm = P.SOS;       % sound speed in water [m/s]
fTx = Trans.frequency * 1e6;
fBW = diff(Trans.Bandwidth) * 1e6;

nt = Receive(1).endSample - Receive(1).startSample + 1;
fs = Receive(1).decimSampleRate * 1e6;
t = (0:nt-1).' / fs;

rxAptPos = [Trans.ElementPos(:, 1) * 1e-3, ...
    zeros(Trans.numelements, 1)];
txAptPos = rxAptPos;

no_elements = size(rxAptPos, 1);
apod = zeros(numel(tx_evts), no_elements);
delay = zeros(numel(tx_evts), no_elements);
rxdata_h = zeros(nt, no_elements, numel(tx_evts), 'single');

for tx_idx = 1:numel(tx_evts)
    tx = tx_evts(tx_idx);
    rowRange = Receive(tx).startSample:Receive(tx).endSample;
    rxdata_h(:, :, tx_idx) = single( ...
        RcvData{1}(rowRange, Trans.Connector, frameNum));

    apod(tx_idx, :) = TX(tx).Apod(:).';
    % Verasonics TX.Delay is stored in cycles of the transmit frequency.
    delay(tx_idx, :) = TX(tx).Delay(:).' / fTx;
end
clear RcvData

%% Load File and Set Imaging Grid

dov = 25e-3; % Max Depth [m]
upsamp_x = 2; % Upsampling in x (assuming dx = pitch)
upsamp_z = 2; % Upsampling in z (assuming dz = pitch)
Nx0 = no_elements;
xlims = 1e-3 * [min(Trans.ElementPos(:, 1)), max(Trans.ElementPos(:, 1))];
zlims = [0, dov];

%% Aperture Definition

lambda = cbfm / fTx; % wavelength [m]
pitch = mean(diff(rxAptPos(:, 1))); % element spacing [m]
xpos = (-(no_elements-1)/2:(no_elements-1)/2) * pitch; % element position [m]

%% Simulation Space

x = (-(upsamp_x*Nx0-1)/2:(upsamp_x*Nx0-1)/2) * (pitch/upsamp_x); % m
Nu1 = round(dov / ((lambda/2)/upsamp_z));
z = ((0:Nu1-1)) * (lambda/2) / upsamp_z; % m

%% Image Reconstruction Parameters and Anti-Aliasing Window

dBrange = [-50, 0]; reg = 1e-3; ord = 50;
xmax = (max(abs(xpos)) + max(abs(x))) / 2; % m
aawin = 1 ./ sqrt(1 + (x/xmax).^ord);

%% Transmit Impulse Response in Frequency Domain

f = (fs/2) * (-1:2/nt:1-2/nt); % [Hz]
P_Tx = @(f) 1.0 * ((f >= fTx-fBW/2) & (f <= fTx+fBW/2));
P_Tx_f = P_Tx(f);

%% Only Keep Positive Frequencies within Passband

passband_f_idx = find((P_Tx_f > reg) & (f > 0));
f = f(passband_f_idx); P_Tx_f = P_Tx_f(passband_f_idx);
P_Tx_f = ones(size(P_Tx_f)); % Assume Flat Passband

%% Get Receive Channel Data in the Frequency Domain

P_Rx_f = fftshift(fft(rxdata_h, nt, 1), 1);
P_Rx_f = P_Rx_f(passband_f_idx, :, :); clearvars rxdata_h;
[~, F, ~] = meshgrid(1:size(P_Rx_f, 2), f, 1:size(P_Rx_f, 3));
P_Rx_f = P_Rx_f .* exp(-1i * 2*pi * F * t(1));
rxdata_f = interp1(xpos, permute(P_Rx_f, [2, 1, 3]), x, 'nearest', 0);

%% Pulsed-Wave Frequency Response on Transmit

txdata_f = zeros(numel(x), numel(f), numel(tx_evts));
for tx_idx = 1:numel(tx_evts)
    apod_x = interp1(xpos, apod(tx_idx, :), x, 'nearest', 0);
    delayIdeal = interp1(xpos, delay(tx_idx, :), x, 'nearest', 0);
    txdata_f(:, :, tx_idx) = ...
        (apod_x' * P_Tx_f) .* exp(-1i * 2*pi * delayIdeal' * f);
end

%% Define Triangle-Inequality Coherence Factor (CF)

TICF = @(signals) (abs(sum(signals, 3)) ./ (sum(abs(signals), 3)));

%% Create Image and Gain Compensation Maps

img = zeros(numel(z), numel(x));
img_ticf = zeros(numel(z), numel(x));
img(1, :) = sum(sum(txdata_f .* conj(rxdata_f), 2), 3);
img_ticf(1, :) = TICF(sum(txdata_f .* conj(rxdata_f), 2));

%% Propagate Ultrasound Signals in Depth

rxdata_f_nxt = zeros(size(rxdata_f));
txdata_f_nxt = zeros(size(txdata_f));
for z_idx = 1:numel(z)-1
    [rxdata_f_nxt, txdata_f_nxt] = ...
        propagate(x, z(z_idx), z(z_idx+1), cbfm, f, rxdata_f, txdata_f, aawin);

    img(z_idx+1, :) = sum(sum(txdata_f_nxt .* conj(rxdata_f_nxt), 2), 3);
    img_ticf(z_idx+1, :) = TICF(sum(txdata_f_nxt .* conj(rxdata_f_nxt), 2));

    rxdata_f = rxdata_f_nxt; txdata_f = txdata_f_nxt;
    if mod(z_idx, max(1, floor(numel(z)/10))) == 0
        disp(['z = ', num2str(z(z_idx)), ' m / ', num2str(dov), ' m']);
    end
end

%% Reconstruct and Plot Ultrasound Image

env = abs(img);
env = env / max(env(:));
bmode = 20 * log10(env + eps);

figure('Color', 'w', 'Position', [100, 100, 1100, 760]);
tiledlayout(2, 1, 'TileSpacing', 'compact');

nexttile;
imagesc(1000*x, 1000*z, bmode, dBrange);
xlabel('Lateral [mm]'); ylabel('Axial [mm]');
title(sprintf('FreqDomFullWaveRecon DV14276, frame %d, TX [%s]', ...
    frameNum, num2str(tx_evts)));
zoom on; axis equal; axis xy; axis image;
colormap gray; colorbar(); set(gca, 'YDir', 'reverse');
xlim(1000*xlims); ylim(1000*zlims);

nexttile;
imagesc(1000*x, 1000*z, img_ticf, [0, 1]);
xlabel('Lateral [mm]'); ylabel('Axial [mm]');
title('Triangle-Inequality Coherence Factor (TICF)');
zoom on; axis equal; axis xy; axis image;
colormap gray; colorbar(); set(gca, 'YDir', 'reverse');
xlim(1000*xlims); ylim(1000*zlims);

result = struct();
result.img = img;
result.bmode = bmode;
result.img_ticf = img_ticf;
result.x = x;
result.z = z;
result.f = f;
result.frameNum = frameNum;
result.tx_evts = tx_evts;
result.dataFile = dataFile;

save('FreqDomFullWaveRecon_DV14276_result.mat', 'result', '-v7.3');
exportgraphics(gcf, 'FreqDomFullWaveRecon_DV14276_result.png', ...
    'Resolution', 160);
