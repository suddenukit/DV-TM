clear
clc

% DV14276 zero-angle adapter for Ali's split-step shot-gather migration.
% It follows Ali_DistributedAberrationCorrection/FreqDomShotGatherMig.m
% with only the data-loading and sound-speed-map construction changed.

addpath(genpath(fullfile(pwd, 'Ali_DistributedAberrationCorrection')));

%% Load DV channel data

dataFile = fullfile('data', 'DV14276-C_256_2V_PRF_600_5sec.mat');
load(dataFile, 'P', 'Trans', 'TX', 'Receive', 'RcvData');

frameNum = 191;
tx_evts = 2;                 % zero-angle only
c1 = 1470;
c2L = 5700;
zErr = 2.04e-3;
xErr = -0.23e-3;
pipeIR = 193.675e-3;
pipeOR = 203.200e-3;
standoff = P.standoff * 1e-3;
layer2 = pipeOR - pipeIR;
dov = standoff + 1.5 * layer2;

%% Convert DV variables to Ali FreqDomShotGatherMig variable layout

nt = Receive(1).endSample - Receive(1).startSample + 1;
fs = Receive(1).decimSampleRate * 1e6;
time = (0:nt-1).' / fs;
fTx = Trans.frequency * 1e6;

rxAptPos = [Trans.ElementPos(:, 1) * 1e-3, ...
    zeros(Trans.numelements, 1)];
xpos = rxAptPos(:, 1);
pitch = mean(diff(xpos));
no_elements = numel(xpos);

rxdata_h = zeros(nt, no_elements, numel(tx_evts), 'single');
apod = zeros(numel(tx_evts), no_elements);
delay = zeros(numel(tx_evts), no_elements);
for tx_idx = 1:numel(tx_evts)
    tx = tx_evts(tx_idx);
    rowRange = Receive(tx).startSample:Receive(tx).endSample;
    rf = single(RcvData{1}(rowRange, Trans.Connector, frameNum));
    rxdata_h(:, :, tx_idx) = single(hilbert(double(rf)));
    apod(tx_idx, :) = TX(tx).Apod(:).';
    delay(tx_idx, :) = TX(tx).Delay(:).' / fTx;
end
clear RcvData

%% Set imaging grid and SoS map

upsamp_x = 2;
upsamp_z = 2;
Nx0 = no_elements;

x = (-(upsamp_x*Nx0-1)/2:(upsamp_x*Nx0-1)/2) * (pitch/upsamp_x);
Nu1 = round(dov / (pitch/upsamp_z));
z = ((0:Nu1-1)).' * pitch / upsamp_z;

sosParams = struct('pipeIR', pipeIR, 'standoff', standoff, ...
    'zErr', zErr, 'xErr', xErr, 'c1', c1, 'c2L', c2L);
[c_x_z, frontDist] = pipe_sos_map_from_wall(x, z, sosParams);

%% Image reconstruction parameters

dBrange = [-50, 0];
ord = 50;
xmax = (max(abs(xpos)) + max(abs(x))) / 2;
aawin = 1 ./ sqrt(1 + (x/xmax).^ord);

%% Time and frequency axes

f = (fs/2) * (-1:2/nt:1-2/nt); % Hz

%% Get receive channel data in the frequency domain

P_Rx_f = fftshift(fft(rxdata_h, nt, 1), 1);
[~, F, ~] = meshgrid(1:size(rxdata_h, 2), f, 1:size(rxdata_h, 3));
P_Rx_f = P_Rx_f .* exp(-1i * 2 * pi * F * time(1));
rxdata_f = interp1(xpos, permute(P_Rx_f, [2, 1, 3]), x, 'nearest', 0);
clear P_Rx_f rxdata_h

%% Keep positive frequencies within the DV transducer passband

passband_f_idx = find((f > Trans.Bandwidth(1)*1e6) ...
    & (f < Trans.Bandwidth(2)*1e6));

% Keep runtime manageable. Set maxFrequencyBins = [] to use the full band.
maxFrequencyBins = [];
if ~isempty(maxFrequencyBins) && numel(passband_f_idx) > maxFrequencyBins
    passband_f_idx = passband_f_idx(round(linspace( ...
        1, numel(passband_f_idx), maxFrequencyBins)));
end

rxdata_f = rxdata_f(:, passband_f_idx, :);
P_Tx_f = ones(size(f));
f = f(passband_f_idx);
P_Tx_f = P_Tx_f(passband_f_idx);

%% Pulsed-wave frequency response on transmit

txdata_f = zeros(numel(x), numel(f), numel(tx_evts));
for k = 1:numel(tx_evts)
    apod_x = interp1(xpos, apod(k, :), x, 'nearest', 0);
    delayIdeal = interp1(xpos, delay(k, :), x, 'nearest', 0);
    txdata_f(:, :, k) = ...
        (apod_x' * P_Tx_f) .* exp(-1i * 2 * pi * delayIdeal' * f);
end

%% Reconstruct using Ali split-step shot-gather migration

fprintf('Running split-step shot-gather migration: %d z samples, %d x samples, %d frequencies\n', ...
    numel(z), numel(x), numel(f));
img = shot_gather_mig_splitstep_quiet(x, z, c_x_z, f, rxdata_f, txdata_f, aawin);

%% Generate time-gain compensation from center frequency

f_ctr_idx = round(numel(f) / 2);
tx_map = zeros(numel(z), numel(x));
for elmt = 1:numel(tx_evts)
    tx_singleFreq_x_z = angular_spectrum(x, z, c_x_z, ...
        f(f_ctr_idx), txdata_f(:, f_ctr_idx, elmt), aawin);
    tx_map = tx_map + tx_singleFreq_x_z .* conj(tx_singleFreq_x_z);
end

reg = 1e-2;
img_recon = img ./ (tx_map + reg * max(tx_map(:)));

%% Plot

env = abs(img_recon);
env = env / max(env(:));
bmode = 20 * log10(env + eps);

figure('Color', 'w', 'Position', [100, 100, 1150, 780]);
tiledlayout(2, 1, 'TileSpacing', 'compact');

nexttile;
imagesc(1000*x, 1000*z, bmode, dBrange);
hold on;
plot(1000*x, 1000*frontDist, 'r--', 'LineWidth', 1.0);
hold off;
xlabel('x [mm]');
ylabel('z [mm]');
title(sprintf('DV14276 Split-Step Migration, frame %d, TX %d', ...
    frameNum, tx_evts));
axis image;
colormap gray;
colorbar;
set(gca, 'YDir', 'reverse');

nexttile;
imagesc(1000*x, 1000*z, c_x_z);
hold on;
plot(1000*x, 1000*frontDist, 'w--', 'LineWidth', 1.0);
hold off;
xlabel('x [mm]');
ylabel('z [mm]');
title(sprintf('SoS map: c1 = %.0f m/s, c2L = %.0f m/s', c1, c2L));
axis image;
colormap(gca, turbo);
colorbar;
set(gca, 'YDir', 'reverse');

result = struct();
result.img = img;
result.img_recon = img_recon;
result.bmode = bmode;
result.tx_map = tx_map;
result.c_x_z = c_x_z;
result.frontDist = frontDist;
result.x = x;
result.z = z;
result.f = f;
result.frameNum = frameNum;
result.tx_evts = tx_evts;
result.sosParams = sosParams;
result.dataFile = dataFile;

save('FreqDomShotGatherMig_DV14276_splitstep_result.mat', ...
    'result', '-v7.3');
exportgraphics(gcf, 'FreqDomShotGatherMig_DV14276_splitstep_result.png', ...
    'Resolution', 160);
