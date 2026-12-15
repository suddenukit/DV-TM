%
% Creating B-mode images from simulated multistatic data from 1-D array
% using DAS, conventional multistatic RDA and COG RDA.
%

% set paths
clear all
addpath(genpath('../'))

VISUAL = 1;

%%
%%%%%%%%%%%%%%%%%%%%%
% GENERATE THE DATA %
%%%%%%%%%%%%%%%%%%%%%

run genFieldIIData

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% VISUALIZE THE COORDINATE TRANSOFRM %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if VISUAL
N_tx = size(txAptPos,1);
N_rx = size(rxAptPos,1);

% for full multistatic acquisition
figure;
for rx_id=1:size(rxAptPos,1)

    m_array = (repmat(rxAptPos(rx_id,:),N_tx,1) + txAptPos) / 2;
    h_array = (repmat(rxAptPos(rx_id,:),N_tx,1) - txAptPos) / 2;
    
    plot(m_array(:,1)*1e3,h_array(:,1)*1e3,'o b','MarkerSize', 1)
    hold on
end

grid on; axis image
xlabel('m (mm)')
ylabel('h (mm)')
set(gca,'FontSize',14)
set(gca,'LineWidth',2)
xticks([-5 0 5]);
yticks([-5 0 5]);

hold on
plot(m_array(:,1)*1e3,zeros(N_tx,1)*1e3,'-r','LineWidth', 2)
plot(-m_array(:,1)*1e3,zeros(N_tx,1)*1e3,'-r','LineWidth', 2)

figure;
[txPosGrid, rxPosGrid] = meshgrid(txAptPos(:,1), rxAptPos(:,1));

plot(rxPosGrid*1e3,txPosGrid*1e3,'o b','MarkerSize', 1)
grid on; axis image
xlabel('x_{Rx} (mm)')
ylabel('x_{Tx} (mm)')
set(gca,'FontSize',14)
set(gca,'LineWidth',2)

hold on
plot(rxAptPos*1e3,txAptPos*1e3,'-r','Linewidth', 2)
set(gca,'YDir','reverse')

end

%%
%%%%%%%%
% DAS %%
%%%%%%%%
ax_span = time*c/2;
foc_spacing = ax_span(2) - ax_span(1);
range_start = ax_span(1);
range_end = ax_span(end);
range_axes = range_start:foc_spacing:range_end;
num_foci = length(range_axes);

x_size = 20e-3;
nlines_x = 256;
rx_x = (linspace(0,1,nlines_x)-0.5)*x_size;
dc_rx = 0;
dc_tx = 0;

beams_multi = zeros(num_foci,nlines_x);

fprintf('\nBeamforming %d x %d image\n', num_foci, nlines_x);
fprintf('DAS ...\n');
timer_das = tic;
for ii=1:nlines_x

    beam_origin = [rx_x(ii) 0 0];
    beam_direction = [0 0 1];
    foc_pts = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);

    % multistatic
    foc_data = focus_fs(time', full_sch_data, foc_pts, rxAptPos, txAptPos, dc_rx, dc_tx, c);
    beams_multi(:,ii) = double(squeeze(sum(sum(foc_data,3),2)));
    
    if mod(ii,32)==0 || ii==nlines_x
        fprintf('  focused %3d/%d lines\n', ii, nlines_x);
    end

end
runtime_das = toc(timer_das);
fprintf('DAS done in %.2f s\n', runtime_das);

%%
%%%%%%%%
% RDA %%
%%%%%%%%
pitch = abs(diff(rxAptPos(1:2,1)));

fprintf('Multistatic RDA ...\n');
timer_rda = tic;
[foc_rda_multi, ~, x_rda] = rda_multi(time, full_sch_data, fs, f0, width, pitch, pitch, c); % multistatic
runtime_rda = toc(timer_rda);
fprintf('Multistatic RDA done in %.2f s\n', runtime_rda);

fprintf('COG RDA ...\n');
timer_cog = tic;
[foc_rda_cog, ~, m] = rda_multi_cog(time, full_sch_data, fs, f0, width, rxAptPos, txAptPos, c);
runtime_cog = toc(timer_cog);
fprintf('COG RDA done in %.2f s\n', runtime_cog);

% summary
fprintf('\n----------- Beamforming times -----------\n');
fprintf('  %-18s %8.2f s\n', 'DAS', runtime_das);
fprintf('  %-18s %8.2f s\n', 'Multistatic RDA', runtime_rda);
fprintf('  %-18s %8.2f s\n', 'COG RDA', runtime_cog);
fprintf('-----------------------------------------\n');

axspan_rda = time*c/2;

%%
%%%%%%%%%%%%%%%%%%
% B-mode images %%
%%%%%%%%%%%%%%%%%%
env_rda_multi = abs(hilbert(foc_rda_multi));
env_rda_multi = env_rda_multi/max(env_rda_multi(:));

env_rda_cog = abs(foc_rda_cog);
env_rda_cog = env_rda_cog/max(env_rda_cog(:));

env_das_multi = abs(hilbert(beams_multi));
env_das_multi = env_das_multi/max(env_das_multi(:));

% Figure
clims = [-50 0];
figure('PaperPositionMode', 'auto');
s1 = subplot(1,3,1);
imagesc(rx_x, range_axes, db(env_das_multi));
axis image; axis off;
colormap(gray); clim(clims)
title('DAS')
set(gca,'FontSize',10)

hold on
line([3,8]*1e-3,[41,41]*1e-3, 'LineWidth',1.5,'Color', [0.9 0.9 0.9]) % scalebar

s2 = subplot(1,3,2);
imagesc(x_rda, axspan_rda, db(env_rda_multi));
axis image; axis off;
xlim([x_rda(1) x_rda(end)])
colormap(gray); clim(clims)
title(['RDA 2D FFT '])
set(gca,'FontSize',10)

s3 = subplot(1,3,3);
imagesc(m, axspan_rda, db(env_rda_cog));
axis image; axis off;
xlim([x_rda(1) x_rda(end)])
colormap(gray); clim(clims)
title(['COG RDA'])
set(gca,'FontSize',10)
