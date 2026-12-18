%
% Creating B-mode images from simulated multistatic data using RDA, CSA,
% F-k migration, and DAS. Compares multistatic and monostatic image quality.
%

% set paths
clear all
addpath(genpath('../'))

%%
%%%%%%%%%%%%%%%%%%%%%
% GENERATE THE DATA %
%%%%%%%%%%%%%%%%%%%%%

run genFieldIIData

%%
% DAS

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

beams_mono = zeros(num_foci,nlines_x);
beams_multi = zeros(num_foci,nlines_x);

% tic
for ii=1:nlines_x

    beam_origin = [rx_x(ii) 0 0];
    beam_direction = [0 0 1];
    foc_pts = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);

    % multistatic
    foc_data = focus_fs(time', full_sch_data, foc_pts, rxAptPos, txAptPos, dc_rx, dc_tx, c);
    beams_multi(:,ii) = double(squeeze(sum(sum(foc_data,3),2)));

    % monostatic
    foc_tmp = zeros(num_foci,N_elements);
    for idnum = 1:N_elements        
        foc_tmp(:,idnum) = focus_data(time',sch_data_mono(:,idnum),foc_pts,rxAptPos(idnum,:),txAptPos(idnum,:),dc_rx, c); %#ok<*PFBNS>
    end
    beams_mono(:,ii) = squeeze(sum(foc_tmp,2));
    
    % clear foc_data
    display(['Focused line # ' num2str(ii)])

end
% toc

%%
% F-k migration

start_time_stolt = start_times - tshift;
f_params.fs = fs;
f_params.f0 = f0;

% tic
[foc_data_fk, t, x_fk]= fk_multi(full_sch_data, f_params, rxAptPos, start_time_stolt, c);
% toc

ax_fk = t*c/2;

%%
% RDA

pitch = abs(diff(rxAptPos(1:2,1)));

% tic
[foc_rda_mono, t, x_rda] = rda_mono(time, sch_data_mono, fs, f0, width, pitch, c); % monostatic
% toc

% tic
[foc_rda_multi, ~, ~] = rda_multi(time, full_sch_data, fs, f0, width, pitch, pitch, c); % multistatic
% toc

axspan_rda = t*c/2;

%%
% CSA

pitch = abs(diff(rxAptPos(1:2,1)));

% tic
[foc_csa_mono, axspan_csa, x_csa] = csa_mono(time, sch_data_mono, fs, f0, pitch, 'La', width, 'c', c); % monostatic
% toc

% tic
[foc_csa_multi, ~, ~] = csa_multi(time, full_sch_data, fs, f0, pitch, 'dy', pitch, 'La', width, 'c', c); % multistatic
% toc

%%
%%%%%%%%%%%%%%%%%%
% B-mode images %%
%%%%%%%%%%%%%%%%%%
env_rda_mono = abs(hilbert(foc_rda_mono));
env_rda_mono = env_rda_mono/max(env_rda_mono(:));

env_rda_multi = abs(hilbert(foc_rda_multi));
env_rda_multi = env_rda_multi/max(env_rda_multi(:));

env_das_multi = abs(hilbert(beams_multi));
env_das_multi = env_das_multi/max(env_das_multi(:));

env_das_mono = abs(hilbert(beams_mono));
env_das_mono = env_das_mono/max(env_das_mono(:));

env_fk = abs(foc_data_fk);
env_fk = env_fk/max(env_fk(:));

env_csa_mono = abs(foc_csa_mono);
env_csa_mono = env_csa_mono/max(env_csa_mono(:));

env_csa_multi = abs(foc_csa_multi);
env_csa_multi = env_csa_multi/max(env_csa_multi(:));

% upsample the final images
% DAS
ncols = size(env_das_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_das_interp_mono = (interp1(original_spacing,env_das_mono',upsampled_spacing))';
env_das_interp_multi = (interp1(original_spacing,env_das_multi',upsampled_spacing))';
x_us_das = (interp1(original_spacing,rx_x',upsampled_spacing))';

% RDA
ncols = size(env_rda_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_rda_interp_mono = (interp1(original_spacing,env_rda_mono',upsampled_spacing))';
env_rda_interp_multi = (interp1(original_spacing,env_rda_multi',upsampled_spacing))';
x_us_rda = (interp1(original_spacing,x_rda',upsampled_spacing))';

% CSA
ncols = size(env_csa_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_csa_interp_mono = (interp1(original_spacing,env_csa_mono',upsampled_spacing))';
env_csa_interp_multi = (interp1(original_spacing,env_csa_multi',upsampled_spacing))';
x_us_csa = (interp1(original_spacing,x_csa',upsampled_spacing))';

% F-k
ncols = size(env_fk,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_fk_interp = (interp1(original_spacing,env_fk',upsampled_spacing))';
x_us_fk = (interp1(original_spacing,x_fk',upsampled_spacing))';

% Figure
clim = [-50 0];
figure('PaperPositionMode', 'auto');
s1 = subplot(2,4,1);
imagesc(x_us_das, range_axes, db(env_das_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('DAS mono')
set(gca,'FontSize',10)

hold on
line([3,8]*1e-3,[41,41]*1e-3, 'LineWidth',1.5,'Color', [0.9 0.9 0.9]) % scalebar

s2 = subplot(2,4,2);
imagesc(x_us_rda, axspan_rda, db(env_rda_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('RDA mono')
set(gca,'FontSize',10)

s3 = subplot(2,4,3);
imagesc(x_us_csa, axspan_csa, db(env_csa_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('CSA mono')
set(gca,'FontSize',10)

s4 = subplot(2,4,5);
imagesc(x_us_das, range_axes, db(env_das_interp_multi));
axis image; axis off;
colormap(gray); caxis(clim)
title('DAS multi')
set(gca,'FontSize',10)

s5 = subplot(2,4,6);
imagesc(x_us_rda, axspan_rda, db(env_rda_interp_multi));
axis image; axis off;
colormap(gray); caxis(clim)
title('RDA multi')
set(gca,'FontSize',10)

s6 = subplot(2,4,7);
imagesc(x_us_csa, axspan_csa, db(env_csa_interp_multi));
axis image; axis off;
colormap(gray); caxis(clim)
title('CSA multi')
set(gca,'FontSize',10)

s7 = subplot(2,4,8);
imagesc(x_us_fk, ax_fk, db(env_fk));
axis image; axis off;
colormap(gray); caxis(clim)
title('F-k multi')
set(gca,'FontSize',10)
