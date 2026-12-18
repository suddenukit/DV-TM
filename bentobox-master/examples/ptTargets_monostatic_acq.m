%
% Creating B-mode images from simulated monostatic data using RDA, CSA, and
% DAS.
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

beams_mono = zeros(num_foci,nlines_x);

% tic
for ii=1:nlines_x

    beam_origin = [rx_x(ii) 0 0];
    beam_direction = [0 0 1];
    foc_pts = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);

    foc_tmp = zeros(num_foci,N_elements);
    for idnum = 1:N_elements        
        foc_tmp(:,idnum) = focus_data(time',sch_data_mono(:,idnum),foc_pts,rxAptPos(idnum,:),txAptPos(idnum,:),dc_rx, c); %#ok<*PFBNS>
    end
    beams_mono(:,ii) = squeeze(sum(foc_tmp,2)); % sum across the channels
    
    % clear foc_tmp
    display(['Focused line # ' num2str(ii)])

end
% toc

%%
% RDA

pitch = abs(diff(rxAptPos(1:2,1)));

% tic
[foc_rda_mono, t, x_rda] = rda_mono(time, sch_data_mono, fs, f0, width, pitch, c);
% toc

axspan_rda = t*c/2;

%%
% CSA

pitch = abs(diff(rxAptPos(1:2,1)));

% tic
[foc_csa_mono, axspan_csa, x_csa] = csa_mono(time, sch_data_mono, fs, f0, pitch, 'La', width, 'c', c);
% toc

%%
%%%%%%%%%%%%%%%%%%
% B-mode images %%
%%%%%%%%%%%%%%%%%%
env_rda_mono = abs(hilbert(foc_rda_mono));
env_rda_mono = env_rda_mono/max(env_rda_mono(:));

env_csa_mono = abs(foc_csa_mono);
env_csa_mono = env_csa_mono/max(env_csa_mono(:));

env_das_mono = abs(hilbert(beams_mono));
env_das_mono = env_das_mono/max(env_das_mono(:));

% upsample the final images
% DAS
ncols = size(env_das_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_das_interp_mono = (interp1(original_spacing,env_das_mono',upsampled_spacing))';
x_us_das = (interp1(original_spacing,rx_x',upsampled_spacing))';

% RDA
ncols = size(env_rda_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_rda_interp_mono = (interp1(original_spacing,env_rda_mono',upsampled_spacing))';
x_us_rda = (interp1(original_spacing,x_rda',upsampled_spacing))';

% CSA
ncols = size(env_csa_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_csa_interp_mono = (interp1(original_spacing,env_csa_mono',upsampled_spacing))';
x_us_csa = (interp1(original_spacing,x_csa',upsampled_spacing))';

% Figure
clim = [-50 0];
figure('PaperPositionMode', 'auto');
s1 = subplot(1,3,1);
imagesc(x_us_das, range_axes, db(env_das_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('DAS mono')
set(gca,'FontSize',10)

hold on
line([3,8]*1e-3,[41,41]*1e-3, 'LineWidth',1.5,'Color', [0.9 0.9 0.9]) % scalebar

s2 = subplot(1,3,2);
imagesc(x_us_rda, axspan_rda, db(env_rda_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('RDA mono')
set(gca,'FontSize',10)

s3 = subplot(1,3,3);
imagesc(x_us_csa, axspan_csa, db(env_csa_interp_mono));
axis image; axis off;
colormap(gray); caxis(clim)
title('CSA mono')
set(gca,'FontSize',10)
