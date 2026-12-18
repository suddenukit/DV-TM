% Creating B-mode images from simulated multistatic data with a chirp
% (linear frequency-modulated) transmit, using DAS and CSA. Compares
% multistatic and monostatic image quality. 

% Set paths
clear; 
addpath(genpath('../'));

%% 
%%%%%%%%%%%%%%%%%%%%%
% GENERATE THE DATA %
%%%%%%%%%%%%%%%%%%%%%

run genChirpTransmitData

%%
% DAS

ax_span = time * c / 2;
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

% Perform time-domain range compression for DAS
win = chebwin(length(excitation));  % Apply mismatched filter
sch_data_rc = range_compression(sch_data_mono, excitation .* win');
full_sch_data_rc = range_compression(full_sch_data, excitation .* win');

% Beamform
for ii = 1:nlines_x
    beam_origin = [rx_x(ii) 0 0];
    beam_direction = [0 0 1];
    foc_pts = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);
    
    % Multistatic
    foc_data = focus_fs(time', full_sch_data_rc, foc_pts, rxAptPos, txAptPos, dc_rx, dc_tx, c); 
    beams_multi(:,ii) = double(squeeze(sum(sum(foc_data,3),2)));
    
    % Monostatic
    foc_tmp = zeros(num_foci,N_elements);
    for idnum = 1:N_elements
        foc_tmp(:,idnum) = focus_data(time',sch_data_rc(:,idnum),foc_pts,rxAptPos(idnum,:),txAptPos(idnum,:),dc_rx, c);
    end
    beams_mono(:,ii) = squeeze(sum(foc_tmp,2));

    fprintf('Focused line # %d\n', ii);
end

%%
% CSA

pitch = abs(diff(rxAptPos(1:2, 1)));

[foc_csa_mono, axspan_csa, x_csa] = csa_mono_chirp(time, sch_data_mono, fs, f_max, 2*Kr, pitch, 'La', width, 'mmf_win', win, 'lat_upsample', 2, 'ax_zpad', size(sch_data_mono, 1));  % Monostatic

[foc_csa_multi, ~, ~] = csa_multi_chirp(time, full_sch_data, fs, f_max, 2*Kr, pitch, 'dy', pitch, 'La', width, 'mmf_win', win, 'lat_upsample', 2, 'ax_zpad', size(full_sch_data, 1));  % Multistatic


%%
% B-mode images
env_das_multi = abs(hilbert(beams_multi));
env_das_multi = env_das_multi/max(env_das_multi(:));

env_das_mono = abs(hilbert(beams_mono));
env_das_mono = env_das_mono/max(env_das_mono(:));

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

% CSA
ncols = size(env_csa_mono,2);
original_spacing = linspace(0,1,ncols);
upsampled_spacing = linspace(0,1,ncols*4);
env_csa_interp_mono = (interp1(original_spacing,env_csa_mono',upsampled_spacing))';
env_csa_interp_multi = (interp1(original_spacing,env_csa_multi',upsampled_spacing))';
x_us_csa = (interp1(original_spacing,x_csa',upsampled_spacing))';

% Figure
clims = [-50 0];
figure('PaperPositionMode', 'auto');
s1 = subplot(2,2,1);
imagesc(x_us_das, range_axes, db(env_das_interp_mono));
axis image; axis off;
colormap(gray); clim(clims);
title('DAS mono');
set(gca,'FontSize',10);

hold on
line([3,8]*1e-3,[41,41]*1e-3, 'LineWidth',1.5,'Color', [0.9 0.9 0.9]) % scalebar

s2 = subplot(2,2,2);
imagesc(x_us_csa, axspan_csa, db(env_csa_interp_mono));
axis image; axis off;
colormap(gray); clim(clims);
title('CSA mono');
set(gca,'FontSize',10);

s3 = subplot(2,2,3);
imagesc(x_us_das, range_axes, db(env_das_interp_multi));
axis image; axis off;
colormap(gray); clim(clims);
title('DAS multi');
set(gca,'FontSize',10);

s4 = subplot(2,2,4);
imagesc(x_us_csa, axspan_csa, db(env_csa_interp_multi));
axis image; axis off;
colormap(gray); clim(clims);
title('CSA multi');
set(gca,'FontSize',10);

