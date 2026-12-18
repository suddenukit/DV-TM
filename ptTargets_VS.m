%
% RTB processing of FIELD II simulated data
% data is IQ demodulated
%
% written by Marko Jakovljevic
% on 12/20/2025
%

clear all
root = fileparts(mfilename('fullpath'));
bento = fullfile(root,'bentobox-master');
addpath(root,fullfile(bento,'field_ii_win64'), ...
    fullfile(bento,'algorithms','VS_BF'), ...
    genpath(fullfile(bento,'focusfun_public')));

field_init (-1)
VISUAL = 0;

%%
%%%%%%%%%%%%%%%%%%%%%
% GENERATE THE DATA %
%%%%%%%%%%%%%%%%%%%%%

% set parameters
f0 = 5e6;
fs = 20e6;
c = 1540;
lambda = c/f0;
kerf = 0.035e-3;
width = c/f0/2 - kerf; % lambda pitch
element_height = 6/1000;
N_elements_Tx = 128;
N_elements_Rx = 128;
n_sub_x = 5;
n_sub_y = 5;
fbwd = 0.6;
set_field('c',c);
set_field('fs',fs);

ap_size = N_elements_Rx*(kerf+width);
pitch = kerf + width;

% Tx and Rx apertures of the same size
transmit_aperture = xdc_linear_array (N_elements_Tx, width, element_height, kerf, n_sub_x, n_sub_y, [0 0 1000]);
receive_aperture = xdc_linear_array (N_elements_Rx, width, element_height, kerf, n_sub_x, n_sub_y,[0 0 1000]);

% Tx and Rx element positions
tx_apt_data = xdc_get(transmit_aperture,'rect');
txAptPos = tx_apt_data(24:26,1:(n_sub_x*n_sub_y):end);
txAptPos = txAptPos';

rx_apt_data = xdc_get(receive_aperture,'rect');
rxAptPos = rx_apt_data(24:26,1:(n_sub_x*n_sub_y):end);
rxAptPos = rxAptPos';

% define impulse response
impulse_response = makeImpulseResponse(fbwd,f0,fs);
xdc_impulse (transmit_aperture, impulse_response); % define impusle response of the emit aperture
xdc_impulse (receive_aperture, impulse_response); % define impusle response of the receive aperture

excitation = sin(2*pi*f0*(0:1/fs:2/f0));
xdc_excitation(transmit_aperture, excitation);

% time_shift
tshift = (size(conv(impulse_response,conv(impulse_response, ...
       excitation)),2)/2)/fs;

% create point scatterers
z_points = [10 20 30 30 40 50 60 70 80 90 100]*1e-3;
x_points = [0 0 9 -9 -5 5 0 0 5 -9 0]*1e-3;
y_points = zeros(size(z_points));

points = [x_points' y_points' z_points'];
amplitudes = ones(size(points,1),1);

% FOV
% shift the beam/aperture by one element at time
nlines_x = 128;
tx_x = (0:nlines_x-1) * diff(rxAptPos(1:2,1));
tx_x = tx_x - mean(tx_x);

Tx_focus = [0 0 3e-2]; % focused Tx beam
%Tx_focus = [0 0 -4e-2]; % diverging wave

tx_times = calc_times(Tx_focus,txAptPos,0,c);
if Tx_focus(3) < mean(txAptPos(:,3)) % Tx focus above the array
    delays = tx_times - max(tx_times);
elseif Tx_focus(3) > mean(txAptPos(:,3)) % Tx focus below the array
    delays = -(tx_times - min(tx_times));
end
xdc_times_focus(transmit_aperture, 0, delays);

delays = xdc_get(transmit_aperture, 'focus');
figure; plot(txAptPos(:,1)*1e3,delays(2:end)*1e9); axis tight; grid on
xlabel('Tx ele position (mm)'); ylabel('delay (ns)')

% initialize variables
max_depth = 110e-3;
max_time = 2*max_depth/c;
time_q = [0:round(max_time*fs)-1]*1/fs; %  + start_times - tshift; % time vector for the edge position

N_elements_large = N_elements_Rx+(nlines_x-1);

sch_data = zeros(length(time_q),N_elements_Rx,nlines_x); % include only active aperture
sch_data_large = zeros(length(time_q),N_elements_large,nlines_x); % include full aperture

for ii=1:nlines_x

    disp(['Simulated line #' num2str(ii)])
    
    % shift the targets
    offset = [-tx_x(ii) 0 0];
    points_tmp = points + repmat(offset,size(points,1),1);
    [scat, start_time_tmp] = calc_scat_multi(transmit_aperture, receive_aperture, points_tmp, amplitudes);    
    
    time = [0:size(scat,1)-1]*1/fs + start_time_tmp - tshift; % time vector
    
    scat_q = interp1(time,scat,time_q,'pchip',0);
    
    sch_data(:,:,ii) = scat_q;
    
    ele_idc = (1:N_elements_Rx) + (ii-1) ;
    sch_data_large(:,ele_idc,ii) = scat_q;
end

%%
%%%%%%%%%%%%
% IQ demod %
%%%%%%%%%%%%
[i_data, q_data] = iq_demod(sch_data, f0, fs);
sch_data_iq = i_data + 1i*q_data;

[i_data, q_data] = iq_demod(reshape(sch_data_large,size(sch_data_large,1),[]), f0, fs);
sch_data_large_iq = i_data + 1i*q_data;
sch_data_large_iq = reshape(sch_data_large_iq,size(sch_data_large_iq,1),N_elements_large,[]);

% downsample
ds_factor = 2;
sch_data_iq = sch_data_iq(1:ds_factor:end,:,:);
sch_data_large_iq = sch_data_large_iq(1:ds_factor:end,:,:);
time_iq = time_q(1:ds_factor:end);
fs_iq = 1/diff(time_iq(1:2));

% beamform using full aperture
ele_pos_x = (0:N_elements_large-1)' * diff(rxAptPos(1:2,1));
rxAptPos_large = [ele_pos_x, zeros(N_elements_large,2)];
rxAptPos_large = rxAptPos_large - repmat(mean(rxAptPos_large,1),N_elements_large,1);

%%
%%%%%%%%%%%%%%%%%%
% DAS Dynamic Rx %
%%%%%%%%%%%%%%%%%%

% DAS for Rx beams
ax_span = time_q*c/2;
foc_spacing = ax_span(2) - ax_span(1);
range_start = ax_span(1);
range_end = ax_span(end);
range_axes = range_start:foc_spacing:range_end;
num_foci = length(range_axes);

% pre-compute apodization
fNum = 1.5;
beam_origin = [0 0 0];
beam_direction = [0 0 1];
foci_rx = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);
apod_matrix = apod_data(rxAptPos,foci_rx,fNum);

alpha = 1; % empirically set the width
for iz=1:num_foci
    ele_on = apod_matrix(iz,:) == 1 ;
    L = sum(ele_on);
    w = gausswin(L,alpha);
    apod_matrix(iz,ele_on) = apod_matrix(iz,ele_on) .* w';
end

sch_data = sch_data .* repmat(time_q'*c,1,N_elements_Rx,nlines_x);

% beamform using active aperture only
beams = zeros(num_foci,nlines_x);
tic
for ii=1:nlines_x

    beam_origin = [mean(rxAptPos(:,1)) 0 0];
    beam_direction = [0 0 1];
    foci_rx = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);

    dc = 0;
    tx_center = beam_origin;
    foc_data = focus_data(time_q, sch_data(:,:,ii), foci_rx, rxAptPos, tx_center, dc, c);

    foc_data = foc_data .* apod_matrix;
    
    beams(:,ii) = sum(foc_data,2);

end
toc

env = abs(hilbert(beams));
env = env/max(env(:));

%%
%%%%%%%%%%%
% RDA RTB %
%%%%%%%%%%%
La = lambda*abs(Tx_focus(3))/ap_size; % estimate VS width
dx = diff(rxAptPos(1:2,1));

tx_center = [tx_x' zeros(nlines_x,2)];
foci_tx = [tx_x' zeros(nlines_x,1) Tx_focus(3) * ones(nlines_x,1)];
tic
[foc_data_rda, depth_rda, x_rda] = rda_vs_iq(time_iq, sch_data_large_iq, f0, La, dx, tx_center, foci_tx, c);
toc

%% TM + virtual-source warp (same acquisitions and output coordinates as RDA)
assert(max(abs(rxAptPos_large(:,1)-x_rda(:))) < 1e-9);
tic
iq_tm = beamform_bentobox_dw_tm(sch_data_large,time_q,rxAptPos_large(:,1), ...
    depth_rda,c,txAptPos,delays(2:end),Tx_focus,foci_tx);
tm_seconds = toc;
fprintf('TM + VS warp: %.2f s\n',tm_seconds);
env_tm = abs(iq_tm)/max(abs(iq_tm(:)));


%%
%%%%%%%%%%%
% F-k RTB %
%%%%%%%%%%%
tx_center = [tx_x' zeros(nlines_x,2)];
foci_tx = [tx_x' zeros(nlines_x,1) Tx_focus(3) * ones(nlines_x,1)];

start_time_stolt = time_q(1);
f_params.fs = fs_iq;
f_params.f0 = f0;

tic
[foc_data_fk, t_fk, x_fk]= fk_vs_iq(sch_data_large_iq, f_params, rxAptPos_large, foci_tx, tx_center, La, start_time_stolt, c);
toc
ax_fk = t_fk*c/2;

%%
%%%%%%%%%%%%%
% DAS w/ VS %
%%%%%%%%%%%%%
foci_vs = [tx_x', zeros(length(tx_x),1), ones(length(tx_x),1)*Tx_focus(3)];

tx_center = [tx_x', zeros(length(tx_x),2)] ;

nlines_rx_x = 191;
rx_x = (0:nlines_rx_x-1) * diff(rxAptPos(1:2,1)); rx_x = rx_x-mean(rx_x);

beams_vs = zeros(num_foci,nlines_rx_x);
dc = 0;

tic
for ii=1:nlines_rx_x % go through the image lines to be reconstructed

    beam_origin = [rx_x(ii) 0 0];
    beam_direction = [0 0 1];
    foci_rx = make_beam(range_start,range_end,beam_direction,beam_origin,foc_spacing);

    m = 0.5e-3;
    foc_data_tmp = focus_vs_iq(time_iq,sch_data_large_iq,foci_rx,rxAptPos_large,foci_vs,f0,tx_center,dc,dc,c,1,m);
    beams_vs(:,ii) = sum(sum(foc_data_tmp,2),3);
    
    disp(['Focused line #' num2str(ii)])
    
end
toc

%%
%%%%%%%%%%%
% B-modes %
%%%%%%%%%%%
beams = beams/max(beams(:));
env_das = abs(hilbert(beams));
env_das = env_das/max(env_das(:));

beams_vs = beams_vs/max(beams_vs(:));
env_das_vs = abs(beams_vs);
env_das_vs = env_das_vs/max(env_das_vs(:));

env_fk = abs(foc_data_fk);
env_fk = env_fk/max(env_fk(:));

foc_data_rda = foc_data_rda/max(abs(foc_data_rda(:)));
env_refoc = abs(foc_data_rda);
env_refoc = env_refoc/max(env_refoc(:));

clim = [-50 0];

figure;
nplots = 5;
subplot(1,nplots,1)
imagesc(tx_x,range_axes,db(env_das))
axis image
axis off
ylim([5 110]*1e-3)
xlim([-15 15]*1e-3)
caxis(clim)
title('Dynamic Rx')

subplot(1,nplots,2)
imagesc(rx_x,range_axes,db(env_das_vs))
axis image
axis off
ylim([5 110]*1e-3)
xlim([-15 15]*1e-3)
caxis(clim)
colormap(gray)
title('DAS RTB')

hold on
line([3,8]*1e-3,[105,105]*1e-3, 'LineWidth',1.5,'Color', [0.9 0.9 0.9]) % scalebar

subplot(1,nplots,3)
imagesc(x_fk,ax_fk,db(env_fk))
axis image
axis off
ylim([5 110]*1e-3)
xlim([-15 15]*1e-3)
caxis(clim)
colormap(gray)
title('F-k RTB')

subplot(1,nplots,4)
imagesc(x_rda,depth_rda,db(env_refoc))
axis image
axis off
ylim([5 110]*1e-3)
xlim([-15 15]*1e-3)
caxis(clim)
colormap(gray)
title('RDA RTB')

subplot(1,nplots,5)
imagesc(x_rda,depth_rda,db(env_tm))
axis image on
ylim([5 110]*1e-3)
xlim([-15 15]*1e-3)
caxis(clim)
title('TM + VS warp')
