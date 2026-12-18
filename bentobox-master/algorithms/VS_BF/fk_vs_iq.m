function [foc_data, t, x] = fk_vs_iq(signal, f_params, elempos, vspos, tx_center, La, varargin)
%
% fk_vs_iq - Stolt (f-k) migration adapted to virtual source (VS) acquisition
%
% INPUTS:
% signal             - T x M x N matrix containing input IQ data to be interpolated
% f_params           - frequency parameters
%                       fs: temporal sampling frequency [Hz]
%                       f0: transmit center frequency [Hz]; used to demodulate IQ signals
% elempos            - M x 3 matrix with receive/transmit element positions [m]; has to be regularly spaced;
%                      1-D arrays only in this implementation
% vspos              - N x 3 matrix with position of virtual sources [m]
% tx_center          - N x 3 vector with the position of the Tx-aperture center(s)
%
% start_time         - starting time (scalar) [s]; default 0 s
% speed_of_sound     - speed of sound [m/s]; default 1540 m/s
%
% OUTPUT:
% foc_data - T x M vector with interpolated (IQ) data points
% t        - T x 1 time vector for output samples 
% x        - M x 1 vector of column positions in the reconstructed image
%
% NOTE: signal must be causal; i.e. signal = 0 for t<0
%
%
% written by Marko Jakovljevic
% last updated on 02/25/2026
%

%%%%%%%%%%%%%%%%%%%%%
% check for inputs %%
%%%%%%%%%%%%%%%%%%%%%
if nargin == 6
    start_time = 0;
    speed_of_sound = 1540;
elseif nargin == 7
    start_time = varargin{1};
    speed_of_sound = 1540;
elseif nargin == 8
    start_time = varargin{1};
    speed_of_sound = varargin{2};
else
    error('Improper argument list');
end

fs = f_params.fs;
f0 = f_params.f0;


[N_T, N_u, N_v] = size(signal);

du = mean(diff(elempos(:,1)));
dv = mean(diff(vspos(:,1)));

% distance between tx_center and VS
focal_depth = mean(vspos(:,3));
R_vs = sqrt(sum((tx_center - vspos).^2,2));
if focal_depth < mean(tx_center(:,3))
    sign_vs = 1; % VS above apt
else
    sign_vs = -1; % VS below apt
end
R_vs = sign_vs*max(R_vs);

%%%%%%%%%%%%%%%%%%%
% temporal shift %%
%%%%%%%%%%%%%%%%%%%
ntshift = round(start_time*fs);

t = (0:size(signal,1)-1)/fs + start_time;

% ensuring causality
signal = signal(t>=0,:,:);
t = t(t>=0);
if ntshift<0; ntshift=0; end
[N_T, ~, ~] = size(signal);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute 3-D Fourier transform of full SA data: (u, v, t) → (ku, kv ,f) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% axial zero-pad
nT_FFT = max(2500, ntshift+N_T);
if mod(nT_FFT,2) ~= 0
    nT_FFT = nT_FFT + 1; % even for speed-up of FFT
end

signal_tmp1 = fftshift(fft(signal, nT_FFT, 1), 1); % clear signal

f_axes = [-nT_FFT/2+1:nT_FFT/2] * fs/(nT_FFT); % time-frequency axes

f_axes = f_axes + f0; % shift the freq axis by demodulation frequency

% account for offset in time domain and shift time origin to center
freq_offset = exp(-2*1i*pi*f_axes' .* (start_time - mean(t)));
signal_tmp1 = bsxfun(@times, signal_tmp1, freq_offset);

N_pad = round(N_u/2/2);
zero_pad = zeros(nT_FFT,N_pad,N_v);
signal_tmp2 = cat(2,zero_pad, signal_tmp1, zero_pad); clear signal_tmp1

nu_FFT = size(signal_tmp2,2);

zero_pad = zeros(nT_FFT,nu_FFT,N_pad);
signal_tmp3 = cat(3, zero_pad, signal_tmp2, zero_pad); clear signal_tmp2

nv_FFT = size(signal_tmp3,3);

signal_tmp4 = fftshift(fft(fftshift(signal_tmp3,2), nu_FFT, 2), 2); clear signal_tmp3
signal_k = fftshift(fft(fftshift(signal_tmp4,3),nv_FFT,3),3); clear signal_tmp4

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stolts mapping on kv slices %%
% (f, ku | kv) → (kz, kx| kv) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% locations of input data points
ku_axes = [-nu_FFT/2+1:nu_FFT/2] * 1/du/(nu_FFT);
kv_axes = [-nv_FFT/2+1:nv_FFT/2] * 1/dv/(nv_FFT);

[ku_grid, f_grid] = meshgrid(ku_axes, f_axes);

% output grid points (interpolation grid)
kx_axes = ku_axes;
kz_axes = 2*f_axes/speed_of_sound;

% window the frequency response
signal_k = bsxfun(@times,signal_k,sinc(ku_axes*La));
signal_k = bsxfun(@times,signal_k,shiftdim(sinc(kv_axes*La),-1));

% go through ku slices
signal_mapped = zeros(nT_FFT, nu_FFT);
for ii=1:nv_FFT

    % display(['Beamforming u slice #' num2str(ii)])

    % fix ku to get one-to-one mapping
    kv_tmp = kv_axes(ii);
    signal_k_tmp = signal_k(:,:,ii);

    % evanescent waves
    isevanescent = (abs(f_grid)./abs(ku_grid) < speed_of_sound) | (abs(f_grid)./abs(kv_tmp) < speed_of_sound);
    
    % amplitude scaling
    k_grid = f_grid./speed_of_sound;
    k_grid_sq = k_grid.^2;    
    scaling_factor = -sqrt((k_grid_sq - kv_tmp.^2) .* (k_grid_sq - ku_grid.^2));
   
    % phase correction
    phase_cor = abs(k_grid)*R_vs + focal_depth*sqrt((k_grid_sq - kv_tmp.^2));
    phase_cor_term = exp(-2*pi*1i*phase_cor);

    signal_k_tmp = (scaling_factor .* signal_k_tmp) .* phase_cor_term;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1st transofrm equation %%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    ku_q = kx_axes - kv_tmp;

    % limit interpolation to the available data
    interp_col = find(ku_q<=max(ku_axes) & ku_q>=min(ku_axes));
    ku_q = ku_q(interp_col);
    isevanescent_red = isevanescent(:,interp_col);

    input_idc = (1:length(ku_q)) * (kv_tmp >= 0) + (nu_FFT-length(ku_q)+1:nu_FFT) * (kv_tmp < 0);
    output_idc = (nu_FFT-length(ku_q)+1:nu_FFT) * (kv_tmp >= 0) + (1:length(ku_q)) * (kv_tmp < 0);

    signal_k_tmp = signal_k_tmp(:,input_idc);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 2nd transform equation %%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    [ku_q_grid, kz_grid] = meshgrid(ku_q, kz_axes);

    % precompute individual terms for memory management
    ku_q_grid_sq = ku_q_grid.^2;
    ku_q_grid_4th = ku_q_grid_sq.^2;
    kz_grid_sq = kz_grid.^2;
    kz_grid_4th = kz_grid_sq.^2;
    kv_tmp_sq = kv_tmp^2;

    numerator_term = kz_grid_4th + 2*(kv_tmp_sq + ku_q_grid_sq) .* kz_grid_sq + kv_tmp_sq^2 + ku_q_grid_4th ...,
     - 2*kv_tmp_sq .* ku_q_grid_sq;

    % precompute variables for memory management
    numerator_term_tmp = numerator_term(~isevanescent_red);
    kz_grid_tmp = kz_grid(~isevanescent_red);

    k_q_grid = zeros(size(kz_grid));
    k_q_grid(~isevanescent_red) = sign(numerator_term_tmp) .* sqrt(numerator_term_tmp) ./ (2*kz_grid_tmp);
    k_q_grid(isnan(k_q_grid)) = 0;
    f_q_grid = k_q_grid * speed_of_sound;

    %%%%%%%%%%%%%%%%%%
    % interpolation %%
    %%%%%%%%%%%%%%%%%%
    % linear
    x_vec = single(1:size(signal_k_tmp,2)); % for parallelizing 1-D interpolation
    x_mtx = repmat(x_vec,size(f_q_grid,1),1);

    signal_mapped_real = interp2(x_vec,single(f_axes),single(real(signal_k_tmp)),x_mtx,single(f_q_grid),'linear',0);
    signal_mapped_imag = interp2(x_vec,single(f_axes),single(imag(signal_k_tmp)),x_mtx,single(f_q_grid),'linear',0);

    signal_mapped_tmp2 = signal_mapped_real + signal_mapped_imag*1i;
    signal_mapped_tmp2(isevanescent_red) = 0;

    clear signal_mapped_real signal_mapped_imag signal_mapped_tmp

    signal_mapped_tmp2(isnan(signal_mapped_tmp2)) = 0; % should be only center element

    % account for phase shifts
    df = bsxfun(@minus,f_axes',f_q_grid);
    df_term = exp(2*pi*1i*df*mean(t));
    signal_mapped_tmp2 = signal_mapped_tmp2 .* df_term;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Average interpolated 2-D slices: %%
    % (kx, kz| kv) → (kx, kz)          %%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    signal_mapped(:,output_idc) = signal_mapped_tmp2 + signal_mapped(:,output_idc);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute 2-D inverse Fourier transform: %%
% (kx, kz) → (x, z)                      %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% axial ifft
signal_ax_tmp = ifft(fftshift(signal_mapped,1));

% axial shift
time_shift = round(mean(t)*fs);
signal_ax_tmp = circshift(signal_ax_tmp,time_shift,1);
signal_ax_tmp = signal_ax_tmp((1:N_T)+ntshift,:);

% lateral ifft
foc_data = ifftshift(ifft(fftshift(signal_ax_tmp,2),[],2),2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% change back coordinates %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
idc_positive = [1:N_T]+ntshift;
idc_positive = idc_positive(idc_positive>0);
foc_data = foc_data(idc_positive,N_pad+1:end-N_pad);

x = linspace(elempos(1,1),elempos(end,1),size(foc_data,2));
x = x(:);

end
