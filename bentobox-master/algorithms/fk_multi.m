function [foc_data, t, x] = fk_multi(signal, f_params, elempos, varargin)

%
% fk_multi - Stolt (f-k) migration adapted to multistatic aperture acquisition
%
% INPUTS:
% signal             - T x N x M matrix containing input RF data to be interpolated
% f_params           - frequency parameters
%                       fs: temporal sampling frequency [Hz]
%                       f0: transmit center frequency [Hz]; used to demodulate RF signals
% elempos            - N x 3 matrix with receive/transmit element positions [m]; have to be regularly spaced;
%                      1-D arrays only in this implementation
%
% start_time         - starting time (scalar) [s]; default 0 s
% speed_of_sound     - speed of sound [m/s]; default 1540 m/s
%
% OUTPUT:
% foc_data - T x N vector with interpolated (RF) data points
% t        - T x 1 time vector for output samples 
% x        - N x 1 vector of column positions in the reconstructed image
%
% NOTE: signal must be causal; i.e. signal = 0 for t<0
%
%
% written by Marko Jakovljevic
% last updated on 07/22/2022
%
%

%%%%%%%%%%%%%%%%%%%%%
% check for inputs %%
%%%%%%%%%%%%%%%%%%%%%
if nargin == 3
    start_time = 0;
    speed_of_sound = 1540;
elseif nargin == 4
    start_time = varargin{1};
    speed_of_sound = 1540;
elseif nargin == 5
    start_time = varargin{1};
    speed_of_sound = varargin{2};
else
    error('Improper argument list');
end


fs = f_params.fs;
f0 = f_params.f0;

[N_T, N_u, ~] = size(signal);

du = mean(diff(elempos(:,1)));

%%%%%%%%%%%%%%%%%%%%%
% I-Q DEMODULATION %%
%%%%%%%%%%%%%%%%%%%%%
f_demod = f0;
[i_data, q_data] = iq_demod(reshape(signal,N_T,[]), f_demod, fs);
signal = reshape(i_data + 1i*q_data, N_T, N_u, []);

clear i_data q_data

%%%%%%%%%%%%%%%%%%%
% temporal shift %%
%%%%%%%%%%%%%%%%%%%
ntshift = round(start_time*fs);

t = (0:size(signal,1)-1)/fs + start_time;

% ensuring causality
signal = signal(t>=0,:,:);
t = t(t>=0);
if ntshift<0; ntshift=0; end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute 3-D Fourier transform of full SA data: (u, v, t) → (ku, kv ,f) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% axial zero-pad
nT_FFT = max(4000, ntshift+N_T);
if mod(nT_FFT,2) ~= 0
    nT_FFT = nT_FFT + 1; % even for speed-up of FFT
end

signal_tmp1 = fftshift(fft(signal, nT_FFT, 1), 1); % clear signal

f_axes = [-nT_FFT/2+1:nT_FFT/2] * fs/(nT_FFT); % time-frequency axes

f_axes = f_axes + f0; % shift the freq axis by demodulation frequency

% account for offset in time domain and shift time origin to center
freq_offset = exp(-2*1i*pi*f_axes' .* (start_time - mean(t)));
signal_tmp1 = bsxfun(@times, signal_tmp1, freq_offset);

N_pad = round(N_u/2);
zero_pad = zeros(nT_FFT,N_pad,N_u);
signal_tmp2 = cat(2,zero_pad, signal_tmp1, zero_pad); clear signal_tmp1

nu_FFT = size(signal_tmp2,2);

zero_pad = zeros(nT_FFT,nu_FFT,N_pad);
signal_tmp3 = cat(3, zero_pad, signal_tmp2, zero_pad); clear signal_tmp2

signal_tmp4 = fftshift(fft(fftshift(signal_tmp3,2), nu_FFT, 2), 2); clear signal_tmp3
signal_k = fftshift(fft(fftshift(signal_tmp4,3),nu_FFT,3),3); clear signal_tmp4

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stolts mapping on ku slices %%
% (f, kv | ku) → (kx, kz| ku) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% locations of input data points
ku_axes = [-nu_FFT/2+1:nu_FFT/2] * 1/du/(nu_FFT);
kv_axes = ku_axes;

[kv_grid, f_grid] = meshgrid(kv_axes, f_axes);

% output grid points (interpolation grid)
kx_axes = kv_axes;
kz_axes = 2*f_axes/speed_of_sound;

% go through ku slices
signal_mapped = zeros(nT_FFT, nu_FFT);
for ii=1:nu_FFT

    % display(['Beamforming u slice #' num2str(ii)])

    % fix ku to get one-to-one mapping
    ku_tmp = ku_axes(ii);
    signal_k_tmp = squeeze(signal_k(:,:,ii));

    % evanescent waves
    isevanescent = (abs(f_grid)./abs(kv_grid) < speed_of_sound) | (abs(f_grid)./abs(ku_tmp) < speed_of_sound);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1st transofrm equation %%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    kv_q = kx_axes - ku_tmp;

    % limit interpolation to the available data
    interp_col = find(kv_q<=max(kv_axes) & kv_q>=min(kv_axes));
    kv_q = kv_q(interp_col);
    isevanescent_red = isevanescent(:,interp_col);

    input_idc = (1:length(kv_q)) * (ku_tmp >= 0) + (nu_FFT-length(kv_q)+1:nu_FFT) * (ku_tmp < 0);
    output_idc = (nu_FFT-length(kv_q)+1:nu_FFT) * (ku_tmp >= 0) + (1:length(kv_q)) * (ku_tmp < 0);

    signal_k_tmp = signal_k_tmp(:,input_idc);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 2nd transform equation %%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    [kv_q_grid, kz_grid] = meshgrid(kv_q, kz_axes);

    % precompute individual terms for memory management
    kv_q_grid_sq = kv_q_grid.^2;
    kv_q_grid_4th = kv_q_grid_sq.^2;
    kz_grid_sq = kz_grid.^2;
    kz_grid_4th = kz_grid_sq.^2;
    ku_tmp_sq = ku_tmp^2;

    numerator_term = kz_grid_4th + 2*(ku_tmp_sq + kv_q_grid_sq) .* kz_grid_sq + ku_tmp_sq^2 + kv_q_grid_4th ...,
     - 2*ku_tmp_sq .* kv_q_grid_sq;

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

    signal_mapped_tmp = signal_mapped_real + signal_mapped_imag*1i;
    signal_mapped_tmp(isevanescent_red) = 0;

    clear signal_mapped_real signal_mapped_imag

    % scaling the solution
    k_q_grid_sq = k_q_grid.^2;
    scaling_factor = -sqrt((k_q_grid_sq - ku_tmp_sq) .* (k_q_grid_sq - kv_q_grid_sq));
    signal_mapped_tmp2 = signal_mapped_tmp .* scaling_factor;

    clear signal_mapped_tmp

    signal_mapped_tmp2(isnan(signal_mapped_tmp2)) = 0; % should be only center element

    % account for phase shifts
    df = bsxfun(@minus,f_axes',f_q_grid);
    signal_mapped_tmp2 = signal_mapped_tmp2 .* exp(2*pi*1i*df*mean(t));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Average interpolated 2-D slices: %%
    % (kx, kz| ku) → (kx, kz)          %%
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
signal_ax_tmp = signal_ax_tmp(1:(N_T+ntshift),:);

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
