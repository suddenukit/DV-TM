function [foc_data, t, x] = rda_mono(t, signal, fs, f0, La, dx, varargin)

%
% rda_mono - beamforming monostatic data using range-Doppler algorithm (RDA)
%
% The function beamforms in range-Doppler domain the RF signals collected
% from a monostatic acquisition; for 1-D arrays only
%
% INPUTS:
% t                  - T x 1 vector containing sample times for the signal matrix
% signal             - T x N matrix containing input RF data to be interpolated
% fs                 - temporal sampling frequency (scalar)
% f0                 - center transmit frequency (scalar)
% La                 - size of the monostatic (moving) aperture [m]
% dx                 - distance between the two subsequent aperture centers (i.e. motion increment) [m]
%                            
% c                  - speed of sounds [m/s]; default 1540 m/s
%
% OUTPUT:
% foc_data - T x N vector with interpolated (RF) data points
% t        - T x 1 time vector for output samples 
% x        - N x 1 vector of column positions in the reconstructed image
%
%
% written by Marko Jakovljevic
% last updated on 07/22/2022
%

% check for inputs
switch nargin
    case 6
        c = 1540;
    case 7
        c = varargin{1};
    otherwise
        error('Improper argument list');
end

[nT, nX] = size(signal); % ADD INPUT CHECK FOR nT AND time
if nT~=length(t)
    error('Time vector must match the first dimension of the input RF data.')
end

lambda = c/f0;

%%%%%%%%%%%%%%%%%%%%%
% I-Q DEMODULATION %%
%%%%%%%%%%%%%%%%%%%%%
f_demod = f0;
[i_data, q_data] = iq_demod(signal, f_demod, fs);
baseband_data = i_data + 1i*q_data;

%%%%%%%%%%%%%%%%%%%%%%%%%
% RANGE DOPPLER DOMAIN %%
%%%%%%%%%%%%%%%%%%%%%%%%%
pad_factor = 2;
pad_length = round(nX*pad_factor/2);
if mod(pad_length,2) ~= 0
    pad_length = pad_length +1;
end

% ensure even number of samples
if mod(2*pad_length+nX,2) ~= 0
    baseband_data = [zeros(nT,pad_length+1), baseband_data, zeros(nT,pad_length)];
else
    baseband_data = [zeros(nT,pad_length), baseband_data, zeros(nT,pad_length)];
end

nX_FFT = size(baseband_data,2);

rd_data = fftshift(fft(fftshift(baseband_data,2),[],2),2); % range-Doppler domain

real_rd = real(rd_data);
imag_rd = imag(rd_data);

%%%%%%%%%
% RCMC %%
%%%%%%%%%
range_axes = c*t/2; % range axis
k_x = [-nX_FFT/2:nX_FFT/2-1] * 1/dx/(nX_FFT);

% remove evanescent parts
isevanescent = (1 - (k_x*lambda/2).^2 < 0);
isnotev = find(~isevanescent);

real_rd(:,isevanescent) = 0;
imag_rd(:,isevanescent) = 0;

% migration factor
D = sqrt(1 - (lambda * k_x(isnotev)/2).^2);
r_ad = bsxfun(@rdivide,range_axes',D);

foc_rd_real = zeros(length(range_axes),nX_FFT);
foc_rd_imag = zeros(size(foc_rd_real));

for ii=1:length(isnotev)
    
    kx_id = isnotev(ii);
    foc_rd_real(:,kx_id) = interp1(range_axes,real_rd(:,kx_id),r_ad(:,ii),'pchip',0);
    foc_rd_imag(:,kx_id) = interp1(range_axes,imag_rd(:,kx_id),r_ad(:,ii),'pchip',0);
end
rd_migrated = foc_rd_real + 1i*foc_rd_imag;

%%%%%%%%%%%%%%%%%%%
% MATCHED FILTER %%
%%%%%%%%%%%%%%%%%%%
D_tmp = zeros(1,nX_FFT);
D_tmp(isnotev) = D;

azimuth_phi = -(4/lambda) * bsxfun(@times,range_axes',D_tmp);
azimuth_response = exp(1i*pi*azimuth_phi);

% window the frequency response
azimuth_response = bsxfun(@times,azimuth_response,sinc(k_x*La));
% azimuth_response(:,abs(k_x) > 1/La/2) = 0;

matched_filter = conj(azimuth_response);
rd_filtered = rd_migrated .* matched_filter;

%%%%%%%%%
% IFFT %%
%%%%%%%%%
zero_pad = zeros(nT,round(nX_FFT/2),'single');
rd_filtered = cat(2,zero_pad, rd_filtered, zero_pad);
foc_data = fftshift(ifft(ifftshift(rd_filtered,2),[],2),2);

% change back coordinates
if mod(2*(pad_length*2+nX),2) ~= 0
    foc_data = foc_data(:,2*pad_length+2:end-2*pad_length);
else
    foc_data = foc_data(:,2*pad_length+1:end-2*pad_length);
end

foc_data = real(foc_data); % return the real part of the beamformed data

x = (0:1:size(foc_data,2)-1)*dx/2;
x = x - mean(x);

return
