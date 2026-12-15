function [foc_data, t, x] = rda_multi(t, signal, fs, f0, La, dx, varargin)

%
% rda_multi - beamforming multistatic data using range-Doppler algorithm (RDA)
%
% The function beamforms in range-Doppler domain the RF signals collected
% from a multistatic acquisition; for 1-D arrays only
%
% INPUTS:
% t                  - T x 1 vector containing sample times for the signal matrix
% signal             - T x N x M matrix containing input RF data to be interpolated
% fs                 - temporal sampling frequency (scalar)
% f0                 - center transmit frequency (scalar)
% La                 - size of the Rx/Tx element [m]
% dx                 - spacing between the Rx apertures [m]
% dy                 - spacing between the Tx apertures, equals Rx spacing by default [m]
%                            
% c                  - speed of sounds [m/s]; default 1540 m/s
%
% OUTPUT:
% foc_data - T x N matrix with interpolated (RF) data points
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
        dy = dx;
        c = 1540;
    case 7
        dy = varargin{1}; 
        c = 1540;
    case 8
        dy = varargin{1};
        c = varargin{2};
    otherwise
        error('Improper argument list');
end

[nT, nX, nY] = size(signal);
if nT~=length(t)
    error('Time vector must match the first dimension of the input RF data.')
end

lambda = c/f0;

%%%%%%%%%%%%%%%%%%%%%
% I-Q DEMODULATION %%
%%%%%%%%%%%%%%%%%%%%%
f_demod = f0;
[i_data, q_data] = iq_demod(reshape(signal,nT,[]), f_demod, fs);
baseband_data = i_data + 1i*q_data;
baseband_data = reshape(baseband_data,nT, nX, nY);
baseband_data = single(baseband_data);

clear i_data q_data signal

%%%%%%%%%%%%%%%%%%%%%%%%%
% RANGE DOPPLER DOMAIN %%
%%%%%%%%%%%%%%%%%%%%%%%%%
pad_factor = 1;
pad_length = round(nX*pad_factor/2);
if mod(pad_length,2) ~= 0
    pad_length = pad_length +1;
end

% ensure even number of samples
% padding in Rx dim
if mod(2*pad_length+nX,2) ~= 0
    baseband_data = cat(2,zeros(nT,pad_length+1,nY), baseband_data, zeros(nT,pad_length,nY));
else
    baseband_data = cat(2,zeros(nT,pad_length,nY), baseband_data, zeros(nT,pad_length,nY));
end
nX_FFT = size(baseband_data,2);

% padding in Tx dim
if mod(2*pad_length+nY,2) ~= 0
    baseband_data = cat(3,zeros(nT,nX_FFT,pad_length+1), baseband_data, zeros(nT,nX_FFT,pad_length));
else
    baseband_data = cat(3,zeros(nT,nX_FFT,pad_length), baseband_data, zeros(nT,nX_FFT,pad_length));
end
nY_FFT = size(baseband_data,3);


% range-Doppler domain
rd_data = fftshift(fft(fftshift(baseband_data,2),[],2),2);  % kx
rd_data = fftshift(fft(fftshift(rd_data,3),[],3),3); % ky

clear baseband_data

real_rd = real(rd_data);
imag_rd = imag(rd_data);

clear rd_data

%%%%%%%%%
% RCMC %%
%%%%%%%%%
range_axes = c*t/2; % range axis
k_x = [-nX_FFT/2:nX_FFT/2-1] * 1/dx/(nX_FFT);
k_y = [-nY_FFT/2:nY_FFT/2-1] * 1/dy/(nY_FFT);

% remove evanescent parts
isevanescent_x = (1 - (k_x*lambda).^2 < 0);
isnotev_x = find(~isevanescent_x);

isevanescent_y = (1 - (k_y*lambda).^2 < 0);
isnotev_y = find(~isevanescent_y);

real_rd = real_rd(:,isnotev_x,isnotev_y);
imag_rd = imag_rd(:,isnotev_x,isnotev_y);

% migration factor
D_x = sqrt(1 - (lambda * k_x(isnotev_x)).^2);
D_y = sqrt(1 - (lambda * k_y(isnotev_y)).^2);

[DX,R,DY] = meshgrid(single(D_x),single(range_axes),single(D_y));

r_ad = R .* (1/DX + 1/DY);

foc_rd_real = zeros(length(range_axes),length(isnotev_x),length(isnotev_y),'single');
foc_rd_imag = zeros(size(foc_rd_real),'single');

x_vec = single(1:size(real_rd,2)); % for parallelizing 1-D interpolation
x_mtx = repmat(x_vec,size(r_ad,1),1);

t = single(t);

if length(x_vec) ~=1
    
    for ii=1:length(isnotev_y)    
        foc_rd_real(:,:,ii) = interp2(x_vec,t,real_rd(:,:,ii),x_mtx,r_ad(:,:,ii)/c,'linear',0);
        foc_rd_imag(:,:,ii) = interp2(x_vec,t,imag_rd(:,:,ii),x_mtx,r_ad(:,:,ii)/c,'linear',0);
    end
    
else
    for ii=1:length(isnotev_y)
        foc_rd_real(:,:,ii) = interp1(t,real_rd(:,:,ii),r_ad(:,:,ii)/c,'linear',0);
        foc_rd_imag(:,:,ii) = interp1(t,imag_rd(:,:,ii),r_ad(:,:,ii)/c,'linear',0);
    end
end

rd_migrated = foc_rd_real + 1i*foc_rd_imag;

disp(['Completed interpolation for ' num2str(length(isnotev_y)) ' k_y indeces.' ])

clear foc_rd_real foc_rd_imag real_rd imag_rd r_ad

%%%%%%%%%%%%%%%%%%%
% MATCHED FILTER %%
%%%%%%%%%%%%%%%%%%%
azimuth_phi = -(2/lambda) * R .* (DX + DY);
azimuth_response = exp(1i*pi*azimuth_phi);

% clear azimuth_phi R DX DY

% window the frequency response
azimuth_response = bsxfun(@times,azimuth_response,sinc(k_x(isnotev_x)*La));
azimuth_response = bsxfun(@times,azimuth_response,shiftdim(sinc(k_y(isnotev_y)*La),-1));

matched_filter = conj(azimuth_response);
clear azimuth_response

rd_filtered_tmp = rd_migrated .* matched_filter;
clear matched_filter rd_migrated

rd_filtered = zeros(length(range_axes),nX_FFT,nY_FFT,'single');
rd_filtered(:,isnotev_x,isnotev_y) = rd_filtered_tmp;
clear rd_filtered_tmp

%%%%%%%%%
% IFFT %%
%%%%%%%%%
zero_pad = zeros(nT,round(nX_FFT/2),nY_FFT,'single');
rd_filtered = cat(2,zero_pad, rd_filtered, zero_pad);

zero_pad = zeros(nT,size(rd_filtered,2),round(nY_FFT/2),'single');
rd_filtered = cat(3,zero_pad, rd_filtered, zero_pad);

foc_data = fftshift(ifft(ifftshift(rd_filtered,2),[],2),2); % kx dim
foc_data = fftshift(ifft(ifftshift(foc_data,3),[],3),3); % ky dim

% change back coordinates
if mod(2*(pad_length*2+nX),2) ~= 0
    foc_data = foc_data(:,2*pad_length+2:end-2*pad_length,:);
else
    foc_data = foc_data(:,2*pad_length+1:end-2*pad_length,:);
end

if mod(2*(pad_length*2+nY),2) ~= 0
    foc_data = foc_data(:,:,2*pad_length+2:end-2*pad_length);
else
    foc_data = foc_data(:,:,2*pad_length+1:end-2*pad_length);
end

x = (0:1:size(foc_data,2)-1)*dx/2;
x = x - mean(x);

y = (0:1:size(foc_data,3)-1)*dy/2;
y = y - mean(y);

foc_tmp = zeros(nT,size(foc_data,2));
for ii = 1:size(foc_data,2)
    
    id_y = find(y >= x(ii),1,'first');
    
    foc_tmp(:,ii) = foc_data(:,ii,id_y);
end

foc_data = foc_tmp;
foc_data = real(foc_data);

return
