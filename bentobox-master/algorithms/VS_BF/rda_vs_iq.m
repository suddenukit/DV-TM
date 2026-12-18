function [foc_data, range_axes, x] = rda_vs_iq(t, baseband_data, f0, La, dx, tx_center, foci_tx, varargin)

%
% rda_vs_iq - beamforming data from virtual sources (VS) using RDA
%
% The function beamforms in range-Doppler domain the RF signals collected
% from a VS acquisition; for 1-D arrays only
%
% INPUTS:
% t                  - T x 1 vector containing sample times for the signal matrix
% baseband_data      - T x N x M matrix containing input IQ data
% f0                 - center transmit frequency (scalar)
% La                 - size of the Rx element [m]
% dx                 - spacing between the Rx elements [m]
% tx_center          - M x 3 array w/ locations of Tx apt. centers
% foci_tx            - M x 3 array w/ locations of Tx foci
%                            
% c                  - speed of sounds [m/s]; default 1540 m/s
%
% OUTPUT:
% foc_data          - T x N matrix with interpolated (RF) data points
% range_axes        - T x 1 depth vector for output samples 
% x                 - N x 1 vector of column positions in the reconstructed image
%
% NOTE: Assumes VS's uniformly spaced along x-axis; assumes IQ input data
%
% written by Marko Jakovljevic
% last updated on 02/25/2026
%

% check for inputs
switch nargin
    case 7
        c = 1540;
    case 8
        c = varargin{1};
    otherwise
        error('Improper argument list');
end

[nT, nX, nY] = size(baseband_data);
if nT~=length(t)
    error('Time vector must match the first dimension of the input RF data.')
end

%%%%%%%%%%%%%%%%%
% DELAY WRT VS %%
%%%%%%%%%%%%%%%%%

dy = diff(foci_tx(1:2,1));
focal_depth = mean(foci_tx(:,3));
delay_vs = sqrt(sum((tx_center - foci_tx).^2,2))/c;

if focal_depth < mean(tx_center(:,3))
    sign_vs = 1; % VS above apt
else
    sign_vs = -1; % VS below apt
end

t_shift = t + sign_vs*max(delay_vs);

lambda = c/f0;

baseband_data = single(baseband_data);

%%%%%%%%%%%%%%%%%%%%%%%%%
% RANGE DOPPLER DOMAIN %%
%%%%%%%%%%%%%%%%%%%%%%%%%
pad_factor = 0.5;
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
rd_data = fftshift(fft(fftshift(baseband_data,2),[],2),2); % kx
rd_data = fftshift(fft(fftshift(rd_data,3),[],3),3); % ky

clear baseband_data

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

rd_data = rd_data(:,isnotev_x,isnotev_y);

% migration factor
D_x = sqrt(1 - (lambda * k_x(isnotev_x)).^2);
D_y = sqrt(1 - (lambda * k_y(isnotev_y)).^2);

[DX,R,DY] = meshgrid(single(D_x),single(range_axes),single(D_y));

Rx = R;
Ry = R - focal_depth;

r_ad = (Rx ./DX) + (Ry ./DY);

% parallelize 1-D interpolation
x_vec = single(1:size(rd_data,2));
y_vec = single(1:size(rd_data,3));

t = single(t_shift);

[x_mtx,~,y_mtx] = meshgrid(x_vec,t,y_vec);

rd_migrated = interp3(x_vec,t,y_vec,rd_data,x_mtx,r_ad/c,y_mtx,'linear',0);

disp(['Completed interpolation for ' num2str(length(isnotev_y)) ' k_y indeces.' ])

clear r_ad rd_data

%%%%%%%%%%%%%%%%%%%
% MATCHED FILTER %%
%%%%%%%%%%%%%%%%%%%
azimuth_phi = -(2/lambda) * ((Rx .* DX) + (Ry .* DY));
azimuth_response = exp(1i*pi*azimuth_phi);

clear azimuth_phi R DX DY

% window the frequency response
azimuth_response = bsxfun(@times,azimuth_response,sinc(k_x(isnotev_x)*La));
azimuth_response = bsxfun(@times,azimuth_response,shiftdim(sinc(k_y(isnotev_y)*La),-1));

matched_filter = conj(azimuth_response);
clear azimuth_response

rd_filtered_tmp = rd_migrated .* matched_filter;
clear matched_filter rd_migrated azimuth_response

rd_filtered = zeros(length(range_axes),nX_FFT,nY_FFT,'single');
rd_filtered(:,isnotev_x,isnotev_y) = rd_filtered_tmp;
clear rd_filtered_tmp

%%%%%%%%%
% IFFT %%
%%%%%%%%%
foc_data = fftshift(ifft(ifftshift(rd_filtered,2),[],2),2); % kx dim
foc_data = fftshift(ifft(ifftshift(foc_data,3),[],3),3); % ky dim

clear rd_filtered

% change back coordinates
if mod((pad_length*2+nX),2) ~= 0
    foc_data = foc_data(:,pad_length+2:end-pad_length,:);
else
    foc_data = foc_data(:,pad_length+1:end-pad_length,:);
end

if mod((pad_length*2+nY),2) ~= 0
    foc_data = foc_data(:,:,pad_length+2:end-pad_length);
else
    foc_data = foc_data(:,:,pad_length+1:end-pad_length);
end

x = (0:1:size(foc_data,2)-1)*dx;
x = x - mean(x);

y = (0:1:size(foc_data,3)-1)*dy;
y = y - mean(y);

foc_tmp = zeros(nT,size(foc_data,2));
for ii = 1:size(foc_data,2)
    
    id_y = find(y >= x(ii),1,'first');
    if isempty(id_y)
        id_y = find(y <= x(ii),1,'last');
    end
    
    foc_tmp(:,ii) = foc_data(:,ii,id_y);
end

foc_data = foc_tmp;

return
