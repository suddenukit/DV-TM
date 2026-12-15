function [foc_data, r_out, x] = csa_multi(t, rfdata, fs, f0, dx, varargin)
% Performs chirp scaling algorithm on multistatic RF data

% Inputs: 
% t                     - T x 1 vector of sample times for the RF signal
% rfdata                - T x N x M matrix of RF data 
% fs                    - scalar sampling frequency (Hz)
% f0                    - scalar center transmit frequency (Hz)
% dx                    - scalar spacing between Rx apertures, i.e. distance between adjacent aperture centers (m)
% Optional inputs, specified as keyword-argument pairs:      
% dy                    - scalar spacing between Tx apertures, set to dx by default
% exp4                  - (bulkPhase) matrix of phases to multiply with signal to perform bulk RCMC - must match 2D frequency signal size to be used
% exp1                  - (azimuthPhase) matrix of phases to multiply with signal to perform azimuth matched filtering - must match RD signal size to be used
% La                    - scalar size of monostatic/individual moving aperture(m), used for azimuth matched filter window
% c                     - speed of sound (m/s)
% r_ref                 - Reference range (m) about which to migrate, set to mean range of RF data by default
% showfig               - Boolean for whether debug figures are shown, set to false by default

% Outputs: 
% foc_data              - T x N matrix of final focused data after applying CSA
% r_out                 - T x 1 vector for the axial positions of the data
% x                     - N x 1 vector of lateral positions of the data
%
% written by Louise Zhuang
% last updated on 07/22/2022
%

% Store optional inputs into a struct
% Default struct values: 
params.dy = dx; 
params.exp4 = [];
params.exp1 = [];
params.La = 0;  % Sets to no windowing for azimuth matched filter
params.c = 1540;  % Set speed of sound to 1540 m/s by default
params.r_ref = [];  
params.showfig = false;  % Set image display flag to false
% Assign optional inputs into struct
for n = 1:2:(length(varargin) - mod(length(varargin), 2))  % If an odd number of arguments is passed in, this avoids the last one
    if ischar(varargin{n})
        params.(varargin{n}) = varargin{n+1}; 
    end
end

% Get RF data dimensions
[nT, nX, nY] = size(rfdata);

% Check for axial dimension match
if nT~=length(t)
    error('Time vector must match the first dimension of the input RF data.')
end

% Reshape t to be a column vector
if size(t, 1) == 1
    t = t(:); 
end

% Calculate lateral axis ticks
x = (0:1:nX-1)*dx;
x = x - mean(x);
% Calculate transmit direction ticks
y = (0:1:nY-1)*params.dy; 
y = y - mean(y);

% Display raw data
if params.showfig
    figure;
    imagesc(x, t, rfdata(:,:,1));
    title('Original RF Data, First Transmit Event');
    xlabel('Lateral distance (m)');
    ylabel('Time (s)');
    colorbar; 
end

% Calculate wavelength
lambda = params.c ./ f0;

% Perform IQ demodulation
[i_data, q_data] = iq_demod(reshape(rfdata,nT,[]), f0, fs);
baseband_data = i_data + 1i*q_data;
baseband_data = single(reshape(baseband_data, nT, nX, nY));  % Cast to single data type

clear i_data q_data 
clear rfdata

% Display demodulated data
if params.showfig
    figure;
    imagesc(x, t, real(baseband_data(:,:,1)));
    title('Real Part of Demodulated Data, First Transmit');
    xlabel('Lateral distance (m)');
    ylabel('Time (s)');
    colorbar; 
end

% Convert to range-Doppler domain 
% Zero padding in Rx (2nd) dimension
pad_factor = 1; % Total zero padding as a factor of channel data
pad_length = round(nX*pad_factor/2);
% Zero pad data in lateral direction to an even number
if mod(nX * pad_factor + nX, 2) ~= 0
    baseband_data = cat(2, zeros(nT,pad_length+1,nY), baseband_data, zeros(nT,pad_length,nY));
else
    baseband_data = cat(2, zeros(nT,pad_length,nY), baseband_data, zeros(nT,pad_length,nY));
end

nX_FFT = size(baseband_data, 2);  % Length of lateral (Rx) FFT

% Zero padding in Tx (3rd) dimension
if mod(nY * pad_factor + nY, 2) ~= 0
    baseband_data = cat(3, zeros(nT,nX_FFT,pad_length+1), baseband_data, zeros(nT,nX_FFT,pad_length));
else
    baseband_data = cat(3, zeros(nT,nX_FFT,pad_length), baseband_data, zeros(nT,nX_FFT,pad_length)); 
end
nY_FFT = size(baseband_data, 3);  % Length of 3rd dimension (Tx) FFT

% Perform lateral FFT along Rx dimension
rd_data = fft(fftshift(baseband_data,2), nX_FFT, 2);  % 0 index is at beginning
rd_data = fftshift(rd_data, 2);  % Shift 0 Rx index to middle
% Perform FFT along Tx direction
rd_data = fft(fftshift(rd_data, 3), nY_FFT, 3);  % Shift 0 Tx index to middle
rd_data = fftshift(rd_data, 3); 

clear baseband_data 

% Calculate axes ticks in RD domain
r = t .* params.c ./2; % Range axis
k_x = (-nX_FFT/2:nX_FFT/2-1) * 1/dx/nX_FFT;  % kx values after lateral fftshift
k_y = (-nY_FFT/2:nY_FFT/2-1) * 1/params.dy/nY_FFT;  % ky values (in Tx direction) after fftshift

% Display RD data
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data(:,:,end/2)));
    title('Real Part of Range Doppler Data, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar; 
end

% Perform range (axial) FFT 
freq2_data = fft(rd_data, 2*nT + fix(abs(t(1))*fs), 1);  % Zero pad and include additional amount to time shift in indices
nT_FFT = size(freq2_data, 1);  % Length of axial FFT
freq2_data = fftshift(freq2_data, 1);  % fftshift data axially

% Calculate additional axes ticks in 2D frequency domain
f = ((-fs/2):(fs/nT_FFT):(fs/2 - fs/nT_FFT))';  % Frequency axis after axial fftshift

% Multiply by phase to account for time shift
if t(1) ~= 0
    fq = ((1:nT_FFT) - (floor(nT_FFT/2) + 1)) ./ nT_FFT;  % Centers frequencies so middle value is always 0 
    phasemod = exp(1i*2*pi*fq*t(1)*fs);  % Phase term in frequency domain for time shift of t(1)
    if mod(nT_FFT, 2) == 0
        phasemod(1) = real(phasemod(1));  % Fixes issue with even-length data
    end
    freq2_data = freq2_data .* phasemod'; 
    
    % Recalculate range and time axes
    t_shifted = (0:1/fs:((nT + fix(t(1)*fs) - 1)/fs))'; 
    r_shifted = t_shifted .* params.c ./ 2;
else
    t_shifted = t; 
    r_shifted = r; 
end

% Display 2D Frequency data
if params.showfig
    figure;
    imagesc(k_x, f, real(freq2_data(:, :, end/2)));
    title('Real Part of 2D Frequency Data, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar; 
    figure;
    imagesc(k_x, f, angle(freq2_data(:, :, end/2)));
    title('Phase of 2D Frequency Data, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colormap('hsv'); 
    colorbar; 
end

% Remove evanescent parts
isevanescent_x = (1 - (k_x.*lambda).^2 < 0);  % Evanescent parts in Rx direction
isevanescent_y = (1 - (k_y.*lambda).^2 < 0);  % Evanescent parts in Tx direction
freq2_data(:, isevanescent_x, isevanescent_y) = 0;

% Perform bulk RCMC through phase multiplication
kx_ref = 0;  % Set reference lateral frequency in Rx dimension as 0
ky_ref = 0;  % Set reference frequency in Tx dimension as 0
Dx_ref = sqrt(1 - (params.c.*kx_ref./f0).^2);
Dy_ref = sqrt(1 - (params.c.*ky_ref./f0).^2);
if isempty(params.exp1) || isempty(params.exp4) 
    D_x = real(sqrt(1 - (params.c.*k_x./f0).^2) + eps);  % First value may be 0 so add small offset to prevent divide by 0 issues later
    D_y = real(sqrt(1 - (params.c.*k_y./f0).^2) + eps);
    D_y = reshape(D_y, 1, 1, []);  % Reshape for broadcasting in calculations
    if isempty(params.exp4)
        if isempty(params.r_ref)
            params.r_ref = mean(r_shifted);  % Set reference range as mean of range values
        end
        params.exp4 = exp(1i*2*pi / params.c .* ((1./D_x + 1./D_y) - (1./Dx_ref + 1./Dy_ref)) .* params.r_ref .* f);
    end
end

freq2_data = freq2_data .* params.exp4;  % Remove 4th exponential term from signal

clear exp4

% Display data after bulk RCMC
if params.showfig
    figure;
    imagesc(k_x, f, real(freq2_data(:,:,end/2)));
    title('Real Part of 2D Frequency Data After Bulk RCMC, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar; 
    figure;
    imagesc(k_x, f, angle(freq2_data(:,:,end/2)));
    title('Phase of 2D Frequency Data After Bulk RCMC, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colormap('hsv'); 
    colorbar; 
end

% Perform range IFFT to return to RD domain
freq2_data = ifftshift(freq2_data, 1); % Undo fftshift so axial 0 index at top
rd_data_new = ifft(freq2_data, nT_FFT, 1);
% Revert time dimension back to original size 
if t(1) >= 0
    rd_data_new = rd_data_new((length(t_shifted) - size(rd_data, 1) + 1):length(t_shifted), :, :);  % Remove zero padding and cut off times before initial start time
else
    rd_data_new = [rd_data_new((end - size(rd_data,1) + length(t_shifted) + 1):end,:,:); rd_data_new(1:length(t_shifted),:,:) ];  % Moves the negative time data back to the top and then removes zero padding
end

% Display data in RD domain
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new(:,:,end/2)));
    title('Real Part of Range Doppler Data After Bulk RCMC, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar; 
end

% Azimuth processing
% Apply azimuth matched filter
if isempty(params.exp1)
    params.exp1 = exp(1i * 2 * pi * f0 * r .* (D_x + D_y) ./ params.c); 
    params.exp1 = params.exp1 .* sinc(k_x*params.La);  % Apply window to matched filter in Rx direction
    params.exp1 = params.exp1 .* reshape(sinc(k_y*params.La), 1, 1, nY_FFT);  % Apply window in Tx direction
end
rd_data_new = rd_data_new .* params.exp1; 

% Display data in RD domain after azimuth processing
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new(:,:,end/2)));
    title('Real Part of Range Doppler Data After Azimuth Processing, Center');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar; 
end

% Azimuth IFFT
rd_data_new = ifftshift(rd_data_new, 2);  % Shift 0 index back to beginning
final_data = ifftshift(ifft(rd_data_new, nX_FFT, 2), 2);  % IFFT in Rx direction 
final_data = ifftshift(final_data, 3); 
final_data = ifftshift(ifft(final_data, nY_FFT, 3), 3);  % IFFT in Tx direction
% Remove zero padding
% Remove in Rx direction
if mod(nX*pad_factor+nX,2) ~= 0
    final_data = final_data(:, pad_length+2:end-pad_length,:);
else
    final_data = final_data(:, pad_length+1:end-pad_length,:);
end
% Remove in Tx direction
if mod(nY*pad_factor+nY,2) ~= 0
    final_data = final_data(:, :, pad_length+2:end-pad_length);
else
    final_data = final_data(:, :, pad_length+1:end-pad_length);
end

% Adjust range axis
r_out = (Dx_ref + Dy_ref)/2 * r;

% Create 2D data matrix
foc_data = zeros(nT, nX);  %Stores final data
for col = 1:nX
    foc_data(:, col) = final_data(:, col, find(y >= x(col), 1, 'first'));  % Find first instance where transmit is greater than certain rx element distance
end


% Display final data
if params.showfig
    figure;
    imagesc(x, r_out, abs(foc_data));
    title('Data After Chirp Scaling');
    xlabel('Lateral Distance (m)');
    ylabel('Range (m)');
    colormap('gray');
    colorbar; 
end

end