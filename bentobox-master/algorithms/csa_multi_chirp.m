function [foc_data, r_out, x] = csa_multi_chirp(t, rfdata, fs, f0, K_r, dx, varargin)
% Performs chirp scaling algorithm on multistatic RF data with a chirp 
% transmit signal

% Inputs: 
% t                     - T x 1 vector of sample times for the RF signal
% rfdata                - T x N x M matrix of RF data 
% fs                    - scalar sampling frequency (Hz)
% f0                    - scalar center transmit frequency (Hz)
% K_r                   - scalar range (transmit) FM rate, where the quadratic term has form j*pi*Kr*(t)^2 (Hz/s)  
% dx                    - scalar spacing between Rx apertures, i.e. distance between adjacent aperture centers (m)
% Optional inputs, specified as keyword-argument pairs:      
% dy                    - scalar spacing between Tx apertures, set to dx by default
% exp2                  - (rangeCompression) matrix of phases to multiply with signal to perform range compression - must match 2D frequency signal size to be used 
% exp4                  - (bulkPhase) matrix of phases to multiply with signal to perform bulk RCMC - must match 2D frequency signal size to be used
% exp1                  - (azimuthPhase) matrix of phases to multiply with signal to perform azimuth matched filtering - must match RD signal size to be used
% exp5                  - (residualPhase) matrix of phases to multiply with signal to eliminate residual phase after performing other migration steps  
% chirp_scale           - (differentialPhase) matrix of phases to multiply with signal to perform differential migration  
% La                    - scalar size of monostatic/individual moving aperture(m), used for azimuth matched filter window in both transmit and receive dimensions
% La_x                  - scalar size of monostatic aperture in receive dimension
% La_y                  - scalar size of monostatic aperture in transmit dimension; if not provided, this is set to La_x
% mmf_win               - vector time-domain window to apply during range compression if using mismatched filtering 
% c                     - speed of sound (m/s)
% r_ref                 - reference range (m) about which to migrate, set to mean range of RF data by default
% ax_zpad               - amount of (extra) zero padding to end of RF data when taking temporal FFT
% lat_upsample          - integer scale factor for lateral upsampling, implemented as zero padding prior to the final lateral dimension IFFTs
% showfig               - Boolean for whether debug figures are shown, set to false by default

% Outputs: 
% foc_data              - T x N matrix of final focused data after applying CSA
% r_out                 - T x 1 vector for the axial positions of the data
% x                     - N x 1 vector of lateral positions of the data
%
% written by Louise Zhuang
% last updated on 07/22/2025
%

% Store optional inputs into a struct
% Default struct values: 
params.dy = dx; 
params.exp2 = [];  % Compression
params.exp4 = [];  % Bulk migration
params.exp1 = [];  % Azimuth matched filter
params.exp5 = [];  % Residual phase
params.chirp_scale = [];  % Differential migration
params.mmf_win = [];  % Mismatched filtering window for range compression
params.K_m = [];  % Modified chirp rate in frequency domain
params.La = 0;  % Sets to no windowing for azimuth matched filter
params.La_x = 0;
params.La_y = 0;
params.c = 1540;  % Set speed of sound to 1540 m/s by default
params.r_ref = [];  % Reference range
params.ax_zpad = 0;  % Trailing temporal zero padding
params.lat_upsample = 1;  % Upsampling factor for zero padding prior to final azimuth IFFTs
params.showfig = false;  % Set image display flag to false
% Assign optional inputs into struct
for n = 1:2:(length(varargin) - mod(length(varargin), 2))  % If an odd number of arguments is passed in, this avoids the last one
    if ischar(varargin{n})
        params.(varargin{n}) = varargin{n+1};
    end
end
% Fill in La's based on what optional terms were provided
if params.La_x == 0
    if params.La_y ~= 0
        params.La_x = params.La_y;
    elseif params.La ~= 0
        params.La_x = params.La;
    end
end
if params.La_y == 0
    if params.La_x ~= 0
        params.La_y = params.La_x;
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
x = (0:1:nX-1) * dx;
x = x - mean(x);
% Calculate transmit direction ticks
y = (0:1:nY-1) * params.dy;
y = y - mean(y);

% Display raw data
if params.showfig
    figure;
    imagesc(x, t, rfdata(:,:,end/2));
    title('Original RF Data, Center');
    xlabel('Lateral Distance (m)');
    ylabel('Time (s)');
    colorbar;
end

% Calculate wavelength
lambda = params.c ./ f0;

% Perform IQ demodulation
[i_data, q_data] = iq_demod(reshape(double(rfdata),nT,[]), f0, fs);
baseband_data = i_data + 1i*q_data;
baseband_data = single(reshape(baseband_data, nT, nX, nY));  % Cast to single data type

clear i_data q_data
clear rfdata

% Display demodulated data
if params.showfig
    figure;
    imagesc(x, t, real(baseband_data(:,:,end/2)));
    title('Real Part of Demodulated Data, Center');
    xlabel('Lateral Distance (m)');
    ylabel('Time (s)');
    colorbar;
end

% Convert to range-Doppler domain
% Zero padding in Rx (2nd) dimension
pad_factor = 1; % Total zero padding as a factor of channel data
pad_length = floor(nX * pad_factor / 2);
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

% clear baseband_data

% Calculate axes ticks in RD domain
r = t .* params.c ./ 2; % Range axis
k_x = (-nX_FFT/2:nX_FFT/2-1) * 1/dx/nX_FFT;  % kx values after lateral fftshift
k_y = (-nY_FFT/2:nY_FFT/2-1) * 1/params.dy/nY_FFT;  % ky values (in Tx direction) after fftshift

% Display RD data
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data(:,:,end/2)));
    title('Real Part of Range Doppler Data, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

% Calculate range curve for a reference depth, kx_tx, kx_rx and at all depths
kx_ref = 0;  % Set reference lateral frequency in Rx dimension as 0
ky_ref = 0;  % Set reference frequency in Tx dimension as zero
Dx_ref = sqrt(1 - (params.c.*kx_ref./f0).^2);
Dy_ref = sqrt(1 - (params.c.*ky_ref./f0).^2);
if isempty(params.exp1) || isempty(params.exp2) || isempty(params.exp4) || isempty(params.exp5) || isempty(params.chirp_scale)
    D_x = real(sqrt(1 - (params.c.*k_x./f0).^2) + eps);  % Value otherwise may be 0 so add small offset to prevent divide by 0 issues later
    D_y = real(sqrt(1 - (params.c.*k_y./f0).^2) + eps);
    D_y = reshape(D_y, 1, 1, []);  % Reshape for broadcasting in calculations
end

% Roughly determine range reference
if isempty(params.r_ref) && (isempty(params.chirp_scale) || isempty(params.exp4) || isempty(params.exp2) || isempty(params.exp5))
    % If range is non-negative, then calculate range reference based on
    % center of range
    if r(1) >= 0
        params.r_ref = mean(r);  % Set reference range as mean of range values
    else  % Otherwise assumes the signal of interest is in non-negative time range
        params.r_ref = params.c * t(end) / 4;
    end
end

% Calculate K_m, the range-varying effective FM rate
if isempty(params.K_m) && (isempty(params.chirp_scale) || isempty(params.exp5))
    params.K_m = (1 - K_r .* ((params.c .* r * k_x.^2) ./ (f0^3 * D_x.^3) + (params.c .* r * k_y.^2) ./ (f0^3 * D_y.^3)));  % Denominator only
    params.K_m(params.K_m == 0) = eps;  % Add eps to avoid denominator in next line becoming Inf
    params.K_m = K_r ./ params.K_m;
end

if isempty(params.chirp_scale)
    params.chirp_scale = exp(1i * pi .* params.K_m .* ((Dx_ref * Dy_ref)/(D_x .* D_y) .* (D_x + D_y)/(Dx_ref + Dy_ref) - 1) .* (t - params.r_ref ./ params.c .* (1./D_x + 1./D_y)).^2); 
end
rd_data_diffmig = rd_data .* params.chirp_scale;

if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_diffmig(:,:,end/2)));
    title('Real Part of Range Doppler Data After Differential Migration, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

clear rd_data

% Perform range (axial) FFT
% Determine baseline amount of zero padding based on data itself and provided argument(s)
if any(strcmp(varargin, 'ax_zpad'))
    nT_FFT_base = nT + max(params.ax_zpad, 0);  % Use provided zero padding amount
else
    nT_FFT_base = nT + fix(abs(t(1))*fs);  % Does not apply much extra zero padding by default, so beware wraparound
end
nT_FFT = nT_FFT_base + max(0, length(params.mmf_win) - nT_FFT_base);  % Length of axial FFT, with additional zero padding to account for potentially longer mismatched filter length
freq2_data = fftshift(fft(rd_data_diffmig, nT_FFT, 1), 1);

% Calculate additional axes ticks in 2D frequency domain
f = ((-fs/2):(fs/nT_FFT):(fs/2 - fs/nT_FFT))';  % Frequency axis after axial fftshift

% Multiply by phase to account for time shift
fq = ((1:nT_FFT) - (floor(nT_FFT/2) + 1)) ./ nT_FFT;  % Centers frequencies so middle value is always 0
phasemod = exp(1i*2*pi*fq*t(1)*fs);  % Phase term in frequency domain for time shift of t(1)
freq2_data = freq2_data .* phasemod';

% Display 2D Frequency data
if params.showfig
    figure;
    imagesc(k_x, f, real(freq2_data(:, :, end/2)));
    title('Real Part of 2D Frequency Data, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar;
    figure;
    imagesc(k_x, f, angle(freq2_data(:, :, end/2)));
    title('Phase of 2D Frequency Data, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colormap('hsv');
    colorbar;
end

% Remove evanescent parts
isevanescent_x = (1 - (k_x.*lambda).^2 < 0);  % Evanescent parts in Rx direction
isevanescent_y = (1 - (k_y.*lambda).^2 < 0);  % Evanescent parts in Tx direction
freq2_data(:, isevanescent_x, isevanescent_y) = 0;

% Perform bulk RCMC through phase multiplication
if isempty(params.exp4)
    params.exp4 = exp(1i*2*pi / params.c .* ((1./D_x + 1./D_y) - (1./Dx_ref + 1./Dy_ref)) .* params.r_ref .* f);
end

% Perform range compression 
if isempty(params.exp2)
    % Calculate mid-range K_m value
    Km_ref = K_r ./ (1 - K_r .* ((params.c .* params.r_ref * k_x.^2) ./ (f0^3 * D_x.^3) + (params.c .* params.r_ref * k_y.^2) ./ (f0^3 * D_y.^3))); 
    params.exp2 = exp(1i .* pi ./ ((Km_ref + eps) .* ((Dx_ref * Dy_ref)/(D_x .* D_y) .* (D_x + D_y)/(Dx_ref + Dy_ref))) .* f.^2); 
end 

% Apply mismatched filtering window, if specified
if ~isempty(params.mmf_win)
    % Transpose vector if it is not in a column
    if isrow(params.mmf_win)
        params.mmf_win = params.mmf_win';
    end
    % Zero pad window on sides to be the same size as exp2
    if size(params.exp2, 1) > size(params.mmf_win, 1)
        padlength = size(params.exp2, 1) - size(params.mmf_win, 1);  % Assuming window is not the longer of the two
        params.mmf_win = [zeros(ceil(padlength/2), 1); params.mmf_win; zeros(floor(padlength/2), 1)];
    end
    % Take Fourier transform of window
    fwin = fftshift(fft(fftshift(params.mmf_win)));
    % Apply window to matched filter term
    exp_rc = zeros(size(params.exp2));
    for c = 1:size(exp_rc, 2)
        for d = 1:size(exp_rc, 3)
            exp_rc(:,c,d) = conv(params.exp2(:,c,d), fwin, 'same');
        end
    end

    % Update exp2 to include windowing
    params.exp2 = exp_rc;
end

freq2_data = freq2_data .* params.exp4 .* params.exp2;

% Display data after bulk RCMC and range compression
if params.showfig
    figure;
    imagesc(k_x, f, real(freq2_data(:,:,end/2)));
    title('Real Part of 2D Frequency Data After Bulk RCMC, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar;
    figure;
    imagesc(k_x, f, angle(freq2_data(:,:,end/2)));
    title('Phase of 2D Frequency Data After Bulk RCMC, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colormap('hsv');
    colorbar;
end

% Perform range IFFT to return to RD domain
freq2_data = ifftshift(freq2_data, 1); % Undo fftshift so axial 0 index at top
rd_data_new = ifft(freq2_data, nT_FFT, 1);
% Revert time dimension back to original size
rd_data_new = circshift(rd_data_new, -fix(t(1) * fs), 1);  % Shifts t0 portion of data back to original position
rd_data_new = rd_data_new(1:nT, :, :);

% Display data in RD domain
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new(:,:,end/2)));
    title('Real Part of Range Doppler Data After Bulk RCMC, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

clear freq2_data 

% Azimuth processing
% Apply azimuth matched filter
if isempty(params.exp1)
    params.exp1 = exp(1i * 2 * pi * f0 * r .* (D_x + D_y) ./ params.c);
    params.exp1 = params.exp1 .* sinc(k_x*params.La_x);  % Apply window to matched filter in Rx direction
    params.exp1 = params.exp1 .* reshape(sinc(k_y*params.La_y), 1, 1, nY_FFT);  % Apply window in Tx direction
end
% Calculate residual phase term conjugate
if isempty(params.exp5)
    params.exp5 = exp(-1i .* pi .* params.K_m ./ params.c^2 .* (1 - 1 ./ ((Dx_ref * Dy_ref)/(D_x .* D_y) .* (D_x + D_y)/(Dx_ref + Dy_ref))) .* (r.*(1./D_x + 1./D_y) - params.r_ref.*(1./Dx_ref + 1./Dy_ref)).^2);
end
rd_data_new = rd_data_new .* params.exp1 .* params.exp5;

% Display data in RD domain after azimuth processing
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new(:,:,end/2)));
    title('Real Part of Range Doppler Data After Azimuth Processing, Center');
    xlabel('Lateral Spatial Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

% Azimuth IFFT
if params.lat_upsample > 1
    zero_pad = zeros(nT, round(nX_FFT * (params.lat_upsample - 1) / 2), nY_FFT, 'single');
    rd_data_new = cat(2, zero_pad, rd_data_new, zero_pad);
    zero_pad = zeros(nT, size(rd_data_new,2), round(nY_FFT * (params.lat_upsample - 1) / 2), 'single');
    rd_data_new = cat(3, zero_pad, rd_data_new, zero_pad);
end

rd_data_new = ifftshift(rd_data_new, 2);  % Shift 0 index back to beginning
final_data = ifftshift(ifft(rd_data_new, [], 2), 2);  % IFFT in Rx direction
final_data = ifftshift(final_data, 3);
final_data = ifftshift(ifft(final_data, [], 3), 3);  % IFFT in Tx direction

% Remove zero padding
% Remove in Rx direction
if mod(params.lat_upsample * (nX*pad_factor+nX), 2) ~= 0
    final_data = final_data(:, (params.lat_upsample * pad_length + 2):(end - params.lat_upsample * pad_length), :);
else
    final_data = final_data(:, (params.lat_upsample * pad_length + 1):(end - params.lat_upsample * pad_length), :);
end
% Remove in Tx direction
if mod(params.lat_upsample * (nY*pad_factor+nY), 2) ~= 0
    final_data = final_data(:, :, (params.lat_upsample * pad_length + 2):(end - params.lat_upsample * pad_length));
else
    final_data = final_data(:, :, (params.lat_upsample * pad_length + 1):(end - params.lat_upsample * pad_length));
end

% Adjust range axis
r_out = (Dx_ref + Dy_ref)/2 * r;

% Adjust returned x axis due to upsampling
if params.lat_upsample > 1
    x = (0:1:nX*params.lat_upsample-1) * dx/params.lat_upsample;
    x = x - mean(x);
    y = (0:1:nY*params.lat_upsample-1) * params.dy/params.lat_upsample;
    y = y - mean(y);
end

% Create 2D data matrix
foc_data = zeros(nT, size(final_data, 2));  % Stores final data
for col = 1:size(final_data, 2)
    [~, y_ind] = min(abs(y - x(col)));
    foc_data(:, col) = final_data(:, col, y_ind);  % Find first instance where transmit is greater than certain rx element distance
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
