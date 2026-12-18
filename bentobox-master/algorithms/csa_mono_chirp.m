function [foc_data, r_out, x] = csa_mono_chirp(t, rfdata, fs, f0, K_r, dx, varargin)
% Performs chirp scaling algorithm on monostatic RF data with a chirp 
% transmit signal

% Inputs: 
% t                     - T x 1 vector of sample times for the RF signal
% rfdata                - T x N matrix of RF data 
% fs                    - scalar sampling frequency (Hz)
% f0                    - scalar center transmit frequency (Hz)
% K_r                   - scalar range (i.e. transmit) FM rate - this scales the t^2 term of the phase, and the quadratic term must have form j*pi*Kr*(t)^2 (Hz/s)
% dx                    - scalar element width, i.e. distance between adjacent aperture centers (m)
% Optional inputs, specified as keyword-argument pairs:      
% exp2                  - (rangeCompression) matrix of phases to multiply with signal to perform range compression - must match 2D frequency signal size to be used 
% exp4                  - (bulkPhase) matrix of phases to multiply with signal to perform bulk RCMC - must match 2D frequency signal size to be used
% exp1                  - (azimuthPhase) matrix of phases to multiply with signal to perform azimuth matched filtering - must match RD signal size to be used
% exp5                  - (residualPhase) matrix of phases to multiply with signal to eliminate residual phase after performing other migration steps  
% chirp_scale           - (differentialPhase) matrix of phases to multiply with signal to perform differential migration  
% La                    - scalar size of monostatic/individual moving aperture(m), used for azimuth matched filter window
% mmf_win               - vector time-domain window to apply during range compression if using mismatched filtering 
% c                     - speed of sound (m/s)
% r_ref                 - reference range (m) about which to migrate, set to mean range of RF by default
% ax_zpad               - amount of (extra) zero padding to end of RF data when taking temporal FFT
% lat_upsample          - integer scalar factor for lateral upsampling, implemented as zero padding prior to the final lateral IFFT
% showfig               - Boolean for whether debug figures are shown, set to false by default

% Outputs: 
% foc_data              - T x N matrix of final focused data after applying CSA
% r_out                 - T x 1 vector for the axial positions of the data
% x                     - N x 1 vector of lateral positions of the data
%
% written by Louise Zhuang
% last updated on 07/22/2025

% Store optional inputs into a struct
% Default struct values: 
params.exp2 = [];  % Compression 
params.exp4 = [];  % Bulk migration 
params.exp1 = [];  % Azimuth matched filter
params.exp5 = [];  % Residual phase
params.chirp_scale = [];  % Differential migration 
params.mmf_win = [];  % Mismatched filtering window for range compression 
params.K_m = [];  % Modified chirp rate in frequency domain 
params.La = 0;  % Sets to no windowing for azimuth matched filter
params.c = 1540;  % Set speed of sound to 1540 m/s by default
params.r_ref = [];  % Reference range
params.ax_zpad = 0;  % Trailing temporal zero padding
params.lat_upsample = 1;  % Upsampling factor to add zero padding prior to final azimuth IFFT
params.showfig = false;  % Set image display flag to false
% Assign optional inputs into struct
for n = 1:2:(length(varargin) - mod(length(varargin), 2))  % If an odd number of arguments is passed in, this avoids the last one
    if ischar(varargin{n})
        params.(varargin{n}) = varargin{n+1}; 
    end
end

% Get RF data dimensions
[nT, nX] = size(rfdata);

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

% Display raw data
if params.showfig
    figure;
    imagesc(x, t, rfdata);
    title('Original RF Data');
    xlabel('Lateral distance (m)');
    ylabel('Time (s)');
    colorbar; 
end

% Calculate wavelength
lambda = params.c ./ f0;

% Perform IQ demodulation
[i_data, q_data] = iq_demod(double(rfdata), f0, fs);
baseband_data = i_data + 1i*q_data;
% Display demodulated data
if params.showfig
    figure;
    imagesc(x, t, real(baseband_data));
    title('Real Part of Demodulated Data');
    xlabel('Lateral distance (m)');
    ylabel('Time (s)');
    colorbar; 
end

% Convert to range-Doppler domain 
% Zero padding
pad_factor = 4; % Total zero padding as a factor of channel data
pad_length = floor(nX * pad_factor / 2);
% Zero pad data in lateral direction to an even number
if mod(nX * pad_factor + nX, 2) ~= 0
    baseband_data = [zeros(nT,pad_length+1), baseband_data, zeros(nT,pad_length)];
else
    baseband_data = [zeros(nT,pad_length), baseband_data, zeros(nT,pad_length)];
end
% Perform lateral FFT
nX_FFT = size(baseband_data, 2);  % Length of lateral FFT
rd_data = fft(fftshift(baseband_data,2), nX_FFT, 2);  % 0 index is at beginning
rd_data = fftshift(rd_data, 2);  % Shift 0 index to middle

% Calculate axes ticks in RD domain
r = t .* params.c ./ 2; % Range axis
k_x = (-nX_FFT/2:nX_FFT/2-1) * 1/dx/(nX_FFT);  % kx values after lateral fftshift

% Display RD data
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data));
    title('Real Part of Range Doppler Data');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar; 
end

% Calculate range curve for a reference depth and k_x and at all depths
kx_ref = 0;  % Set reference lateral frequency as 0
D_ref = sqrt(1 - (params.c.*kx_ref./(2.*f0)).^2);
if isempty(params.exp2) || isempty(params.exp4) || isempty(params.exp1) || isempty(params.exp5) || isempty(params.chirp_scale)  % Calculates D if any phase terms need to be calculated
    D = real(sqrt(1 - (params.c.*k_x./(2.*f0)).^2) + eps);  % May obtain 0 or complex values (evanescent) otherwise
end

% Roughly determine range reference
if isempty(params.r_ref) && (isempty(params.chirp_scale) || isempty(params.exp4) || isempty(params.exp2) || isempty(params.exp5))
    % If range is non-negative, then calculate range reference based on
    % center of range
    if r(1) >= 0
        params.r_ref = mean(r); 
    else  % Otherwise assumes the signal of interest is in non-negative time range
        params.r_ref = params.c * t(end) / 4; 
    end
end

% Calculate K_m, the range-varying effective FM rate
if isempty(params.K_m) && (isempty(params.chirp_scale) || isempty(params.exp5))
    params.K_m = K_r ./ (1 - K_r .* (params.c .* r * k_x.^2) ./ (2 * f0^3 * D.^3));  % Range-varying modified FM rate
end

% Multiply by chirp to perform differential migration 
if isempty(params.chirp_scale)
    params.chirp_scale = exp(1i*pi .* params.K_m .* (D_ref./D - 1) .* (t - 2 .* params.r_ref ./ (params.c .* D)).^2);
end
rd_data_diffmig = rd_data .* params.chirp_scale; 

% View result from chirp scaling
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_diffmig));
    title('Real Part of Range Doppler Data After Differential Migration');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar; 
end

% Perform range (axial) FFT 
% Determine baseline amount of zero padding based on data itself and provided argument(s)
if any(strcmp(varargin, 'ax_zpad'))
    nT_FFT_base = nT + max(params.ax_zpad, 0);  % Use provided zero padding amount
else
    nT_FFT_base = nT + fix(abs(t(1))*fs);  % Does not apply much extra zero padding by default, so beware wraparound
end
nT_FFT = nT_FFT_base + max(0, length(params.mmf_win) - nT_FFT_base);  % Length of axial FFT, with additional zero padding to account for potentially longer mismatched filter length
freq2_data = fft(rd_data_diffmig, nT_FFT, 1); 
freq2_data = fftshift(freq2_data, 1);  % fftshift data axially

% Calculate additional axes ticks in 2D frequency domain
f = ((-fs/2):(fs/nT_FFT):(fs/2 - fs/nT_FFT))';  % Frequency axis after axial fftshift

% Multiply by phase to account for time shift
fq = ((1:nT_FFT) - (floor(nT_FFT/2) + 1)) ./ nT_FFT;  % Centers frequencies
phasemod = exp(1i*2*pi*fq*t(1)*fs);
freq2_data = freq2_data .* phasemod';

% Display 2D Frequency data
if params.showfig
    % Real part of data
    figure;
    imagesc(k_x, f, real(freq2_data));
    title('Real Part of 2D Frequency Data');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar; 
    % Angle
    figure;
    imagesc(k_x, f, (angle(freq2_data)));
    colormap hsv 
    colorbar; 
    title('Phase of 2D Frequency Data');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
end

% Remove evanescent parts
isevanescent = (1 - (k_x.*lambda/2).^2 < 0);
freq2_data(:,isevanescent) = 0;

% Perform bulk RCMC through phase multiplication
if isempty(params.exp4)
    params.exp4 = exp(1i*4*pi / params.c .* (1./D - 1./D_ref) .* params.r_ref .* f);
end
% Perform range compression
if isempty(params.exp2)
    % Calculate mid-range K_m value
    Km_ref = K_r ./ (1 - K_r .* (params.c .* params.r_ref * k_x.^2) ./ (2 * f0^3 * D.^3));
    params.exp2 = exp(1i.* pi .* D ./ ((Km_ref + eps) .* D_ref) .* f.^2);
end

% Apply mismatched filtering window, if specified
if ~isempty(params.mmf_win)
    % Transpose vector if it is not in a column
    if isrow(params.mmf_win)
        params.mmf_win = params.mmf_win';
    end
    % Zero pad window on sides to be the same size as exp2
    if size(params.exp2, 1) > size(params.mmf_win, 1)  % Assuming window is never longer based on zero padding to data
        padlength = size(params.exp2, 1) - size(params.mmf_win, 1);
        params.mmf_win = [zeros(ceil(padlength/2), 1); params.mmf_win; zeros(floor(padlength/2), 1)]; 
    end
    % Take Fourier transform of window
    fwin = fftshift(fft(fftshift(params.mmf_win)));
    % Apply window to matched filter term
    exp_rc = zeros(size(params.exp2));
    for c = 1:size(exp_rc, 2)
        exp_rc(:,c) = conv(params.exp2(:,c), fwin, 'same');
    end

    % Update exp2 to include windowing
    params.exp2 = exp_rc;
end

freq2_data = freq2_data .* params.exp4 .* params.exp2;  % Remove 4th exponential term from signal and perform RC and SRC 

% Display data after bulk RCMC and compression
if params.showfig
    % Real part of data
    figure;
    imagesc(k_x, f, real(freq2_data));
    title('Real Part of 2D Frequency Data After Bulk RCMC');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
    colorbar;
    % Angle
    figure;
    imagesc(k_x, f, (angle(freq2_data)));
    colormap hsv
    colorbar;
    title('Phase of 2D Frequency Data After Bulk RCMC');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Axial Frequency (1/s)');
end

% Perform range IFFT to return to RD domain
freq2_data = ifftshift(freq2_data, 1);  % Undo fftshift so axial 0 index at top
rd_data_new = ifft(freq2_data, nT_FFT, 1);
% Revert time dimension back to original size
rd_data_new = circshift(rd_data_new, -fix(t(1) * fs), 1);
rd_data_new = rd_data_new(1:nT, :);

% Display data in RD domain
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new));
    title('Real Part of Range Doppler Data After Bulk RCMC');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

% Azimuth processing
% Calculate azimuth matched filter
if isempty(params.exp1)
    params.exp1 = exp(1i * 4 * pi * f0 * r .* D ./ params.c);
    params.exp1 = params.exp1 .* sinc(k_x*params.La);  % Apply window to matched filter
end
% Calculate residual phase term conjugate
if isempty(params.exp5)
    params.exp5 = exp(-1i * 4 * pi * params.K_m ./ params.c^2 .* (1 - D./D_ref) .* (r./D - params.r_ref./D).^2);
end
% Perform azimuth compression and residual phase removal
rd_data_new = rd_data_new .* params.exp1 .* params.exp5;

% Display data in RD domain after azimuth processing
if params.showfig
    figure;
    imagesc(k_x, r, real(rd_data_new));
    title('Real Part of Range Doppler Data After Azimuth Processing');
    xlabel('Lateral Frequency (1/m)');
    ylabel('Range (m)');
    colorbar;
end

% Azimuth IFFT
if params.lat_upsample > 1
    zero_pad = zeros(nT, round(nX_FFT * (params.lat_upsample - 1) / 2), 'single');
    rd_data_new = cat(2, zero_pad, rd_data_new, zero_pad);
end
rd_data_new = ifftshift(rd_data_new, 2);  % Shift 0 index back to beginning
foc_data = ifftshift(ifft(rd_data_new, [], 2), 2);

% Remove zero padding
if mod(params.lat_upsample * (nX*pad_factor+nX), 2) ~= 0
    foc_data = foc_data(:, (params.lat_upsample * pad_length + 2):(end - params.lat_upsample * pad_length));
else
    foc_data = foc_data(:, (params.lat_upsample * pad_length + 1):(end - params.lat_upsample * pad_length));
end

% Adjust range axis
r_out = D_ref * r;

% Adjust x axis due to upsampling
if params.lat_upsample > 1
    x = (0:1:nX*params.lat_upsample-1) * dx/params.lat_upsample;
    x = x - mean(x);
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
    axis image;
end

end
