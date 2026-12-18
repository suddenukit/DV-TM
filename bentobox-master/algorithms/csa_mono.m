function [foc_data, r_out, x] = csa_mono(t, rfdata, fs, f0, dx, varargin)
% Performs chirp scaling algorithm on monostatic RF data

% Inputs: 
% t                     - T x 1 vector of sample times for the RF signal
% rfdata                - T x N matrix of RF data 
% fs                    - scalar sampling frequency (Hz)
% f0                    - scalar center transmit frequency (Hz)
% dx                    - scalar element width, i.e. distance between adjacent aperture centers (m)
% Optional inputs, specified as keyword-argument pairs:      
% exp4                  - (bulkPhase) matrix of phases to multiply with signal to perform bulk RCMC - must match 2D frequency signal size to be used
% exp1                  - (azimuthPhase) matrix of phases to multiply with signal to perform azimuth matched filtering - must match RD signal size to be used
% La                    - scalar size of monostatic/individual moving aperture(m), used for azimuth matched filter window
% c                     - speed of sound (m/s)
% r_ref                 - Reference range (m) about which to migrate, set to mean range of RF by default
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
x = (0:1:nX-1)*dx;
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
lambda = params.c./f0;

% Perform IQ demodulation
[i_data, q_data] = iq_demod(rfdata, f0, fs);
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
pad_length = round(nX*pad_factor/2);
% Zero pad data in lateral direction to an even number
if mod(nX*pad_factor+nX,2) ~= 0
    baseband_data = [zeros(nT,pad_length+1), baseband_data, zeros(nT,pad_length)];
else
    baseband_data = [zeros(nT,pad_length), baseband_data, zeros(nT,pad_length)];
end
% Perform lateral FFT
nX_FFT = size(baseband_data, 2);  % Length of lateral FFT
rd_data = fft(fftshift(baseband_data,2),nX_FFT,2);  % 0 index is at beginning
rd_data = fftshift(rd_data, 2);  % Shift 0 index to middle

% Calculate axes ticks in RD domain
r = t .* params.c ./2; % Range axis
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
else  % If there is no time shift, keep the same t and r vectors
    t_shifted = t; 
    r_shifted = r; 
end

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
kx_ref = 0;  % Set reference lateral frequency as 0
D_ref = sqrt(1 - (params.c.*kx_ref./(2.*f0)).^2);
if isempty(params.exp4) || isempty(params.exp1)
    D = sqrt(1 - (params.c.*k_x./(2.*f0)).^2);
    if isempty(params.exp4)
        if isempty(params.r_ref)
            params.r_ref = mean(r_shifted);  % Set reference range as mean of range values
        end
        params.exp4 = exp(1i*4*pi / params.c .* (1./D - 1./D_ref) .* params.r_ref .* f);
    end
end
freq2_data = freq2_data .* params.exp4;  % Remove 4th exponential term from signal

% Display data after bulk RCMC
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
freq2_data = ifftshift(freq2_data, 1); % Undo fftshift so axial 0 index at top
rd_data_new = ifft(freq2_data, nT_FFT, 1);
% Revert time dimension back to original size
if t(1) >= 0
    rd_data_new = rd_data_new((length(t_shifted) - size(rd_data, 1) + 1):length(t_shifted), :);  % Remove zero padding and cut off times before the initial start time
else
    rd_data_new = [rd_data_new((end - size(rd_data,1) + length(t_shifted) + 1):end,:,:); rd_data_new(1:length(t_shifted),:,:) ];  % Moves the negative time data back to the top and then removes zero padding
end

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
% Apply azimuth matched filter
if isempty(params.exp1)
    params.exp1 = exp(1i * 4 * pi * f0 * r .* D ./ params.c); 
    params.exp1 = params.exp1 .* sinc(k_x*params.La);  % Apply window to matched filter
end
rd_data_new = rd_data_new .* params.exp1; 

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
rd_data_new = ifftshift(rd_data_new, 2);  % Shift 0 index back to beginning
foc_data = ifftshift(ifft(rd_data_new, nX_FFT, 2), 2);
% Remove zero padding
if mod(nX*pad_factor+nX,2) ~= 0
    foc_data = foc_data(:,pad_length+2:end-pad_length);
else
    foc_data = foc_data(:,pad_length+1:end-pad_length);
end

% Adjust range axis
r_out = D_ref * r;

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
