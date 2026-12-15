function [foc_data, range_axes, m] = rda_multi_cog(t, signal, fs, f0, La, rxAptPos, txAptPos, varargin)

%
% rda_multi_cog - beamforming multistatic data from 1-D aperture using RDA w/ common offset gathers
%
% For 1-D arrays only, assuming even Tx/Rx element spacing
%
% INPUTS:
% t                  - T x 1 vector containing sample times for the signal matrix
% signal             - T x N x N matrix containing complete SA data
% fs                 - temporal sampling frequency (scalar)
% f0                 - center transmit frequency (scalar)
% La                 - size of the monostatic (moving) aperture [m]
% rxAptPos           - N x 3 array w/ Rx element locations  [m]
% txAptPos           - N x 3 array w/ Tx element locations [m]
%                            
% c                  - speed of sounds [m/s]; default 1540 m/s
% IQ                 - IQ flag: 0 (RF data input) or 1 (baseband IQ data input)
%
% OUTPUT:
% foc_data   - T x N vector with interpolated (RF) data points
% range_axes - T x 1 range vector for output samples 
% m          - N x 1 vector of column positions in the reconstructed image
%
%
% written by Marko Jakovljevic
% last updated on 10/26/2026
%

% check for inputs
switch nargin
    case 7
        c = 1540;
        IQ = 0;
    case 8
        c = varargin{1};
        IQ = 0;
    case 9
        c = varargin{1};
        IQ =  varargin{2};
    otherwise
        error('Improper argument list');
end

[nT, nX, ~] = size(signal);
if nT~=length(t)
    error('Time vector must match the first dimension of the input RF data.')
end

lambda = c/f0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOOP THROUGH THE DIAGONALS %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rd_filtered_cum = 0;
for jj = 1:nX-2

    % disp(['Processing diagonal #' num2str(jj-1)])
    
    % extract a subset with specified offset h
    diag_no = jj-1;
    sch_data_diag = zeros(nT,nX-diag_no);
    
    m_array = zeros(nX-diag_no,3);
    h_array = zeros(nX-diag_no,3);
    for ii=1:nX-diag_no
    
        rx_id = ii;
        tx_id = ii+diag_no;
    
        % average traces following acoustic reciprocity
        sch_data_diag(:,ii) = signal(:,rx_id,tx_id) + signal(:,tx_id,rx_id);
    
        m_array(ii,:) = (rxAptPos(rx_id,:) + txAptPos(tx_id,:)) / 2;
        h_array(ii,:) = abs((rxAptPos(rx_id,:) - txAptPos(tx_id,:))) / 2;    
    end
    
    h = mean(h_array);
    h = h(1);
    
    dm = mean(diff(m_array,1));
    dm = dm(1);
    
    nX_diag = size(sch_data_diag,2);
    
    %%%%%%%%%%%%%%%%%%%%%
    % I-Q DEMODULATION %%
    %%%%%%%%%%%%%%%%%%%%%
    if ~IQ
        f_demod = f0;
        [i_data, q_data] = iq_demod(sch_data_diag, f_demod, fs);
        baseband_data = i_data + 1i*q_data;
    else
        baseband_data = sch_data_diag;
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%
    % RANGE DOPPLER DOMAIN %%
    %%%%%%%%%%%%%%%%%%%%%%%%%
    pad_length_min = 36;
    pad_length = floor((2*pad_length_min + nX - nX_diag)/2);
    
    if mod(2*pad_length+nX_diag,2) ~= 0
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

    % --- Replace zero-range with tiny value to avoid singularity ---
    range_axes(range_axes == 0) = eps;
    t_valid = t;  % keep all rows

    k_m = (-nX_FFT/2:nX_FFT/2-1) * 1/dm/(nX_FFT);
    
    % remove evanescent parts
    isevanescent = (1 - (k_m*lambda/2).^2 < 0);
    isnotev = find(~isevanescent);
    
    real_rd(:,isevanescent) = 0;
    imag_rd(:,isevanescent) = 0;
    
    range_h_corrected = sqrt(range_axes.^2 + h.^2);
    Ka = 2/lambda * (range_axes .^2 ./ range_h_corrected .^3)';

    r_ad = repmat(2*range_h_corrected',1,nX_FFT) + bsxfun(@times, lambda./Ka/2, k_m.^2);
    
    foc_rd_real = zeros(length(range_axes),nX_FFT);
    foc_rd_imag = zeros(size(foc_rd_real));
    
    x_vec = 1:size(real_rd(:,isnotev),2); % for parallelizing 1-D interpolation
    x_mtx = repmat(x_vec,size(r_ad,1),1);
    
    foc_rd_real(:,isnotev) = interp2(x_vec, t_valid, real_rd(:,isnotev), ...
        x_mtx, r_ad(:,isnotev)/c, 'linear', 0);
    foc_rd_imag(:,isnotev) = interp2(x_vec, t_valid, imag_rd(:,isnotev), ...
        x_mtx, r_ad(:,isnotev)/c, 'linear', 0);
    
    rd_migrated = foc_rd_real + 1i*foc_rd_imag;
    
    %%%%%%%%%%%%%%%%%%%
    % MATCHED FILTER %%
    %%%%%%%%%%%%%%%%%%%
    azimuth_phi = -2/lambda*r_ad + bsxfun(@times, 1./(Ka/2), k_m.^2);
    azimuth_response = exp(1i*pi*azimuth_phi);
    
    % window the frequency response
    azimuth_response = bsxfun(@times,azimuth_response,sinc(k_m*La));
    
    matched_filter = conj(azimuth_response);
    rd_filtered = rd_migrated .* matched_filter;
    
    rd_filtered_cum = rd_filtered_cum + rd_filtered;
end

%%%%%%%%%
% IFFT %%
%%%%%%%%%
zero_pad = zeros(nT,round(nX_FFT/2),'single');  % stays consistent
rd_filtered_cum = cat(2,zero_pad, rd_filtered_cum, zero_pad);
foc_data = fftshift(ifft(ifftshift(rd_filtered_cum,2),[],2),2);

% change back coordinates
if mod(2*(pad_length_min*2+nX),2) ~= 0
    foc_data = foc_data(:,2*pad_length_min+2:end-2*pad_length_min);
else
    foc_data = foc_data(:,2*pad_length_min+1:end-2*pad_length_min);
end

if any(isnan(foc_data(:)))
    warning('rda_multi_cog:NaN','NaNs detected in the beamformed data.');
end

m = (0:1:size(foc_data,2)-1)*dm/2;
m = m - mean(m);

return
