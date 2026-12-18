%
% Demonstrates the effects of temporal-frequency binning with multistatic RDA.
%

% set paths
clear all
addpath(genpath('../'))

%%
%%%%%%%%%%%%%%%%%%%%%
% GENERATE THE DATA %
%%%%%%%%%%%%%%%%%%%%%

run genFieldIIData

%%
%%%%%%%%%%%%%%%
% RDA images %%
%%%%%%%%%%%%%%%

bins_array = [1 3 10]; % number of temporal freq. bins at each iteration
no_iter = length(bins_array);

clim = [-50 0];
figure('PaperPositionMode', 'auto');

for jj = 1:no_iter
    
    disp(['Processing using  ' num2str(bins_array(jj)) ' bins'])

    N_bins = bins_array(jj); % number of frequency bands
    n_taps = 5; % IIR filter design
    fbwd = 1;
    f_cutoff_upper = (f0 * (1 + 0.5*fbwd)) / (fs/2);
    f_cutoff_lower = (f0 * (1 - 0.5*fbwd)) / (fs/2);
    freq_edges = linspace(f_cutoff_lower,f_cutoff_upper,N_bins+1);

    % Beamforming
    foc_rda = 0;
    tic
    for ii = 1:N_bins

        f_cutoff = [freq_edges(ii) freq_edges(ii+1)];
        [b,a] = butter(n_taps,f_cutoff,'bandpass');

        % multistatic
        signal_filt = filtfilt(b,a,reshape(full_sch_data,size(full_sch_data,1),[]));
        signal_filt = reshape(signal_filt,[size(scat,1), N_elements, N_elements]);

        f0_bin = mean(f_cutoff) * fs/2;
        disp(['RDA for center frequency of ' num2str(f0_bin*1e-6) ' MHz'])
        [foc_tmp, t, x_rda] = rda_multi(time, signal_filt, fs, f0_bin, width, pitch, pitch, c);
        foc_rda = foc_rda + real(foc_tmp);

    end
    toc

    axspan_rda = t*c/2;

    %%%%%%%%%%%%
    % B-modes %%
    %%%%%%%%%%%%
    env_rda = abs(hilbert(foc_rda));
    env_rda = env_rda/max(env_rda(:));

    % RDA
    ncols = size(env_rda,2);
    original_spacing = linspace(0,1,ncols);
    upsampled_spacing = linspace(0,1,ncols*4);
    env_rda_interp = (interp1(original_spacing,env_rda',upsampled_spacing))';
    x_us_rda = (interp1(original_spacing,x_rda',upsampled_spacing))';
    
    if jj==1
        hold on
        line([-8,-3]*1e-3,[43,43]*1e-3, 'LineWidth',1,'Color', [0.9 0.9 0.9])
    end 

    subplot(1,no_iter,jj);
    imagesc(x_us_rda, axspan_rda, db(env_rda_interp));
    axis image; axis off;
    colormap(gray); caxis(clim)
    title(['RDA w/ ' num2str(bins_array(jj)) ' freq bin(s)'])

end

%%
%%%%%%%%%%%%
% spectra %%
%%%%%%%%%%%%

% full spectrum
signal_mean = mean(mean(full_sch_data,2),3);
freq_plot = fftshift(fft(signal_mean));
nT_FFT = length(freq_plot);
spectrum_mag = abs(freq_plot);
max_val = max(spectrum_mag); spectrum_mag = spectrum_mag/max_val;
freq_axis = [-nT_FFT/2:nT_FFT/2-1] * fs/(nT_FFT);

figure; plot(freq_axis,spectrum_mag);
axis tight; grid on; hold on
xlim([0 2*f0])
xlabel('Freq (Hz)'); title('Signal spectra')

N_bins = bins_array(2);
freq_edges = linspace(f_cutoff_lower,f_cutoff_upper,N_bins+1);

% plotting sub-bands
for ii = 1:N_bins

    f_cutoff = [freq_edges(ii) freq_edges(ii+1)];
    [b,a] = butter(n_taps,f_cutoff,'bandpass');

    signal_plot = filtfilt(b,a,signal_mean);
    freq_plot = fftshift(fft(signal_plot));
    spectrum_mag = abs(freq_plot);
    spectrum_mag = spectrum_mag/max_val;
    
    plot(freq_axis,spectrum_mag);
    
end

legend_str = strings(1,N_bins+1);
legend_str(1) = 'Full spectrum';
for ii=2:N_bins+1
legend_str(ii) = ['bin #' num2str(ii-1)];
end
legend(legend_str)
title(['Frequency spectra for ' num2str(N_bins) '-bin example'])
