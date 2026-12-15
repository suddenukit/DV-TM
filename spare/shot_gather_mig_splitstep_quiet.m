function img = shot_gather_mig_splitstep_quiet(x, z, c_x_z, f, rxdata_f, txdata_f, aawin)
%SHOT_GATHER_MIG_SPLITSTEP_QUIET Ali split-step shot-gather migration.
%
% This is algorithmically the same as
% Ali_DistributedAberrationCorrection/angular_spectrum_functions/shot_gather_mig.m
% but removes per-frequency plotting/movie capture for batch runs.

ns = size(txdata_f, 3);
assert(size(rxdata_f, 3) == ns, ...
    'Number of sources must equal to number of common-source gathers');
AAwin = repmat(aawin(:), [1, ns]);

ft = @(sig) fftshift(fft(AAwin .* sig, [], 1), 1);
ift = @(sig) AAwin .* ifft(ifftshift(sig, 1), [], 1);

dx = mean(diff(x));
nx = numel(x);
dz = mean(diff(z));
kx = mod(fftshift((0:nx-1) / (dx * nx)) + 1 / (2 * dx), ...
    1 / dx) - 1 / (2 * dx);

s_x_z = 1 ./ c_x_z;
s_z = mean(s_x_z, 2);
ds_x_z = s_x_z - repmat(s_z, [1, numel(x)]);

img = zeros(numel(z), numel(x));
progressStride = max(1, floor(numel(f) / 10));

for f_idx = 1:numel(f)
    rx_surface = squeeze(permute(rxdata_f(:, f_idx, :), [2, 1, 3]));
    tx_surface = squeeze(permute(txdata_f(:, f_idx, :), [2, 1, 3]));
    rx_singleFreq_x_z = zeros(numel(z), numel(x), ns);
    tx_singleFreq_x_z = zeros(numel(z), numel(x), ns);
    rx_singleFreq_x_z(1, :, :) = rx_surface;
    tx_singleFreq_x_z(1, :, :) = tx_surface;

    for z_idx = 1:numel(z)-1
        kz = sqrt((f(f_idx) * s_z(z_idx)).^2 - kx.^2);
        H = exp(1i * 2 * pi * kz * dz);
        H(kz.^2 <= 0) = 0;
        H = repmat(H(:), [1, ns]);

        dH = exp(1i * 2 * pi * f(f_idx) * ds_x_z(z_idx, :) * dz);
        dH = repmat(dH(:), [1, ns]);

        rx_singleFreq_x_z(z_idx+1, :, :) = dH .* ...
            ift(H .* ft(reshape(rx_singleFreq_x_z(z_idx, :, :), ...
            [numel(x), ns])));
        tx_singleFreq_x_z(z_idx+1, :, :) = conj(dH) .* ...
            ift(conj(H) .* ft(reshape(tx_singleFreq_x_z(z_idx, :, :), ...
            [numel(x), ns])));
    end

    img = img + sum(tx_singleFreq_x_z .* conj(rx_singleFreq_x_z), 3);

    if mod(f_idx, progressStride) == 0 || f_idx == numel(f)
        fprintf('  migrated %d / %d frequencies, f = %.3f MHz\n', ...
            f_idx, numel(f), f(f_idx) / 1e6);
    end
end
end
