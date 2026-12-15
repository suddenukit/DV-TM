function img = shot_gather_mig_nspsm_quiet(x, z, c_x_z, f, rxdata_f, txdata_f, aawin)
%SHOT_GATHER_MIG_NSPSM_QUIET Nonstationary phase-shift migration.
%
% Interface matches shot_gather_mig_splitstep_quiet.m. At each depth step,
% the propagation kernel depends on both output position x and spatial
% frequency kx:
%   G(x,kx) = exp(1i*2*pi*sqrt((f/c(x,z))^2 - kx^2)*dz).
%
% For a piecewise-constant speed map, this evaluates the nonstationary
% operator exactly by grouping lateral samples that share the same local
% speed. For a smoothly varying map, the number of unique speeds should be
% reduced before calling this function, or this direct grouping becomes slow.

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

img = zeros(numel(z), nx);
progressStride = max(1, floor(numel(f) / 10));

for f_idx = 1:numel(f)
    rx_singleFreq_x_z = zeros(numel(z), nx, ns);
    tx_singleFreq_x_z = zeros(numel(z), nx, ns);
    rx_singleFreq_x_z(1, :, :) = squeeze(permute(rxdata_f(:, f_idx, :), [2, 1, 3]));
    tx_singleFreq_x_z(1, :, :) = squeeze(permute(txdata_f(:, f_idx, :), [2, 1, 3]));

    for z_idx = 1:numel(z)-1
        localC = c_x_z(z_idx, :);
        refC = unique(localC(isfinite(localC)));
        refC = sort(refC(:).');
        if isempty(refC)
            error('No finite speeds at z index %d.', z_idx);
        end

        rxCurrent = reshape(rx_singleFreq_x_z(z_idx, :, :), [nx, ns]);
        txCurrent = reshape(tx_singleFreq_x_z(z_idx, :, :), [nx, ns]);
        rxSpectrum = ft(rxCurrent);
        txSpectrum = ft(txCurrent);

        rxNext = zeros(nx, ns);
        txNext = zeros(nx, ns);
        for refIdx = 1:numel(refC)
            rowMask = localC == refC(refIdx);
            if ~any(rowMask)
                continue;
            end

            kz = sqrt((f(f_idx) / refC(refIdx)).^2 - kx.^2);
            H = exp(1i * 2 * pi * kz * dz);
            H(kz.^2 <= 0) = 0;
            H = repmat(H(:), [1, ns]);

            % These full propagated fields provide the rows of the
            % nonstationary operator for all x that share refC(refIdx).
            rxProp = ift(H .* rxSpectrum);
            txProp = ift(conj(H) .* txSpectrum);

            rxNext(rowMask, :) = rxProp(rowMask, :);
            txNext(rowMask, :) = txProp(rowMask, :);
        end

        rx_singleFreq_x_z(z_idx+1, :, :) = reshape(rxNext, [1, nx, ns]);
        tx_singleFreq_x_z(z_idx+1, :, :) = reshape(txNext, [1, nx, ns]);
    end

    img = img + sum(tx_singleFreq_x_z .* conj(rx_singleFreq_x_z), 3);

    if mod(f_idx, progressStride) == 0 || f_idx == numel(f)
        fprintf('  NSPSM migrated %d / %d frequencies, f = %.3f MHz\n', ...
            f_idx, numel(f), f(f_idx) / 1e6);
    end
end
end
