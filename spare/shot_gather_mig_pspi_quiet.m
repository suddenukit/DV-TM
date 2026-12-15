function img = shot_gather_mig_pspi_quiet(x, z, c_x_z, f, rxdata_f, txdata_f, aawin)
%SHOT_GATHER_MIG_PSPI_QUIET Phase-shift-plus-interpolation migration.
%
% Interface matches shot_gather_mig_splitstep_quiet.m. For each frequency
% and depth step, the wavefield is propagated with one or more reference
% velocities present in that depth row of c_x_z. The resulting reference
% wavefields are interpolated laterally according to local c_x_z.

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
            error('No finite reference speeds at z index %d.', z_idx);
        end

        rxCurrent = reshape(rx_singleFreq_x_z(z_idx, :, :), [nx, ns]);
        txCurrent = reshape(tx_singleFreq_x_z(z_idx, :, :), [nx, ns]);

        rxRefs = zeros(nx, ns, numel(refC));
        txRefs = zeros(nx, ns, numel(refC));
        for refIdx = 1:numel(refC)
            kz = sqrt((f(f_idx) / refC(refIdx)).^2 - kx.^2);
            H = exp(1i * 2 * pi * kz * dz);
            H(kz.^2 <= 0) = 0;
            H = repmat(H(:), [1, ns]);

            rxRefs(:, :, refIdx) = ift(H .* ft(rxCurrent));
            txRefs(:, :, refIdx) = ift(conj(H) .* ft(txCurrent));
        end

        if isscalar(refC)
            rxNext = rxRefs(:, :, 1);
            txNext = txRefs(:, :, 1);
        else
            rxNext = interpolate_reference_wavefields(refC, localC, rxRefs);
            txNext = interpolate_reference_wavefields(refC, localC, txRefs);
        end

        rx_singleFreq_x_z(z_idx+1, :, :) = reshape(rxNext, [1, nx, ns]);
        tx_singleFreq_x_z(z_idx+1, :, :) = reshape(txNext, [1, nx, ns]);
    end

    img = img + sum(tx_singleFreq_x_z .* conj(rx_singleFreq_x_z), 3);

    if mod(f_idx, progressStride) == 0 || f_idx == numel(f)
        fprintf('  PSPI migrated %d / %d frequencies, f = %.3f MHz\n', ...
            f_idx, numel(f), f(f_idx) / 1e6);
    end
end
end

function next = interpolate_reference_wavefields(refC, localC, refs)
% Interpolate complex reference wavefields at each lateral position.
nx = numel(localC);
ns = size(refs, 2);
next = zeros(nx, ns);

for ix = 1:nx
    cHere = min(max(localC(ix), refC(1)), refC(end));
    if any(cHere == refC)
        next(ix, :) = refs(ix, :, refC == cHere);
    else
        for shot = 1:ns
            next(ix, shot) = interp1(refC, squeeze(refs(ix, shot, :)), ...
                cHere, 'linear');
        end
    end
end
end
