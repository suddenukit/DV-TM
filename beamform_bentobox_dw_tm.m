function iq = beamform_bentobox_dw_tm(rf, t, x, z, c, txElements, txDelays, focus, sources)
% TM + warp for translated, unsteered diverging or focused transmissions.
% rf is time x global receive position x transmit (inactive channels are zero).
x = x(:);
z = z(:);
[nt,nx,ns] = size(rf);
assert(nt == numel(t) && nx == numel(x) && ns == size(sources,1));
assert(focus(3) ~= 0 && all(focus(1:2) == 0) && all(sources(:,2) == 0) ...
    && all(sources(:,3) == focus(3)), 'Expected unsteered sources at a common nonzero depth.');
dt = t(2)-t(1);
dx = x(2)-x(1);
nft = 2^(nextpow2(nt+1)+2);
nfx = 2^(nextpow2(nx+1)+1);
f = (0:nft/2-1).'/(dt*nft);
kx = (-nfx/2:nfx/2-1)/(dx*nfx);
[p.Kx,p.F] = meshgrid(kx,f);
p.dt = dt; p.Nx = nx; p.Nz = numel(z);
p.x_axis = x; p.z_axis = z;
p.theta0 = 0; p.c0 = c; p.cB = c; p.layer = 0;

% At each transmit element, the model must reproduce the programmed delay.
elementDistance = vecnorm(txElements-focus,2,2);
if focus(3) < 0
    % Diverging wave
    Cref = median(elementDistance-c*txDelays(:));
else
    % Focused wave
    Cref = median(elementDistance+c*txDelays(:));
end

[X,Z] = meshgrid(x,z);
iq = complex(zeros(size(Z)));
for ii = 1:ns
    xf = sources(ii,1);
    zf = sources(ii,3);
    R = hypot(X-xf,Z-zf);  
    if zf < 0
        % Diverging wave
        qTheta = R - Cref;    
    else
        % Focused wave
        qTheta = Cref + sign(Z-zf).*R;
        % Hybrid model near the focal plane
        % m = 0.5e-3;
        % idx = abs(Z-zf) <= m;
        % qTheta(idx) = Cref + Z(idx)-zf;
    end
    
    p.qTheta = qTheta;

    D = fft(rf(:,:,ii),nft,1);
    D = D(1:nft/2,:);  % t starts at zero in ptTargets_VS
    if t(1) ~= 0
        D = D .* exp(-1i*2*pi*f*t(1));
    end
    D = fftshift(fft(D,nfx,2),2);
    iq = iq + f_LayerTMa_BdB1_DW(D,p);
end
iq = iq/ns;
end
