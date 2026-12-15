clear;
clc;
rootID = fileparts(mfilename('fullpath'));
aliDir = fullfile(rootID,'FourierDomainBeamformer-main','FourierDomainBeamformer-main');
addpath(fullfile(aliDir,'beamforming_functions'));
S = load(fullfile(rootID,'data','L7_DW_TheGB.mat'));
scan = S.scan;
[nt,no_elements,nTx] = size(S.RFdata);
assert(nTx == 25 && mod(nt,2) == 0);
cbfm = double(scan.sound_speed);
fs = double(scan.sampling_frequency);
fTx = double(scan.center_frequency);
fBW = fTx;
lambda = cbfm/fTx;
xpos = double(S.probe.probe_geometry(:,1)).';
pitch = mean(diff(xpos));
angles = double(scan.polar_angles(:));
delay = double(scan.t0_delays);
apod = double(scan.tx_apodizations);
initialTimes = double(scan.initial_times(:));
assert(isequal(size(delay),size(apod),[nTx no_elements]));

Nx0 = 192;
upsamp_x = 2;
upsamp_z = 2;
x = (-(upsamp_x*Nx0-1)/2:(upsamp_x*Nx0-1)/2)*(pitch/upsamp_x);
dz = (lambda/2)/upsamp_z;
z = (0:ceil(50e-3/dz))*dz;
xmax = (max(abs(xpos))+max(abs(x)))/2;
aawin = 1./sqrt(1+(x/xmax).^50);

reconTimer = tic;
f = (fs/2)*(-1:2/nt:1-2/nt);
passband = (f >= fTx-fBW/2) & (f <= fTx+fBW/2) & (f > 0);
f = f(passband);
P_Tx_f = ones(size(f));
P_Rx_f = fftshift(fft(double(S.RFdata),nt,1),1);
P_Rx_f = P_Rx_f(passband,:,:) .* exp(-1i*2*pi*f(:).*reshape(initialTimes,1,1,[]));
rxdata_f = interp1(xpos,permute(P_Rx_f,[2,1,3]),x,'nearest',0);
txdata_f = zeros(numel(x),numel(f),nTx);
for tx_idx = 1:nTx
    apod_x = interp1(xpos,apod(tx_idx,:),x,'nearest',0);
    delayIdeal = interp1(xpos,delay(tx_idx,:),x,'nearest',0);
    txdata_f(:,:,tx_idx) = (apod_x'*P_Tx_f).*exp(-1i*2*pi*delayIdeal'*f);
end

img = complex(zeros(numel(z),numel(x)));
img_ticf = zeros(size(img));
for z_idx = 1:numel(z)
    if z_idx > 1
        [rxdata_f,txdata_f] = propagate(x,z(z_idx-1),z(z_idx),cbfm,f,rxdata_f,txdata_f,aawin);
    end
    perTx = sum(txdata_f.*conj(rxdata_f),2);
    img(z_idx,:) = sum(perTx,3).';
    denominator = sum(abs(perTx),3);
    denominator(denominator == 0) = 1;
    img_ticf(z_idx,:) = (abs(sum(perTx,3))./denominator).';
end
reconstructionTime = toc(reconTimer);

keepX = x >= xpos(1) & x <= xpos(end);
keepZ = z >= 3e-3 & z <= 50e-3;
x_axis = x(keepX);
z_axis = z(keepZ);
IQdata = img(keepZ,keepX);
ticf = img_ticf(keepZ,keepX);
env = abs(IQdata);
assert(all(isfinite(env(:))) && max(env(:)) > 0);
assert(all(isfinite(ticf(:))) && all(ticf(:) >= 0 & ticf(:) <= 1+1e-12));
bmode = 20*log10(max(env/max(env(:)),eps));
outDir = fullfile(rootID,'output','oslo_phantom');
if ~isfolder(outDir), mkdir(outDir); end
outBase = fullfile(outDir,'oslo_Ali_FullWaveRecon_25DW');
save([outBase '.mat'],'IQdata','ticf','bmode','x_axis','z_axis','angles','f','reconstructionTime');
fig = figure('Name','Oslo phantom: Ali full-wave reconstruction');
imagesc(x_axis*1e3,z_axis*1e3,bmode,[-60 0]);
axis image; colormap(gca,'gray'); colorbar; title('25 DW: unweighted (dB)');
xlabel('x (mm)'); ylabel('z (mm)');
savefig(fig,[outBase '.fig']);
fprintf('%d DW, %d frequencies, %d depth steps, %.2f s\n',nTx,numel(f),numel(z)-1,reconstructionTime);

%% Interpolate to the USTB DAS grid
refFile = fullfile(rootID,'output','oslo_phantom','oslo_USTB_DAS_25DW.mat');
D = load(refFile,'IQdata','x_axis','z_axis');

xDAS = double(D.x_axis(:));
zDAS = double(D.z_axis(:));
envDAS = abs(double(D.IQdata));

[XDAS,ZDAS] = meshgrid(xDAS,zDAS);
envFullWave = interp2(x_axis,z_axis,env,XDAS,ZDAS,'linear',0);
bmodeFullWave = interp2(x_axis,z_axis,bmode,XDAS,ZDAS,'linear',0);

%% Evaluate quality metrics
M = measureOsloIQ(envFullWave, xDAS, zDAS);
disp(M.contrast);
disp(M.points);
