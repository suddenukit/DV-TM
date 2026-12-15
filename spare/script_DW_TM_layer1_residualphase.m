% Compare the original two warps with DW half-sum warp and residual correction.
% First layer only; original scripts/functions are not changed.
clear;
root = fileparts(mfilename('fullpath'));
file = fullfile(root,'data','DV14276-C_256_2V_PRF_600_5sec.mat');
frameNum = 192;
zErr = 2.04e-3;
xErr = -0.23e-3;
pipe_IR = 193.675e-3;
referenceCounts = [0 12 24 36]; % 0 = half-sum warp without residual phase
frequencyBand = [2 6]*1e6;
maxReceiveAngle = deg2rad(60);

acq = load(file,'P','Trans','Receive','TX');
[~,ia] = min(abs(acq.P.Theta));
assert(abs(acq.P.Theta(ia)) < 1e-12, 'A zero-angle acquisition is required.');
Nt = acq.Receive(1).endSample;
dt = 1/(acq.Receive(1).decimSampleRate*1e6);
fc = acq.Trans.frequency*1e6;
c1 = acq.P.SOS; % Keep c1=c0 so the nominal circular TX model is consistent.
standoff = acq.P.standoff*1e-3;
x = acq.Trans.ElementPos(:,1)'*1e-3;
dx = mean(diff(x));
Nx = numel(x);

% This acquisition is v7.3: read only one angle/frame through its cell reference.
fid = H5F.open(file);
did = H5D.open(fid,'/RcvData');
ref = H5D.read(did);
rid = H5R.dereference(did,'H5R_OBJECT',ref(:,1));
datasetPath = H5I.get_name(rid);
H5D.close(rid); H5D.close(did); H5F.close(fid);
rf = double(h5read(file,datasetPath,[(ia-1)*Nt+1 1 frameNum],[Nt Nx 1]));
rf = rf(:,acq.Trans.Connector);

% Use the same time-offset estimator as script_DW_TMa_LdL_misalignment.
% It may pick a front-wall echo instead of firing noise; inspect the printed t0.
layer1 = standoff + zErr;
nEarly = min(Nt,ceil(2*layer1/c1/dt));
envelope = abs(hilbert(rf(1:nEarly,[Nx/2 Nx/2+1]),2^nextpow2(nEarly+1)));
[~,peak] = max(envelope(1:nEarly,:),[],1);
t0_offset = dt*mean(peak);
fprintf('Frame %d, zero-angle index %d, c1=%.1f m/s, t0=%.3f us\n', ...
    frameNum,ia,c1,t0_offset*1e6);

NtFFT = 2^(nextpow2(Nt+1)+2);
NxFFT = 2^(nextpow2(Nx+1)+1);
[Kx,F] = meshgrid((-NxFFT/2:NxFFT/2-1)/(dx*NxFFT), ...
    (0:NtFFT/2-1)/(dt*NtFFT));
Df = fft(rf,NtFFT,1);
Df = Df(1:NtFFT/2,:).*exp(1i*2*pi*F(:,1)*t0_offset);
D = fftshift(fft(Df,NxFFT,2),2);
% Identical band/receive-angle support for every reconstruction.
bandWeight = zeros(size(F));
inside = F >= frequencyBand(1) & F <= frequencyBand(2);
bandWeight(inside) = sin(pi*(F(inside)-frequencyBand(1))/diff(frequencyBand)).^2;
D = D.*bandWeight.*(abs(c1*Kx) <= F*sin(maxReceiveAngle));
clear Df F Kx bandWeight inside;

p.cB = c1; p.c0 = c1; p.theta0 = 0;
p.dt = dt; p.dx = dx; p.Nx = Nx;
p.x_axis = x; p.xErr = xErr; p.zErr = zErr;
p.layer = layer1; p.zOffset = pipe_IR-layer1;
p.z_axis = (0:ceil((layer1+2*c1/fc)/(c1*dt/2)))'*(c1*dt/2);
p.Nz = numel(p.z_axis);
[p.Kx,p.F] = meshgrid((-NxFFT/2:NxFFT/2-1)/(dx*NxFFT), ...
    (0:NtFFT/2-1)/(dt*NtFFT));
frontDist = sqrt(pipe_IR^2-(x+xErr).^2)-p.zOffset;
p.zAdj = frontDist-layer1;

% Source location is fixed by nominal emission, NOT by standoff+zErr.
p.txSource = [0 -(pipe_IR-standoff)];
p.txReferenceDistance = min(hypot(x-p.txSource(1),p.txSource(2)));
modelDelay = (hypot(x-p.txSource(1),p.txSource(2))-p.txReferenceDistance)/c1;
actualDelay = acq.TX(ia).Delay(:)'/fc;
delayError = modelDelay-(actualDelay-min(actualDelay));
fprintf('TX virtual-source delay mismatch: max %.3f ns\n',max(abs(delayError))*1e9);

images = cell(1,numel(referenceCounts)+1);
names = {'Original TM + two warps'};
seconds = zeros(size(images));
% Resolve the root version explicitly; another copy exists in the estimator folder.
originalFolder = pwd;
cd(root);
folderCleanup = onCleanup(@() cd(originalFolder));
assert(strcmp(which('f_LayerTMa_BdB1'),fullfile(root,'f_LayerTMa_BdB1.m')));
tic;
images{1} = f_LayerTMa_BdB1(D,p);
seconds(1) = toc;
info = cell(size(referenceCounts));
for j = 1:numel(referenceCounts)
    p.numReferences = referenceCounts(j);
    tic;
    [images{j+1},info{j}] = f_LayerTMa_BdB1_DW(D,p);
    seconds(j+1) = toc;
    names{j+1} = sprintf('DW residual phase J=%d',referenceCounts(j));
end
names{2} = 'DW half-sum warp only';
clear folderCleanup;

frontROI = abs(p.z_axis-frontDist) <= 1e-3;
refImage = images{end};
relativeDifference = zeros(size(images));
for j = 1:numel(images)
    relativeDifference(j) = norm(images{j}(frontROI)-refImage(frontROI)) ...
        / max(norm(refImage(frontROI)),eps);
    fprintf('%-30s %6.2f s; front-ROI complex difference vs J36: %.4g\n', ...
        names{j},seconds(j),relativeDifference(j));
end

fig = figure('Position',[50 50 1450 750]);
tiledlayout(2,3,'TileSpacing','compact');
for j = 1:numel(images)
    nexttile;
    env = abs(images{j});
    scale = max(env(frontROI));
    imagesc(x*1e3,p.z_axis*1e3,20*log10(max(env/max(scale,eps),1e-6)));
    axis image; set(gca,'YDir','reverse'); clim([-40 0]);
    colormap gray; colorbar; hold on;
    plot(x*1e3,frontDist*1e3,'r:');
    xlabel('x (mm)'); ylabel('z (mm)');
    title(sprintf('%s (%.1f s)',names{j},seconds(j)));
end
sgtitle(sprintf('Zero-angle layer 1; frame %d; identical %.0f-%.0f MHz support', ...
    frameNum,frequencyBand/1e6));
outDir = fullfile(root,'output','dw_tm_layer1');
if ~exist(outDir,'dir'), mkdir(outDir); end
exportgraphics(fig,fullfile(outDir,'comparison.png'),'Resolution',150);
save(fullfile(outDir,'comparison.mat'),'images','names','seconds','relativeDifference', ...
    'info','p','frontDist','t0_offset','frameNum','frequencyBand','maxReceiveAngle','delayError');
fprintf('Saved comparison to %s\n',outDir);
