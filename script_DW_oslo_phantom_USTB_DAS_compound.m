clear;
rootID = fileparts(mfilename('fullpath'));
addpath(fullfile(rootID,'USTB'));
channel_data = uff.read_object(fullfile(rootID,'data','L7_DW_TheGB.uff'),'/channel_data');
channel_data.N_frames = 1;
assert(channel_data.N_waves == 25,'Expected 25 DW transmits.');
for seq = 1:channel_data.N_waves
    channel_data.sequence(seq).sound_speed = channel_data.sound_speed;
end

scan = uff.linear_scan();
scan.x_axis = linspace(channel_data.probe.x(1),channel_data.probe.x(end),512).';
scan.z_axis = linspace(3e-3,50e-3,512).';
mid = midprocess.das();
mid.dimension = dimension.receive;
mid.channel_data = channel_data;
mid.scan = scan;
mid.transmit_apodization.window = uff.window.none;
mid.transmit_apodization.f_number = 1.7;
mid.receive_apodization.window = uff.window.hamming;
mid.receive_apodization.f_number = 1.7;
singleTx = mid.go();
assert(size(singleTx.data,3) == 25);
cc = postprocess.coherent_compounding();
cc.input = singleTx;
compounded = cc.go();

x_axis = scan.x_axis;
z_axis = scan.z_axis;
IQdata = reshape(compounded.data,numel(z_axis),numel(x_axis));
assert(all(isfinite(IQdata(:))) && any(IQdata(:)));
bmode = compounded.get_image('log');
outDir = fullfile(rootID,'output','oslo_phantom');
if ~isfolder(outDir), mkdir(outDir); end
outBase = fullfile(outDir,'oslo_USTB_DAS_25DW');
save([outBase '.mat'],'IQdata','bmode','x_axis','z_axis');
fig = figure('Name','Oslo phantom: USTB DAS');
imagesc(x_axis*1e3,z_axis*1e3,bmode,[-60 0]);
axis image; colormap gray; colorbar;
xlabel('x (mm)'); ylabel('z (mm)'); title('USTB DAS: 25 DW coherent compound');
savefig(fig,[outBase '.fig']);

%% %% Evaluate quality metrics
M = measureOsloIQ(abs(IQdata), x_axis, z_axis);
disp(M.contrast);
disp(M.points);

%% Mark metric ROIs on the DAS image
fig.Visible = 'on';             
ax = fig.CurrentAxes;
hold(ax,'on');
% CR / CNR / gCNR
a = linspace(0,2*pi,181);
r = 2.5;
hTarget = plot(ax,-11.1+r*cos(a),37.8+r*sin(a),'r-','LineWidth',1.5);
hBg     = plot(ax,  5.0+r*cos(a),37.8+r*sin(a),'c-','LineWidth',1.5);

% FWHM
centers = [-12.7  5.5; -6.85 6.40; -0.7  7.4; -0.7 20.0; -0.9 38.1];
halfBox = [1.5 0.9];

for j = 1:size(centers,1)
    rectangle(ax,'Position',[centers(j,:)-halfBox, 2*halfBox], ...
        'EdgeColor','y','LineWidth',1);
    text(ax,centers(j,1)+halfBox(1)+0.2,centers(j,2),sprintf('P%d',j), ...
        'Color','y','FontWeight','bold');
end

hPeak = plot(ax,M.points.PeakX_mm,M.points.PeakZ_mm,'y+', ...
    'MarkerSize',8,'LineWidth',1.3);
legend(ax,[hTarget,hBg,hPeak],{'Target ROI','Background ROI','Measured peak'}, ...
    'Location','southoutside','Orientation','horizontal');
title(ax,'USTB DAS: 25 DW, contrast ROIs and FWHM targets');
hold(ax,'off');

savefig(fig,[outBase '_ROIs.fig']);
exportgraphics(fig,[outBase '_ROIs.png'],'Resolution',200); 