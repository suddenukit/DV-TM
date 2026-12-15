% Metrics on the saved 25-DW Oslo reconstructions. ROI coordinates in mm.
clear;
root = fileparts(mfilename('fullpath'));
ustb = fullfile(root,'USTB');
addpath(ustb,fullfile(ustb,'sandbox','The_Generalized_Beamformer'));
base = fullfile(root,'output','oslo_phantom');
d = load(fullfile(base,'oslo_USTB_DAS_25DW.mat'));
a = load(fullfile(base,'oslo_Ali_FullWaveRecon_25DW.mat'));
t = load(fullfile(base,'oslo_methodI_compare.mat'));
names = ["USTB DAS";"TM apex";"PW-TM isoWarp";"Method I isoWarp";"Ali full-wave"];
xs = {d.x_axis,t.x,t.x,t.x,a.x_axis};
zs = {d.z_axis,t.z,t.z,t.z,a.z_axis};
imgs = {d.IQdata,t.IQ(:,:,1),t.IQ(:,:,2),t.IQ(:,:,3),a.IQdata};

% Chosen once on DAS, not optimized per method. First circle is bright.
target = [-11.1 37.8]; background = [5 37.8]; radius = 2.5;
points = [-12.7 5.5; -0.7 7.4; -0.7 20.0; -0.9 38.1];
halfBox = [1.5 0.9];
% Coarsest lateral and axial sample spacing among these reconstructions.
x = double(t.x(:)); x = x(abs(x)<=0.018);
z = double(d.z_axis(:)); z = z(z>=0.004 & z<=0.049);
[X,Z] = meshgrid(x,z);
valid = interp2(double(t.x),double(t.z),double(t.common),X,Z,'linear',0)>1-1e-10;
scan = uff.linear_scan(); scan.x_axis=x; scan.z_axis=z;
circles = hypot(X*1e3-target(1),Z*1e3-target(2))<radius | ...
          hypot(X*1e3-background(1),Z*1e3-background(2))<radius;
assert(all(valid(circles)),'Contrast ROIs extend outside shared warp support.');
n = numel(names); np = size(points,1);
quality = nan(n,4); widths = nan(np,n,4);
for m = 1:n
    xn = double(xs{m}(:)); zn = double(zs{m}(:));
    env = abs(double(imgs{m}));
    E = interp2(xn,zn,env,X,Z,'linear');
    assert(all(isfinite(E(:))),'Grid outside a reconstruction.');
    if m==1, ref=E; end
    cc=corrcoef(E(valid),ref(valid)); quality(m,4)=cc(1,2);
    E(~valid)=0;
    b=uff.beamformed_data(); b.scan=scan; b.data=E(:)/max(E(:));
    [quality(m,1),quality(m,2),quality(m,3)] = tools.measure_contrast_circles( ...
        b,target(1)/1e3,target(2)/1e3,background(1)/1e3,background(2)/1e3,radius/1e3,0);

    % FWHM on native envelope profiles, without degrading finer grids.
    for j=1:np
        ix=find(abs(xn*1e3-points(j,1))<=halfBox(1));
        iz=find(abs(zn*1e3-points(j,2))<=halfBox(2));
        patch=env(iz,ix);
        [~,k]=max(patch(:)); [r,col]=ind2sub(size(patch),k);
        widths(j,m,:)=[xn(ix(col))*1e3,zn(iz(r))*1e3, ...
            peakWidth(xn(ix)*1e3,patch(r,:)),peakWidth(zn(iz)*1e3,patch(:,col))];
    end
end
latOK=all(isfinite(widths(:,:,3)),2); axOK=all(isfinite(widths(:,:,4)),2);
fprintf('Matched targets for median widths: lateral %s; axial %s\n', ...
    mat2str(find(latOK).'),mat2str(find(axOK).'));
summary = table(names,quality(:,1),quality(:,2),quality(:,3),quality(:,4), ...
    median(widths(latOK,:,3),1).',median(widths(axOK,:,4),1).', ...
    'VariableNames',{'Method','CR_dB','CNR_power','gCNR','Envelope_r_DAS','MedianLat_mm','MedianAx_mm'});
pointMetrics = table(repelem(names,np),repmat((1:np)',n,1),'VariableNames',{'Method','Point'});
fields = {'PeakX_mm','PeakZ_mm','Lat6dB_mm','Ax6dB_mm'};
for k=1:4, pointMetrics.(fields{k})=reshape(widths(:,:,k),[],1); end
pointMetrics.PeakShiftFromDAS_mm=reshape(hypot(widths(:,:,1)-widths(:,1,1),widths(:,:,2)-widths(:,1,2)),[],1);
writetable(summary,fullfile(base,'oslo_metrics_summary.csv'));
writetable(pointMetrics,fullfile(base,'oslo_metrics_points.csv'));
disp(summary);
fig=figure('Name','Oslo metrics ROIs');
imagesc(x*1e3,z*1e3,20*log10(max(ref/max(ref(:)),eps)),[-60 0]);
axis image; colormap gray; hold on; xlabel('x (mm)'); ylabel('z (mm)');
title('DAS reference: target (red), background (cyan), point search boxes');
ang=linspace(0,2*pi,180);
plot(target(1)+radius*cos(ang),target(2)+radius*sin(ang),'r');
plot(background(1)+radius*cos(ang),background(2)+radius*sin(ang),'c');
for j=1:np
    rectangle('Position',[points(j,:)-halfBox,2*halfBox],'EdgeColor','y');
    text(points(j,1)+halfBox(1),points(j,2),num2str(j),'Color','y');
end
savefig(fig,fullfile(base,'oslo_metrics_ROIs.fig'));

function w=peakWidth(axisMM,v)
    % Isolate the contiguous main lobe before using the USTB -6 dB helper.
    v=v(:); [peak,k]=max(v); w=NaN;
    if peak<=0, return; end
    db=20*log10(max(v/peak,eps));
    l=find(db(1:k)<-6,1,'last'); r=k-1+find(db(k:end)<-6,1);
    if isempty(l)||isempty(r), return; end
    w=GPWC_compute_fwhm_6dB(axisMM(l:r),db(l:r));
end
