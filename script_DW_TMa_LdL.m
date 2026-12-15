%close all;
clear all;
clc;

DV_303_Sample.cL = 5640;                % longitudinal speed of sound [m/s]
DV_303_Sample.cT = 3120;                % transverse speed of sound [m/s]
DV_303_Sample.IR = 193.675*1e-3;        % pipe inner radius (front wall) [m]
DV_303_Sample.OR = 203.200*1e-3;        % pipe outer radius (back wall) [m]
DV_303_Sample.crack_present = true;     % crack presence (true/false)
%% Load workspace variables
frameStep = 5;
pathID = 'data/';
fileID = 'DV14276-C_256_2V_PRF_600_5sec'; ID = 'DV14276'; frameStart = 142 + frameStep; frameEnd = 241 - frameStep; zErr = 0; xErr = 0; 
%fileID = 'DV15011-A_256_5V_PRF_600_4sec'; ID = 'DV15011'; frameStart = 120 + frameStep; frameEnd = 219 - frameStep; zErr = -0.11e-3; xErr = -0.72e-3; 
%fileID = 'DV15013-A_256_5V_PRF_600_4sec'; ID = 'DV15013'; frameStart = 116 + frameStep; frameEnd = 215 - frameStep; zErr = -0.06e-3; xErr = -2.09e-3; 
%fileID = 'DV15143A_2V_PRF_600_4sec'; ID = 'DV15143'; frameStart = 270 + frameStep; frameEnd = 369 - frameStep; zErr = -0.33e-3; xErr = 3.83e-3; 
frameMid = round((frameStart+frameEnd)/2);
% fileID = 'DV15390-C_256_2V_PRF_600_5sec'; ID = 'DV15390'; frameMid = 238;

% load([rootID pathID fileID '.mat']);
load([pathID fileID '.mat']);
pipe_IR = DV_303_Sample.IR;
pipe_OR = DV_303_Sample.OR;

% standoff/pipe_OD,pipe_ID - size of layer1/layer2 [m]
% dx/dy - simulation axial/lateral spacing [m]
% dt - simulation sampling period [s]
% array_f - transmit pulse frequency [Hz]
% array_pitch - transducer array pitch [m]
% incidence_angle - transmitted divergent wave angle(s) [deg]
% c0 - reference speed of sound for transmit angle(s) [m/s]
% channel_data - simulated RF channel data
% zOffset - distance from pipe center to transducer

standoff = P.standoff * 1e-3; 

pipe_ID = 2 * pipe_IR;
pipe_OD = 2 * pipe_OR;
crack_present = DV_303_Sample.crack_present;

c0 = P.SOS; 
array_f = Trans.frequency;

TXangles = P.Theta;                     % transmit angles [rad]
Na = numel(TXangles);                   % number of angles per frame

ia = (1+Na)/2;     % Index of 0 angle transmission 
incidence_angle = TXangles(ia);

zOffset = pipe_IR - standoff; 


%% Define imaged medium

layer1 = standoff;              % 20-mm distance from probe to surface [m]
layer2 = (pipe_OD-pipe_ID)/2;   % steel pipe (immersed in water) [m]

c1 = c0;      % speed of sound (SoS) in water [m/s]
c2L = DV_303_Sample.cL;                 % nominal longitudinal SoS in steel
c2T = DV_303_Sample.cT;                 % nominal transverse SoS in steel

c2 = c2L;       % using L mode


% % crack coordinates [m]
% if crack_present
%     crack_x = (crack_coords(:,2) - transducer_ref(2));
%     crack_z = (crack_coords(:,1) - transducer_ref(1));
% end


%% Get acquisition parameters and channel data

% corrected transmit angle [rad]
theta = asin(c1/c0*sin(incidence_angle));

fc = Trans.frequency*1e6;               % transmit pulse frequency [Hz]

Nt = Receive(1).endSample;              % number of samples per channel
fd = Receive(1).demodFrequency*1e6;     % demodulation frequency [Hz]
fs = Receive(1).decimSampleRate*1e6;    % sampling frequency [Hz]
dt = 1/fs;

Nf = size(RcvData{1},3);
muxInd = Trans.Connector;
Nx = numel(Trans.ElementPos(:,1));
channel_data = zeros(Nt,Nx,Na,Nf,'int16');
for frameNum = 1:Nf
    for ia = (1+Na)/2
        channel_data(:,:,ia,frameNum) = ...
            squeeze(RcvData{1}((1:Nt)+(ia-1)*Nt,muxInd,frameNum));
    end
end
frameNum = frameMid;
RFdata = squeeze(channel_data(:,:,ia,frameNum));
[Nt,~] = size(RFdata);                 % number of samples/channels

dx = Trans.spacingMm*1e-3;              % element spacing [m]
x_axis = dx*(0:(Nx-1)).';
x_axis = x_axis - x_axis(end)/2;        % zero-midpoint lateral axis [m]

t_axis = dt*(0:(Nt-1));                 % time axis [s]


% temporal sample range for layer1
tIndRange = (1:ceil(2*layer1/c1/dt));    
tNum = numel(tIndRange);

% get tx delays
TXdelays = zeros(Nx,Na);
for ia = 1:Na
    TXdelays(:,ia) = TX(ia).Delay/fc;   % TX delays [s]      
end
tx_delays = TXdelays(:,(1+Na)/2);

% reconstruction parameters
params.Nt = Nt;
params.Nx = Nx;
params.dt = dt;
params.dx = dx;
params.t_axis = t_axis;
params.x_axis = x_axis;
params.zErr = zErr;
params.xErr = xErr;


%% Define depth axes for layer1 and layer2

dz1 = c1*dt/2;
Nz1 = round(layer1/dz1);
z1_axis = dz1*(0:(Nz1-1));      % depth axis for layer1 [m]

dz2 = c2*dt/2;
Nz2 = round(layer2/dz2);
z2_axis = dz2*(0:(Nz2-1));      % depth axis for layer2 [m]

Nz2X = 2*Nz2;                   % use double size to explore results
z2X_axis = dz2*(0:(Nz2X-1));    % extended depth axis for layer2 [m]


%% Determine frontwall and backwall boundaries

frontDist = sqrt(pipe_ID^2/4 - x_axis.^2) - zOffset;
backDist = sqrt(pipe_OD^2/4 - x_axis.^2) - zOffset - layer1;

zAdj1 = frontDist - layer1;             % frontwall depth adjustment [m]
zAdj2 = backDist - layer2;              % backwall depth adjustment [m]


%% Define Fourier grid

NtFFT = pow2(nextpow2(Nt+1)+2);         % 4X extra padding
NxFFT = pow2(nextpow2(Nx+1)+1);         % 2X extra padding

Kx0 = (-NxFFT/2:NxFFT/2-1)/dx/NxFFT;	%-- spatial frequencies
F0 = (0:NtFFT/2-1)/dt/NtFFT;        	%-- positive temporal frequencies
% NOTE: NtFFT/2+1 bin discarded (to be filled with zeros during inversion)

[Kx,F] = meshgrid(Kx0,F0);              %-- Cartesian spectral grid


params.NxFFT = NxFFT;
params.NtFFT = NtFFT;
params.F = F;
params.Kx = Kx;


%% Beamform using TM migration

fprintf('Processing angle = %.3f deg\n',rad2deg(theta));

D_t_x = RFdata(1:Nt,:);         % 2D channel data to process


% center DW origin at probe's midpoint
leftEnv = abs(hilbert(D_t_x(tIndRange,Nx/2),pow2(nextpow2(tNum+1))));
leftEnv = leftEnv(1:tNum,:);
[~,leftPeak] = max(leftEnv);
rightEnv = abs(hilbert(D_t_x(tIndRange,Nx/2+1),pow2(nextpow2(tNum+1))));
rightEnv = rightEnv(1:tNum,:);
[~,rightPeak] = max(rightEnv);
t0_offset = dt*(leftPeak+rightPeak)/2;


% Create F-x filter for DW angle compensation
%tShiftMig = tx_delays + t0_offset;
tShiftMig = x_axis*sin(theta)/c1 + t0_offset;
Filter_F_x = zeros(NtFFT/2,Nx);
for ix = 1:Nx
    Filter_F_x(:,ix) = exp(1i*2*pi*tShiftMig(ix)*F0');
end


% Compute 2D spectrum of RF channel data
D_F_x = fft(D_t_x,NtFFT,1);
D_F_x = D_F_x(1:NtFFT/2,:);         % extract positive-F spectrum

D_F_x = D_F_x.*Filter_F_x;          % apply F-x filter

D_F_Kx = fft(D_F_x,NxFFT,2);
D_F_Kx = fftshift(D_F_Kx,2);        % shift zero-Kx to center


% Reconstruct within layer1 (water)
params.theta0 = theta;              % incidence angle
params.layer = layer1;              % current layer size
params.c0 = c1;                     % preceeding layer's SoS
params.cB = c1;                     % current layer's SoS (base mode)
params.zAdj = zAdj1;                % depth adjustment
params.zOffset = zOffset;           % zero-depth offset
params.z_axis = z1_axis;            % current layer depth axis
params.Nz = Nz1;

[IQdata1,D_F_Kx,params] = f_LayerTMa_BdB1(D_F_Kx,params);


% Reconstruct within layer2 (steel)
params.theta0 = params.theta;       % incidence angle
params.layer = layer2;              % current layer size
params.c0 = c1;                     % preceeding layer's SoS
params.cB = c2;                     % current layer's SoS (base mode)
params.zAdj = zAdj1;                % depth adjustment
params.zOffset = zOffset + layer1;  % zero-depth offset
params.z_axis = z2X_axis;           % current layer depth axis
params.Nz = Nz2X;

[IQdata2X,~,params] = f_LayerTMa_BdB2(D_F_Kx,params);



%% Display image of channel data

chEnv = abs(hilbert(D_t_x));
chEnv = chEnv/max(chEnv(:));

% figure('Position',[50,50,1200,800]);
% imagesc(x_axis*1e3,t_axis*1e3,chEnv);
% caxis([0 0.1]); colormap jet; colorbar; grid on; 
% xlabel('x (mm)'); ylabel('t (ms)');
% title(sprintf('Envelope of IQ Channel Data\n'));
% saveas(gcf,sprintf('simPipeDW_channel_env.fig'));


%% Compute final envelopes and B-mode data

env1 = abs(IQdata1);            % layer1 envelope
env1 = env1/max(env1(:));       % normalized envelope
bmode1 = 20*log10(env1);        % B-mode image data

env2X = abs(IQdata2X);          % layer2 envelope (extended)
env2X = env2X/max(env2X(:));    % normalized envelope (extended)
bmode2X = 20*log10(env2X);      % B-mode image data (extended)
% NOTE: Depth axis of layer2 is extended by the factor of 2X

IQdata2 = IQdata2X(1:Nz2,:);
env2 = env2X(1:Nz2,:);
bmode2 = bmode2X(1:Nz2,:);


fprintf('Done.\n');


% B-mode images (2D)
% figure('Position',[50,200,1200,700]); 
% 
% subplot(2,1,1);
% imagesc(x_axis*1e3,z1_axis*1e3,bmode1);
% caxis([-40 0]); colormap jet; axis image; grid on; colorbar;
% xlabel('x (mm)','FontSize',14,'FontWeight','bold'); 
% ylabel('z (mm)','FontSize',14,'FontWeight','bold');
% title(sprintf('B-Mode Image 1\n'),'FontSize',14,'FontWeight','bold');
% hold on;
% plot(x_axis*1e3,frontDist*1e3,'w:','LineWidth',2);
% hold off;
% 
% subplot(2,1,2);
% imagesc(x_axis*1e3,(layer1+z2X_axis)*1e3,bmode2X);
% caxis([-40 0]); colormap jet; axis image; grid on; colorbar;
% xlabel('x (mm)','FontSize',14,'FontWeight','bold');
% ylabel('z (mm)','FontSize',14,'FontWeight','bold');
% title(sprintf('B-Mode Image 2\n'),'FontSize',14,'FontWeight','bold');
% hold on;
% plot(x_axis*1e3,(layer1+backDist)*1e3,'w:','LineWidth',2);
% % if crack_present
% %     line(crack_x*1e3,crack_z*1e3,'Color','w','LineWidth',1);
% % end
% hold off;
% 
% saveas(gcf,'simPipeDW_bmode_LdL.fig');


% Normalized envelope (2D)
figure('Position',[50,200,1200,700]); 

subplot(2,1,1);
imagesc(x_axis*1e3,z1_axis*1e3,env1);
caxis([0 0.5]); colormap(gca,"hot"); axis image; grid on; colorbar;
xlabel('x (mm)','FontSize',14,'FontWeight','bold'); 
ylabel('z (mm)','FontSize',14,'FontWeight','bold');
title(sprintf('Normalized Envelope 1\n'),'FontSize',14,'FontWeight','bold');
hold on;
plot(x_axis*1e3,frontDist*1e3,'w:','LineWidth',2);
hold off;

subplot(2,1,2);
imagesc(x_axis*1e3,(layer1+z2X_axis)*1e3,env2X);
caxis([0 0.5]); colormap(gca,"hot"); axis image; grid on; colorbar;
xlabel('x (mm)','FontSize',14,'FontWeight','bold'); 
ylabel('z (mm)','FontSize',14,'FontWeight','bold');
title(sprintf('Normalized Envelope 2\n'),'FontSize',14,'FontWeight','bold');
hold on;
plot(x_axis*1e3,(layer1+backDist)*1e3,'w:','LineWidth',2);
% if crack_present
%     line(crack_x*1e3,crack_z*1e3,'Color','w','LineWidth',1);
% end
hold off;

saveas(gcf,'simPipeDW_env_LdL.fig');

