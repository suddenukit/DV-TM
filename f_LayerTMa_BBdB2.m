%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function: Alternative Temme-Mueller migration for one layer (half skip)
% Author: Daler Rakhmatov (daler@ece.uvic.ca), 19 May 2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ...
    [IQdata, D_F_Kx_ps, params] = f_LayerTMa_BBdB2(D_F_Kx, params)

theta0 = params.theta0;             % incidence angle [rad]
zAdj = params.zAdj;                 % depth adjustment [m]

layer = params.layer;               % current layer size [m]
c0 = params.c0;                     % preceeding layer's SoS [m/s]
cB = params.cB;                     % current layer's SoS (base mode) [m/s]
v = cB/2;                           % ERM velocity [m/s]

Kx = params.Kx;
F = params.F;

[NtFFT_half,NxFFT] = size(F);       % sizes of Kx and F should match

Nx = params.Nx;
x_axis = params.x_axis;

Nz = params.Nz;
z_axis = params.z_axis;
zOffset = params.zOffset;


% Find refraction angle
sinTheta = cB/c0*sin(theta0);
if abs(sinTheta) >= 1
    D_F_Kx_ps = D_F_Kx;
    IQdata = zeros(Nz,Nx);
    fprintf('\nERROR: Refraction angle is out of bounds...\n\n');
    return;
end
theta = asin(sinTheta);     % refraction angle between -pi/2 and +pi/2

params.theta = theta;


%% Adjust input spectrum for curved boundary

D_F_Kx = ifftshift(D_F_Kx,2);           % undo shift zero-Kx to center
D_F_x = ifft(D_F_Kx,NxFFT,2);
D_F_x = D_F_x(:,1:Nx);

% delay compensation + extra travel time (half-skip)
tShift = zAdj/c0 + 2*layer*cos(theta)/cB;
for ix = 1:Nx
    D_F_x(:,ix) = D_F_x(:,ix).*exp(1i*2*pi*tShift(ix)*F(:,1));
    % NOTE: All columns of F are identical (using the first column here)
end

D_F_Kx = fft(D_F_x,NxFFT,2);
D_F_Kx = fftshift(D_F_Kx,2);            % shift zero-Kx to center


%% Reconstruct layer's image

sinTheta = sin(theta);
cosTheta = cos(theta);

S = 1 - (cB*Kx./F - sinTheta).^2;
S(isnan(S)) = 0;
S(S<0) = 0;

Kz = (F/cB).*(sqrt(S) - cosTheta);
% IMPORTANT: 
% Reflection in pi/2 (vertical crack) --> change in wavefront angle
% from [theta] to [pi - theta] --> negative sign for cos(theta)


Fnew = v*Kz;                            % frequency map for interpolation
% IMPORTANT:
% Fnew = 0 when sqrt(S) - cos(theta) = 0, or
% 1-(cB*Kx./F - sin(theta)).^2 = (cos(theta))^2, or
% cB*Kx./F = 0 --> Kx = 0 --> spatial frequency bin = NxFFT/2+1
% --> all-zero Fnew(:,NxFFT/2+1) to be omitted during interpolation


% Create F-Kx filter: evanescent region rejection
Filter_F_Kx = (F.^2 > (cB*Kx - sinTheta*F).^2);

% Apply F-Kx filter
D_F_Kx = D_F_Kx.*Filter_F_Kx;


% Map from F-Kx to Kz-Kx domain
D_Kz_Kx = zeros(NtFFT_half,NxFFT);
for j = [1:NxFFT/2, NxFFT/2+2:NxFFT]
    D_Kz_Kx(:,j) = interp1(Fnew(:,j),D_F_Kx(:,j),F(:,j),'spline',0);
    % NOTE: NxFFT/2+1 bin omitted because of all-zero Fnew(:,NxFFT/2+1)
end


%% Adjust output image for wave/interface curvature

% Map from Kz-Kx to Kz-x domain
D_Kz_Kx = ifftshift(D_Kz_Kx,2);
D_Kz_x = ifft(D_Kz_Kx,NxFFT,2);         % transform to Kz-x domain
D_Kz_x = D_Kz_x(:,1:Nx);

% Apply Marple's trick to get beamformed IQ data
% NOTE: NtFFT/2+1 bin discarded, set to zeros
IQdata_Kz_x = ...
    [D_Kz_x(1,:); 2*D_Kz_x(2:NtFFT_half,:); zeros(NtFFT_half,Nx)];

IQdata = ifft(IQdata_Kz_x,2*NtFFT_half,1);      % transform to z-x domain
IQdata = IQdata(1:Nz,:);

% Interpolate output IQ data
for iz = 1:Nz
    xMig = x_axis*(1 - z_axis(iz)/zOffset);
    IQdata(iz,:) = interp1(x_axis,IQdata(iz,:),xMig,'spline',0);
end

for ix = 1:Nx
    zMig = sqrt((z_axis + zOffset).^2 - x_axis(ix).^2) - zOffset;
    IQdata(:,ix) = interp1(zMig,IQdata(:,ix),z_axis,'spline',0);
end


%% Phase shift input spectrum

Kz = (F/cB).*(sqrt(S) + cosTheta);              % use Kz for BdB mode
D_F_Kx_ps = D_F_Kx.*exp(1i*2*pi*layer*Kz);

