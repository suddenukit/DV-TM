%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function: Alternative Temme-Mueller migration for one layer
% Author: Daler Rakhmatov (daler@ece.uvic.ca), 19 May 2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ...
    [IQdata, D_F_Kx_ps, params] = f_LayerTMa_BdB1_DW_centerRx(D_F_Kx, params)

theta0 = params.theta0;             % incidence angle [rad]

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


%% Reconstruct layer's image

sinTheta = sin(theta);
cosTheta = cos(theta);

S = 1 - (cB*Kx./F - sinTheta).^2;
S(isnan(S)) = 0;
S(S<0) = 0;

Kz = (F/cB).*(sqrt(S) + cosTheta);
Fnew = v*Kz;                            % frequency map for interpolation

% Create F-Kx filter: evanescent region rejection
Filter_F_Kx = (F.^2 > (cB*Kx - sinTheta*F).^2);

% Apply F-Kx filter
D_F_Kx = D_F_Kx.*Filter_F_Kx;


% Map from F-Kx to Kz-Kx domain
D_Kz_Kx = zeros(NtFFT_half,NxFFT);
for j = 1:NxFFT
    D_Kz_Kx(:,j) = interp1(Fnew(:,j),D_F_Kx(:,j),F(:,j),'spline',0);
end


%% Adjust output image for wave/interface curvature

% Map from Kz-Kx to Kz-x domain
D_Kz_Kx = ifftshift(D_Kz_Kx,2);
D_Kz_x = ifft(D_Kz_Kx,NxFFT,2);                 % transform to Kz-x domain
nLeft = floor((NxFFT - Nx)/2);
D_Kz_x = circshift(D_Kz_x, nLeft, 2);
xTM = x_axis(1) + ((0:NxFFT-1) - nLeft) * params.dx;

IQdata_Kz_x = ...
    [D_Kz_x(1,:); ...
     2*D_Kz_x(2:NtFFT_half,:); ...
     zeros(NtFFT_half,NxFFT)];

NtFFT = 2*NtFFT_half;
IQ_TM = ifft(IQdata_Kz_x,NtFFT,1);

% Keep the full intermediate depth axis before interpolation.
etaAxis = (0:NtFFT-1).' * (cB*params.dt/2);

%% Query the TM image on the physical output grid
[X,Z] = meshgrid(x_axis(:).',z_axis(:));
qTheta = params.qTheta;
xRef = (x_axis(1) + x_axis(end))/2;     % array midpoint
beta0 = atan2(X - xRef, Z);              % direction to each pixel from the midpoint

qPW = X*sin(theta) + Z*cos(theta);
deltaQ = qTheta - qPW;
h = deltaQ ./ (1 + cos(theta - beta0));

xQuery = X + h.*sin(beta0);
zQuery = Z + h.*cos(beta0);

IQdata = interp2(xTM, etaAxis, IQ_TM, xQuery, zQuery, 'spline', 0);


%% Phase shift input spectrum

D_F_Kx_ps = D_F_Kx.*exp(1i*2*pi*layer*Kz);

