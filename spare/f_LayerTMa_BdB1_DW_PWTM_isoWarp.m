%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function: Alternative Temme-Mueller migration for one layer
% Author: Daler Rakhmatov (daler@ece.uvic.ca), 19 May 2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ...
    [IQdata, D_F_Kx_ps, params] = f_LayerTMa_BdB1_DW_PWTM_isoWarp(D_F_Kx, params)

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
D_Kz_x = D_Kz_x(:,1:Nx);

IQdata_Kz_x = ...
    [D_Kz_x(1,:); ...
     2*D_Kz_x(2:NtFFT_half,:); ...
     zeros(NtFFT_half,Nx)];

NtFFT = 2*NtFFT_half;
IQ_TM = ifft(IQdata_Kz_x,NtFFT,1);

% Keep the full intermediate depth axis before interpolation.
etaAxis = (0:NtFFT-1).' * (cB*params.dt/2);

%% Query the TM image on the physical output grid
[X,Z] = meshgrid(x_axis(:).',z_axis(:));
qTheta = params.qTheta;
assert(isequal(size(qTheta),size(Z)), ...
    'params.qTheta must have size Nz-by-Nx.');

qRef = X*sin(theta) + Z*cos(theta);   
V = params.virtualSource;
radius = params.referenceDistance + qRef;
disc = radius.^2 - (X - V(1)).^2;
zStar = V(3) + sqrt(max(disc,0));
yQuery = Z + (Z - zStar)/2;
valid = radius >= 0 & disc >= 0 & zStar >= 0;
yQuery(~valid) = -1;        

IQdata = complex(zeros(size(Z)));
for ix = 1:Nx
    IQdata(:,ix) = interp1(etaAxis,IQ_TM(:,ix), ...
                          yQuery(:,ix),'spline',0);
end


%% Phase shift input spectrum

D_F_Kx_ps = D_F_Kx.*exp(1i*2*pi*layer*Kz);

