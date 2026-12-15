function [c_x_z, frontDist, params] = pipe_sos_map_from_wall(x, z, params)
%PIPE_SOS_MAP_FROM_WALL Build a two-layer pipe sound-speed map.
%
% The wall position follows the quick-estimation geometry:
%   layer1 = standoff + zErr
%   frontDist = sqrt(pipeIR^2 - (x + xErr).^2) - pipeIR + layer1
%
% Inputs x and z are in metres. Offsets and speeds in params are SI units.

if nargin < 3 || isempty(params)
    params = struct();
end

defaults = struct('pipeIR', 193.675e-3, ...
    'standoff', 20e-3, ...
    'zErr', 2.04e-3, ...
    'xErr', -0.23e-3, ...
    'c1', 1470, ...
    'c2L', 5700);

names = fieldnames(defaults);
for idx = 1:numel(names)
    name = names{idx};
    if ~isfield(params, name) || isempty(params.(name))
        params.(name) = defaults.(name);
    end
end

x = double(x(:).');
z = double(z(:));

layer1 = params.standoff + params.zErr;
inside = params.pipeIR^2 - (x + params.xErr).^2;
inside(inside < 0) = NaN;

frontDist = sqrt(inside) - params.pipeIR + layer1;

[~, Z] = meshgrid(x, z);
c_x_z = params.c1 * ones(numel(z), numel(x));
c_x_z(Z > frontDist) = params.c2L;
end
