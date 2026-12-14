function [id,sx,sy] = direction_data(t,mesh,quadrant)
% Quadrants are ordered (++), (-+), (+-), (--).
sx = 1-2*mod(quadrant-1,2);
sy = 1-2*floor((quadrant-1)/2);
ny = numel(mesh.y); nx = numel(mesh.x);
indices = reshape(1:nx*ny,ny,nx);
if sx<0, indices = fliplr(indices); end
if sy<0, indices = flipud(indices); end
id = indices(t.id);
id = id(:);
end
