function mesh = rect_mesh(X,Y,dx,dy)
% Cell-centred coordinates. Array rows correspond to y.
assert(all([X Y dx dy]>0));
nx = round(X/dx); ny = round(Y/dy);
assert(abs(nx*dx-X)<1e-10 && abs(ny*dy-Y)<1e-10,'Mesh must tile the domain.');
mesh.dx = dx; mesh.dy = dy;
mesh.x = ((1:nx)-0.5)*dx;
mesh.y = ((1:ny)-0.5)*dy;
end
