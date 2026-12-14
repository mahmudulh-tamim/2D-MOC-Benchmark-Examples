function tracks = trace_tracks(mesh, p)
% Trace one quadrant. The other quadrants are mirror images of these tracks.
nx = numel(mesh.x); ny = numel(mesh.y);
X = nx*mesh.dx; Y = ny*mesh.dy;
assert(mod(p.angles,4)==0 && p.angles>=4 && p.spacing>0);
theta = ((1:p.angles/4)-0.5)*2*pi/p.angles;
% An integer number of launches on each side makes reflection close exactly.
nb = ceil(X*sin(theta)/p.spacing);
nl = ceil(Y*cos(theta)/p.spacing);
theta = atan2(Y*nb,X*nl);
edges = [0, (theta(1:end-1)+theta(2:end))/2, pi/2];
weights = diff(edges)/(2*pi);
assert(all(weights>0),'Duplicate angular bins. Reduce the track spacing.');
tracks = cell(size(theta));
for a = 1:numel(theta)
    cx = cos(theta(a)); cy = sin(theta(a));
    d = X*cy/nb(a);
    x0 = [((1:nb(a))-0.5)*X/nb(a), zeros(1,nl(a))];
    y0 = [zeros(1,nb(a)), ((1:nl(a))-0.5)*Y/nl(a)];
    n = numel(x0);
    % Each track can cross at most nx+ny-1 cells. Trim the working vectors.
    capacity = n*(nx+ny-1);
    id = zeros(capacity,1); len = id;
    if p.linear, x = id; y = id; end
    start = ones(n+1,1); exit = zeros(n,1); right = false(n,1);
    for r = 1:n
        east = (X-x0(r))/cx; north = (Y-y0(r))/cy;
        chord = min(east,north);
        % Sort the intersections by distance. Count a corner only once.
        tx = ((1:nx-1)*mesh.dx-x0(r))/cx;
        ty = ((1:ny-1)*mesh.dy-y0(r))/cy;
        cut = sort([0,tx(tx>0 & tx<chord),ty(ty>0 & ty<chord),chord]);
        cut = cut([true,diff(cut)>64*eps(max(X,Y))]);
        cut(end) = chord;
        mid = (cut(1:end-1)+cut(2:end))/2;
        xm = x0(r)+cx*mid; ym = y0(r)+cy*mid;
        i = floor(xm/mesh.dx); j = floor(ym/mesh.dy);
        start(r+1) = start(r)+numel(mid);
        k = start(r):start(r+1)-1;
        id(k) = 1+j+ny*i;
        len(k) = diff(cut);
        if p.linear
            % Dimensionless coordinates measured from the cell centre.
            x(k) = xm/mesh.dx-i-0.5; y(k) = ym/mesh.dy-j-0.5;
        end
        right(r) = east<north;
        if right(r)
            exit(r) = nb(a)+round((y0(r)+cy*chord)*nl(a)/Y+0.5);
        else
            exit(r) = round((x0(r)+cx*chord)*nb(a)/X+0.5);
        end
    end
    assert(isequal(sort(exit),(1:n)'),'Unpaired reflected track.');
    k = 1:start(end)-1;
    id = id(k); len = len(k);
    total = accumarray(id,len,[nx*ny,1]);
    assert(all(total>0),'An azimuth misses a cell. Reduce the track spacing.');
    % The corrected segments in a cell have total area dx*dy.
    t.id = uint32(id); t.start = start; t.exit = exit; t.right = right;
    t.weight = weights(a); t.pitch = d;
    t.length = len.*(mesh.dx*mesh.dy./(d*total(id)));
    if p.linear
        t.x = x(k); t.y = y(k);
        t.dx = len*cx/mesh.dx; t.dy = len*cy/mesh.dy;
    end
    tracks{a} = t;
end
end
