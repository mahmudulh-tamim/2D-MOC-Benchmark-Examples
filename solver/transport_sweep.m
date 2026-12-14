function [phi,next,leak] = transport_sweep(mesh,p,tracks,M,S,inflow)
% S and phi have columns for the cell mean and, optionally, two slopes.
% Only the inflow on reflected tracks survives from the previous sweep.
n = size(S,1);
phi = zeros(size(S)); next = zeros(size(inflow)); leak = 0;
offset = 0;
for a = 1:numel(tracks)
    t = tracks{a};
    first = t.start(1:end-1); last = t.start(2:end)-1;
    nr = numel(first);
    for q = 1:4
        [id,sx,sy] = direction_data(t,mesh,q);
        rows = offset+(q-1)*nr+(1:nr)';
        % A reflection changes the sign of only the normal component.
        target = q + sx*double(t.right) + 2*sy*double(~t.right);
        dest = offset+(target-1)*nr+t.exit;
        vertical = p.reflect(1+(sx>0));   % left or right
        horizontal = p.reflect(3+(sy>0)); % bottom or top
        mirror = (t.right & vertical) | (~t.right & horizontal);
        Q = S(id,1);
        if p.linear
            x = sx*t.x; y = sy*t.y;
            dx = sx*t.dx; dy = sy*t.dy;
            slope = dx.*S(id,2)+dy.*S(id,3);
            % The fitted constant is the cell mean. Shift to the entry.
            Q = Q+(x-M(id,1)).*S(id,2)+(y-M(id,2)).*S(id,3)-slope/2;
        end
        for h = 1:numel(p.polar)
            L = t.length/p.polar(h);
            [atten,b,c,d,e] = segment_weights(p.total(id).*L,p.linear);
            source = L.*b.*Q;
            if p.linear, source = source+L.*c.*slope; end
            incoming = inflow(rows,h);
            [psi,out] = propagate(atten,source,first,incoming);
            next(dest(mirror),h) = out(last(mirror));
            w = t.weight*p.weight(h);
            leak = leak+w*t.pitch*p.polar(h)*sum(out(last(~mirror)));
            meanPsi = b.*psi+L.*c.*Q;
            if p.linear
                meanPsi = meanPsi+L.*d.*slope;
                % Integral of (u-1/2)*psi(u), with 0 <= u <= 1.
                firstPsi = (b-c).*psi+L.*((c-d).*Q+(d-e).*slope)-meanPsi/2;
            end
            area = w*t.pitch*t.length/(mesh.dx*mesh.dy);
            phi(:,1) = phi(:,1)+accumarray(id,area.*meanPsi,[n,1]);
            if p.linear
                phi(:,2) = phi(:,2)+accumarray(id,area.*(x.*meanPsi+dx.*firstPsi),[n,1]);
                phi(:,3) = phi(:,3)+accumarray(id,area.*(y.*meanPsi+dy.*firstPsi),[n,1]);
            end
            if p.trace && a==1 && q==1 && h==1
                fprintf('track 1, cell %d, Q %.8g, in %.8g, out %.8g\n',id(1),Q(1),psi(1),out(1));
            end
        end
    end
    offset = offset+4*nr;
end
if p.linear, phi = project_moments(phi,M); end
end

function [psi,out] = propagate(atten,source,first,incoming)
% out(j) = atten(j)*out(j-1) + source(j) within each track.
% A zero subdiagonal at each start decouples the tracks. Sparse forward
% substitution evaluates the recurrence in one call for this direction.
n = numel(atten);
source(first) = source(first)+atten(first).*incoming;
atten(first) = 0;
A = speye(n)-sparse(2:n,1:n-1,atten(2:end),n,n);
out = A\source;
psi = [0;out(1:end-1)];
psi(first) = incoming;
end
