function result = solve_moc(mesh,p)
% Simultaneous group update. All groups use the same previous iterate.
n = numel(mesh.x)*numel(mesh.y);
G = size(p.total,2);
assert(size(p.total,1)==n && all(p.total(:)>=0));
assert(isequal(size(p.nuF),[n,G]) && isequal(size(p.chi),[n,G]));
assert(size(p.scatter,1)==n && size(p.scatter,2)==G && size(p.scatter,3)==G);
assert(all(p.polar>0 & p.polar<=1) && abs(sum(p.weight)-1)<1e-12);
assert(numel(p.polar)==numel(p.weight) && numel(p.reflect)==4);
assert(p.maxOuter>=1 && p.maxInner>=1 && p.tol>0 && p.absTol>0);
tracks = trace_tracks(mesh,p);
M = [];
if p.linear, M = moment_matrix(tracks,mesh); end
nr = 4*sum(cellfun(@(t) numel(t.exit),tracks));
boundary = zeros(nr,numel(p.polar),G);
phi = zeros(n,G,1+2*p.linear);
phi(:,:,1) = p.initial;
k = 1; volume = mesh.dx*mesh.dy;
sweeps = 0; converged = false; reason = 'outer iteration limit';
for outer = 1:p.maxOuter
    old = phi; oldBoundary = boundary; oldK = k;
    fixed = zeros(size(phi));
    if p.eigen
        for j = 1:size(phi,3)
            fixed(:,:,j) = p.chi.*sum(p.nuF.*phi(:,:,j),2)/k;
        end
    else
        fixed(:,:,1) = p.external;
    end
    % Hold fission fixed. Update scattering from the preceding full sweep.
    for inner = 1:p.maxInner
        prev = phi; prevBoundary = boundary;
        leak = zeros(1,G);
        for g = 1:G
            S = reshape(fixed(:,g,:),n,[]);
            for j = 1:size(S,2)
                S(:,j) = S(:,j)+sum(p.scatter(:,:,g).*prev(:,:,j),2);
            end
            group = p; group.total = p.total(:,g);
            if p.trace, fprintf('outer %d inner %d group %d\n',outer,inner,g); end
            [field,boundary(:,:,g),leak(g)] = transport_sweep( ...
                mesh,group,tracks,M,S,prevBoundary(:,:,g));
            phi(:,g,:) = reshape(field,n,1,[]);
        end
        sweeps = sweeps+1;
        innerError = state_error(phi,prev,boundary,prevBoundary,p);
        if innerError<=1 || (p.eigen && p.singleSweep), break; end
    end
    if ~p.eigen || ~p.singleSweep
        if innerError>1, reason = 'source iteration limit'; break; end
    end
    if ~p.eigen
        converged = true; reason = 'fixed source'; break
    end
    [k,scale] = power_update(k,old(:,:,1),phi(:,:,1),volume*p.nuF);
    phi = phi*scale; boundary = boundary*scale; leak = leak*scale;
    residual = state_error(phi,old,boundary,oldBoundary,p);
    if p.verbose, fprintf('%5d  k %.10f  scaled residual %.3g\n',outer,k,residual); end
    if residual<=1 && abs(k-oldK)<=p.absTol+p.tol*abs(k)
        converged = true; reason = 'eigenvalue and fields'; break
    end
end
removal = (p.total-sum(p.scatter,3)).*phi(:,:,1);
if p.eigen
    source = sum(sum(p.nuF.*phi(:,:,1)))/k;
else
    source = sum(p.external(:));
end
result.balance = volume*(source-sum(removal(:)))-sum(leak);
result.leakage = leak;
result.phi = reshape(phi(:,:,1),numel(mesh.y),numel(mesh.x),G);
result.slopes = phi(:,:,2:end);
result.k = k;
if ~p.eigen, result.k = []; end
result.converged = converged; result.reason = reason;
result.iterations = outer; result.sweeps = sweeps;
info = whos('tracks'); result.trackBytes = info.bytes;
end

function err = state_error(a,b,in,out,p)
err = 0;
for g = 1:size(a,2)
    for j = 1:size(a,3)
        err = max(err,change(a(:,g,j),b(:,g,j),p));
    end
    err = max(err,change(in(:,:,g),out(:,:,g),p));
end
end

function err = change(a,b,p)
assert(all(isfinite(a(:))),'Nonfinite flux in sweep.');
err = max(abs(a(:)-b(:)))/(p.absTol+p.tol*max(abs(a(:))));
end
