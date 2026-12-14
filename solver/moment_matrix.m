function M = moment_matrix(tracks,mesh)
% Integrate [1,x,y]'*[1,x,y] on the actual segment quadrature.
% Midpoint plus the length-squared term is exact for a quadratic.
n = numel(mesh.x)*numel(mesh.y);
M = zeros(n,5);
for a = 1:numel(tracks)
    t = tracks{a};
    area = t.weight*t.pitch*t.length/(mesh.dx*mesh.dy);
    for q = 1:4
        [id,sx,sy] = direction_data(t,mesh,q);
        values = [sx*t.x, sy*t.y, t.x.^2+t.dx.^2/12, ...
                  sx*sy*(t.x.*t.y+t.dx.*t.dy/12), t.y.^2+t.dy.^2/12];
        for j = 1:5
            M(:,j) = M(:,j)+accumarray(id,area.*values(:,j),[n,1]);
        end
    end
end
% Eliminate the constant coefficient. The remaining block is a covariance.
M(:,3:5) = M(:,3:5)-[M(:,1).^2, M(:,1).*M(:,2), M(:,2).^2];
determinant = M(:,3).*M(:,5)-M(:,4).^2;
bad = find(determinant<=1e-12*(M(:,3)+M(:,5)).^2,1);
if ~isempty(bad)
    error('Singular moment fit in cell %d. Refine the track spacing.',bad);
end
M(:,6) = determinant;
end
