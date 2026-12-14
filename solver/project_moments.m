function phi = project_moments(m,M)
% Recover coefficients of the local linear polynomial from three moments.
rhsX = m(:,2)-M(:,1).*m(:,1);
rhsY = m(:,3)-M(:,2).*m(:,1);
x = (M(:,5).*rhsX-M(:,4).*rhsY)./M(:,6);
y = (M(:,3).*rhsY-M(:,4).*rhsX)./M(:,6);
phi = [m(:,1), x, y];
end
