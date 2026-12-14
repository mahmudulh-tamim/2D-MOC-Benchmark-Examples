function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(8.9,8.9,0.05,0.05);
[x,y] = meshgrid(mesh.x,mesh.y);
p = moc_options();
p.linear = false;
p.angles = 40; p.spacing = 0.01;
p.reflect = logical([1 1 1 1]); % left, right, bottom, top

% Table 4.10. Rows of each scattering table are incoming groups.
material = 1+double(x>1.5 & x<7.9 & y>1 & y<7.4);
total = [.222064 .887874; .196647 .596159];
production = [0 0; .006203 .1101];
water = [.1995 .02118; .001558 .8783];
fuel  = [.178  .01002; .001089 .5255];
mesh.material = material;
id = material(:);
p.total = total(id,:);
p.nuF = production(id,:);
p.chi = [double(id==2), zeros(size(id))];
p.scatter = zeros(numel(id),2,2);
for g = 1:2
    table = [water(:,g)';fuel(:,g)'];
    p.scatter(:,:,g) = table(id,:);
end
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
