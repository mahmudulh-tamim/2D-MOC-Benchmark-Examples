function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(4,4,0.1,0.1);
[x,y] = meshgrid(mesh.x,mesh.y);
p = moc_options();
p.linear = false;
p.angles = 128; p.spacing = 0.05;
p.reflect = logical([0 0 0 0]); % left, right, bottom, top

material = ones(size(x));
total = 1; scatter = .7; production = .39;
mesh.material = material;
id = material(:);
p.total = total(id,:);
p.nuF = production(id,:);
p.chi = ones(size(id));
p.scatter = scatter(id,:);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
