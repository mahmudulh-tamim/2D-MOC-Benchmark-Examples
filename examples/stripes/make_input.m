function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(10,10,0.1,0.1);
[x,y] = meshgrid(mesh.x,mesh.y);
p = moc_options();
p.linear = false;
p.angles = 20; p.spacing = 0.02;
p.reflect = logical([1 0 0 1]); % left, right, bottom, top

% The stripes terminate 1 cm above the lower boundary.
material = 1+double(y>1 & mod(floor(x),3)==1);
total = [1;1.5]; scatter = [.93;1.35]; production = [0;.24];
mesh.material = material;
id = material(:);
p.total = total(id,:);
p.nuF = production(id,:);
p.chi = ones(size(id));
p.scatter = scatter(id,:);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
