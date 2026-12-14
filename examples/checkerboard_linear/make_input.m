function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(24,24,0.1,0.1);
[x,y] = meshgrid(mesh.x,mesh.y);
p = moc_options();
p.linear = true;
p.angles = 40; p.spacing = 0.005;
p.reflect = logical([0 0 0 0]); % left, right, bottom, top

% Material 1 occupies the lower left tile. Each tile is 4 cm wide.
material = 1+mod(floor(x/4)+floor(y/4),2);
total = [1;1]; scatter = [.7;.7]; production = [.24;.39];
mesh.material = material;
id = material(:);
p.total = total(id,:);
p.nuF = production(id,:);
p.chi = ones(size(id));
p.scatter = scatter(id,:);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
