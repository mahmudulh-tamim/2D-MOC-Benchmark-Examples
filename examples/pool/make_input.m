function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(96,86,1,1);
[x,y] = meshgrid(mesh.x,mesh.y);
p = moc_options();
p.linear = false;
p.angles = 40; p.spacing = 0.1;
p.reflect = logical([0 0 0 0]); % left, right, bottom, top

material = 5*ones(size(x));
core = x>18 & x<78 & y>18 & y<68;
material(core & x<48 & y<43) = 1;
material(core & x>48 & y<43) = 2;
material(core & x>48 & y>43) = 3;
material(core & x<48 & y>43) = 4;
total = [.60;.48;.70;.65;.90];
scatter = [.53;.20;.66;.50;.89];
production = [.079;0;.043;0;0];
mesh.material = material;
id = material(:);
p.total = total(id,:);
p.nuF = production(id,:);
p.chi = ones(size(id));
p.scatter = scatter(id,:);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
