function result = solution(showPlot)
% Run make_input once before calling this function.
if nargin==0, showPlot = true; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
load(fullfile(here,'mesh.mat'),'mesh');
load(fullfile(here,'input.mat'),'p');
result = solve_moc(mesh,p);
if ~result.converged, error('Solve stopped at %s',result.reason); end
fprintf('Sweeps %d, balance defect %.4e, net leakage %.8g\n', ...
        result.sweeps,result.balance,sum(result.leakage));
if ~isempty(result.k), fprintf('k = %.10f\n',result.k); end
if showPlot
    for g = 1:size(result.phi,3)
        figure; imagesc(mesh.x,mesh.y,result.phi(:,:,g));
        axis xy equal tight; colorbar;
        xlabel('x (cm)'); ylabel('y (cm)'); title(sprintf('Scalar flux, group %d',g));
    end
end
end
