function check_bwr(fullSize)
% The default calculation retains the material map and coarsens the tracks.
% Use check_bwr(true) for the much longer thesis discretizations.
if nargin==0, fullSize = false; end
root = fileparts(fileparts(mfilename('fullpath')));
if fullSize
    cases = {'bwr','bwr_linear'};
    expected = [1.1901960 1.1901846];
else
    cases = {'bwr_coarse','bwr_coarse_linear'};
    expected = [1.1938187 1.1937861];
end
original = pwd;
restore = onCleanup(@() cd(original));
for j = 1:numel(cases)
    cd(fullfile(root,'examples',cases{j}));
    clear make_input solution
    make_input();
    result = solution(false);
    assert(result.converged && all(result.leakage==0));
    assert(abs(result.k-expected(j))<1e-5 && abs(result.balance)<2e-5);
end
end
