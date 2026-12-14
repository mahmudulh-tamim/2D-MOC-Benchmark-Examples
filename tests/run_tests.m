function run_tests()
addpath(fullfile(fileparts(mfilename('fullpath')),'..','solver'));
% The source-free limit and a prescribed linear source in a void.
[a,b,c,d,e] = segment_weights([0;1e-12;1],true);
assert(abs(a(3)-exp(-1))<1e-14);
assert(norm([b(1) c(1) d(1) e(1)]-[1 1/2 1/6 1/24])<1e-14);
assert(abs(c(2)-.5)<1e-12);
% Integrate the exponential kernels independently at finite thickness.
for j = 1:4
    exact = integral(@(u) exp(-u).*(1-u).^(j-1)/factorial(j-1),0,1);
    w = [b(3),c(3),d(3),e(3)];
    assert(abs(w(j)-exact)<1e-12);
end
[k,s] = power_update(1,[4 6],[7 5],[1 1]);
[k,s2] = power_update(k,s*[7 5],[4 7],[1 1]);
assert(abs(k-1.32)<1e-13 && abs(11*s2-10)<1e-13);
mesh = rect_mesh(1.2,.8,.4,.2);
p = moc_options(); p.angles = 8; p.spacing = .07;
n = numel(mesh.x)*numel(mesh.y);
p.total = ones(n,1); p.scatter = zeros(n,1);
p.nuF = zeros(n,1); p.chi = zeros(n,1);
p.eigen = false; p.external = (1:n)'/n;
p.tol = 1e-9;
flat = solve_moc(mesh,p);
assert(flat.converged && abs(flat.balance)<1e-12);
p.linear = true;
linear = solve_moc(mesh,p);
assert(max(abs(flat.phi(:)-linear.phi(:)))<1e-12);
assert(abs(linear.balance)<1e-12);
% A reflected uniform solution must retain its amplitude in every cell.
p.reflect(:) = true; p.eigen = true;
p.total = repmat([1 1.5],n,1); p.nuF = repmat([.4 .6],n,1);
p.chi = repmat([1 0],n,1);
S = [.2 .3;.1 .4]; p.scatter = repmat(reshape(S,1,2,2),n,1,1);
reference = [0.4 0.6]*((diag([1 1.5])-S')\[1;0]);
for linearMode = [false true]
    p.linear = linearMode;
    r = solve_moc(mesh,p);
    assert(r.converged && abs(r.k-reference)<2e-8 && all(r.leakage==0));
    assert(abs(r.balance)<1e-7);
    if linearMode, assert(max(abs(r.slopes(:)))<1e-7); end
end
p.initial = 3; p.singleSweep = false;
r = solve_moc(mesh,p);
assert(r.converged && abs(r.k-reference)<2e-8);
p.maxInner = 1;
r = solve_moc(mesh,p); assert(~r.converged);
% A square with 45-degree tracks includes exact corner crossings.
mesh = rect_mesh(1,1,.25,.25); p.angles = 4;
T = trace_tracks(mesh,p);
for j = 1:numel(T)
    t = T{j};
    assert(all(t.length>0) && t.start(end)==numel(t.id)+1);
    assert(max(abs(accumarray(double(t.id),t.pitch*t.length)-.25^2))<1e-12);
end
fprintf('2D MOC checks passed.\n');
end
