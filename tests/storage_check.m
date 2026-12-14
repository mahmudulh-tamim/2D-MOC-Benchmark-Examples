function storage_check()
% Compare the compact geometry with the corrected first-entry reference.
% Use a fresh session if measuring the process high-water mark.
addpath(fullfile(fileparts(mfilename('fullpath')),'..','solver'));
mesh = rect_mesh(4,4,.25,.25);
p = moc_options(); p.angles = 40; p.spacing = .05;
p.total = ones(256,1); S = (1:256)'/256;
tic
tracks = trace_tracks(mesh,p);
traceTime = toc;
nr = 4*sum(cellfun(@(t) numel(t.exit),tracks));
tic
[phi,~,leak] = transport_sweep(mesh,p,tracks,[],S,zeros(nr,numel(p.polar)));
sweepTime = toc;
info = whos('tracks');
fprintf('Track bytes %d, tracing %.5g s, sweep %.5g s\n',info.bytes,traceTime,sweepTime);
assert(info.bytes < 16^2*40*3*100*8);
assert(abs(sum(S-phi)*mesh.dx*mesh.dy-leak)<1e-12);
reference = [.03757581473809712; .1828457084716071; .3954733432899577];
assert(max(abs(phi([1;51;256])-reference))<1e-12);
end
