function p = moc_options()
% Angular flux is scaled so that its weighted mean is the scalar flux.
p.polar = [0.932954 0.537707 0.166648];
p.weight = [0.670148 0.283619 0.046233];
p.linear = false; p.eigen = true; p.initial = 1;
p.singleSweep = true;
p.maxOuter = 3000; p.maxInner = 3000;
p.tol = 1e-7; p.absTol = 1e-10;
p.verbose = false; p.trace = false;
p.reflect = false(1,4);
end
