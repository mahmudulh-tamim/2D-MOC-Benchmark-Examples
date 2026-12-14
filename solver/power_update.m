function [k,scale] = power_update(k,old,trial,production)
% Form both totals afresh, including every cell and every energy group.
before = sum(production(:).*old(:));
after = sum(production(:).*trial(:));
assert(all(isfinite([before,after])) && min(before,after)>0,'Invalid fission production.');
scale = before/after;
k = k/scale;
end
