function [atten,b,c,d,e] = segment_weights(tau,linear)
% Integrated exponential kernels. At zero optical thickness the limits
% are 1, 1/2, 1/6 and 1/24. Avoid cancellation near these limits.
atten = exp(-tau);
small = tau<0.05;
z = tau(small);
tau(small) = 1;
b = -expm1(-tau)./tau;
c = (1-b)./tau;
b(small) = series(z,1);
c(small) = series(z,2);
if linear
    d = (0.5-c)./tau;
    e = (1/6-d)./tau;
    d(small) = series(z,3);
    e(small) = series(z,4);
else
    d = []; e = [];
end
end

function y = series(z,n)
% Sum (-z)^k/(n+k)! by Horner's rule.
y = zeros(size(z));
for k = 8:-1:0
    y = 1/factorial(n+k)-z.*y;
end
end
