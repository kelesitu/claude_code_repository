function f = b_cumdiff(x)
% diff, cumsum, prod and max of a vector
d = diff(x);
c = cumsum(d .^ 2);
p = prod(1 + d(1:3));
f = c(end) + max(abs(d)) + p;
end
