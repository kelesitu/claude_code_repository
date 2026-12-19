function s = b_loopdot(x, w)
% weighted sum of squares in a scalar loop
s = 0;
for i = 1:numel(x)
    s = s + x(i)^2 * w(i);
end
end
