function f = b_ew(x)
% element-wise expression and a reduction
y = exp(-x.^2 / 2) .* cos(3 * x);
f = sum(y);
end
