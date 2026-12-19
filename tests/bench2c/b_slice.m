function f = b_slice(x)
% colon slices with end, reversal, sub2ind/ind2sub
n = numel(x);
d = x(2:end) - x(1:end-1);
y = x(end:-1:1);
k = sub2ind([2, n], 2, n - 1);
[r, c] = ind2sub([2, n], k);
f = sum(d .* y(1:end-1)) + r + c;
end
