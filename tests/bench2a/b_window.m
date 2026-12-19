function y = b_window(x, k)
% moving sum with a scalar window from an input (movsum-like)
n = numel(x);
if mod(k, 2) == 1
    kb = (k - 1) / 2;
else
    kb = k / 2;
end
y = zeros(size(x));
for j = 1:n
    lo = max(1, j - kb);
    hi = min(n, j + kb);
    s = 0;
    for t = lo:hi
        s = s + x(t);
    end
    y(j) = s;
end
end
