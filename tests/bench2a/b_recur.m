function y = b_recur(x)
% first-order recursion into a preallocated vector
n = numel(x);
y = zeros(n, 1);
y(1) = x(1);
for i = 2:n
    y(i) = 0.5 * y(i - 1) + x(i);
end
end
