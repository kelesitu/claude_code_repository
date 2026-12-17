function out = cv_gorunum(n)
%CV_GORUNUM  Converter test: slices read in place inside element-wise
%   expressions (one run of memory: x(a:b), f(:, k), f(:, a:b), f(a:b, k))
%   and the slices that are copied (other shapes, one element, all of x,
%   empty, complex or integer operands, out of range).
x = (1:n + 3) / 4 - 1;
M = reshape(1:3 * (n + 2), 3, n + 2) * 0.5 - 2;
c = x';
out = {};
% rows, columns and runs of a matrix's columns
out{end + 1} = x(2:end) - x(1:end - 1);
out{end + 1} = c(2:end) .* c(1:end - 1) + 1;
out{end + 1} = M(:, 2) + M(:, 3) .* 2;
out{end + 1} = M(:, 2:3) .* 2 - M(:, 1:2);
out{end + 1} = M(2:3, 1) + M(1:2, end);
out{end + 1} = M(1:4) + M(5:8);
out{end + 1} = x(1, 2:4) ./ (1 + x(1, 1:3));
% copied: a block of rows, a row of a matrix, all of x, one element
out{end + 1} = M(1:2, 1:2) + 1;
out{end + 1} = M(2, 1:3) - M(3, 2:4);
out{end + 1} = M(:) * 0.5 + 1;
out{end + 1} = x(1:end) + 2;
out{end + 1} = M(2, 2) + M(:, 1);
out{end + 1} = x(3:3) - x(1:3);
% in a loop, the result into the variable it is read from
s = zeros(3, 1);
for k = 1:n
    s = s + abs(M(:, k) - M(:, k + 1)) .* k;
end
out{end + 1} = s;
v = x;
for k = 1:n
    v = v(1:end) * 0.5 + 1;
    w = v(2:end) - v(1:end - 1);
end
out{end + 1} = v;
out{end + 1} = w;
y = x;
y(1:3) = y(2:4) + y(1:3);
out{end + 1} = y;
% empty runs
out{end + 1} = size(x(3:2) + 1);
out{end + 1} = size(M(:, 2:1) .* 2);
% other classes: the builtins get copies
z = x + 1i;
out{end + 1} = z(1:3) + z(2:4);
out{end + 1} = x(1:3) + [1i, 2, 3];
out{end + 1} = x(1:3) + int32([1, 2, 3]);
out{end + 1} = class(x(1:3) + single(2));
out{end + 1} = x(1:3) + true(1, 3);
% size mismatch and subscripts out of range
try
    out{end + 1} = x(1:3) + x(1:2);
catch
    out{end + 1} = 'size';
end
try
    out{end + 1} = x(1:end + 1) + 1;
catch
    out{end + 1} = 'range';
end
try
    out{end + 1} = M(:, 0:1) + 1;
catch
    out{end + 1} = 'range0';
end
end
