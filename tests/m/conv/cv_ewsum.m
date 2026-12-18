function out = cv_ewsum(n)
%CV_EWSUM  Converter test: sum of an element-wise expression, which the
%   converter computes in one loop for real double vectors and leaves to
%   the builtins for other shapes and classes: vectors and scalars, special
%   values (NaN, Inf, -0, overflow), the order of the additions, a 1000
%   element vector, functions in the expression, operands from cells,
%   matrices, empty and N-D arrays, implicit expansion, other classes,
%   slices, loops, errors, anonymous functions (captured scalars and
%   arrays, two outputs, cellfun, feval, fminsearch) and a variable named
%   sum.
w = n(1) / 5;
a = 2 * w;
b = -3;
x = (1:7) * w;
c = [0.1; 0.2; 0.3] * w;
r = [1, -2, 3.5, -0, 1e308, 1e308] * w;
M = reshape(1:6, 2, 3) * w;
F = reshape(1:12, 4, 3) * w;
q = {5 * w, [1, 2], ones(2, 1), single(2), int8(3), 1 + 2i, true, 'a', zeros(1, 0), 1e308};
out = {};
% vectors, scalars, special values, order of the additions
out{end + 1} = sum((x - 3) .^ 2);
out{end + 1} = sum(x .^ 2);
out{end + 1} = sum((c - 0.1) .* c);
out{end + 1} = sum(r .* r);
out{end + 1} = sum(r / 2 - a);
out{end + 1} = sum(-x);
out{end + 1} = sum(+x);
out{end + 1} = 1 ./ sum(-0 * x);
out{end + 1} = 1 ./ sum(x * 0);
out{end + 1} = sum([NaN, 1, Inf] .* x(1:3));
out{end + 1} = sum([Inf, -Inf] + 1);
out{end + 1} = sum([1e16, 1, -1e16] * w);
out{end + 1} = sum([1, 1e16, -1e16, 1] .* [1, w, w, 1]);
out{end + 1} = sum((1:1000) * 0.1 .^ 2);
out{end + 1} = sum(a * x + b);
out{end + 1} = 2 * sum(x .^ 2) + 1;
out{end + 1} = sum(abs(x - 4));
out{end + 1} = sum(max(x - 4, 0));
out{end + 1} = sum(mod(x, 3));
out{end + 1} = sum(exp(-x) .* x);
out{end + 1} = sum(q{1} .* x);
out{end + 1} = sum(q{1} * x);
out{end + 1} = sum(x / q{1});
out{end + 1} = sum(q{1} ^ 2 + x);
out{end + 1} = sum(q{1} - 1);
out{end + 1} = sum(q{10} * [1, 10]);
% shapes the loop leaves to the builtins
out{end + 1} = sum(M .^ 2);
out{end + 1} = sum(M' - 1);
out{end + 1} = sum(zeros(1, 0) .* 2);
out{end + 1} = sum(zeros(0, 1) + 1);
out{end + 1} = sum(zeros(0, 3) - 1);
out{end + 1} = sum(zeros(3, 0) * 2);
out{end + 1} = sum(zeros(0, 0) + 1);
out{end + 1} = sum(q{9} - 1);
out{end + 1} = sum(ones(1, 1, 3) * w + 1);
out{end + 1} = sum(ones(1, 3, 2) * w - 1);
out{end + 1} = sum(c - x);
out{end + 1} = sum(x .* x');
out{end + 1} = sum(q{2} * c(1:2));
out{end + 1} = sum(q{3} * x);
out{end + 1} = sum(x / x);
% other classes
out{end + 1} = sum(single(x) .* 2);
out{end + 1} = sum(q{4} * x);
out{end + 1} = sum(int8([1, 2, 3]) * 2);
out{end + 1} = sum(q{5} + 2);
out{end + 1} = err_of(@() sum(q{5} + [1, 2]));
out{end + 1} = sum((x + 1i) .* 2);
out{end + 1} = sum(q{6} * x);
out{end + 1} = sum((x > 3) .* x);
out{end + 1} = sum(q{7} + x);
out{end + 1} = sum('abc' - 96);
out{end + 1} = sum(q{8} - x);
% slices
out{end + 1} = sum(F(:, 2) .^ 2);
out{end + 1} = sum(F(2, :) - 1);
out{end + 1} = sum(x(2:5) .* x(3:6));
out{end + 1} = sum(-F(:, 3));
out{end + 1} = sum(F(:) .* 2);
s = zeros(1, 3);
for k = 1:3
    s(k) = sum(F(:, k) .^ 2);
end
out{end + 1} = s;
t = 0;
for k = 1:5
    t = t + sum(x .* k);
end
out{end + 1} = t;
y = x;
y = sum((y - 1) .^ 2);
out{end + 1} = y;
% errors
out{end + 1} = err_of(@() sum(x .* [1, 2]));
out{end + 1} = err_of(@() sum(q{2} * x));
out{end + 1} = err_of(@() sum(q{2} ^ 2 + x));
out{end + 1} = err_of(@() sum(x / q{2}));
out{end + 1} = err_of(@() sum({1} + x));
% handles
f1 = @(v) sum((v - [a, b, 1]) .^ 2);
out{end + 1} = f1([1, 2, 3]);
out{end + 1} = f1([1; 2; 3]);
out{end + 1} = f1(5);
out{end + 1} = f1(single([1, 2, 3]));
out{end + 1} = err_of(@() f1(int8([1, 2, 3])));
out{end + 1} = err_of(@() f1(int8(4)));
out{end + 1} = f1(zeros(0, 3));
out{end + 1} = cellfun(f1, {[1, 2, 3], [4, 5, 6], 7});
out{end + 1} = feval(f1, [3, 2, 1]);
out{end + 1} = err_of(@() f1([1, 2]));
out{end + 1} = two_out(f1, [1, 2, 3]);
out{end + 1} = two_out(f1, [1, 2]);
out{end + 1} = two_out(f1, [1, 2; 3, 4; 5, 6]);
cv = [1, 2, 3] * w;
f2 = @(v) sum(v .* cv);
out{end + 1} = f2([4, 5, 6]);
out{end + 1} = f2(2);
cs = 2 * w;
f3 = @(v) sum(v .* cs - 1);
out{end + 1} = f3(x);
out{end + 1} = f3(M);
cv = 3 * w;
f4 = @(v) sum(abs(v - cv));
out{end + 1} = f4(x);
out{end + 1} = f4(c);
f5 = @(v, k) sum(v .^ k);
out{end + 1} = f5(x, 3);
f6 = @(v) sum(v);
out{end + 1} = f6(x);
f7 = @(v) sum(max(v, 0) .* v);
out{end + 1} = f7(x - 4);
out{end + 1} = fminsearch(@(v) sum((v - [a, b]) .^ 2), [0, 0]);
out{end + 1} = fminsearch(f1, [0, 0, 0]);
out{end + 1} = sum_var(x);
end

function e = err_of(f)
e = 'none';
try
    e = f();
catch err
    e = err.identifier;
end
end

function z = two_out(f, v)
try
    [p, q] = f(v); %#ok<ASGLU>
    z = {p, q};
catch err
    z = err.identifier;
end
end

function y = sum_var(x)
% a variable named sum: indexing, not the builtin
sum = [10, 20, 30];
y = {sum((x > 0) + 1), sum(-(x < 0) + 3)};
g = @(v) sum(v .* 0 + 1);
y{end + 1} = g(x);
end
