function out = cv_skaler(n)
%CV_SKALER  Converter test: calls of local functions from typed code with
%   real double scalar and array arguments (the scalar versions): optional
%   inputs, ignored inputs, recursion, errors, nargin / nargout, logical
%   and integer results, results that are arrays in some paths.
out = {};
acc = 0;
for k = 1:n
    acc = acc + kw(k / n - 0.5) * 2 + kw(k);
end
out{end + 1} = acc;
out{end + 1} = opt(n);
out{end + 1} = opt(n, 3);
out{end + 1} = opt(n, 3, 0.5);
out{end + 1} = mixed(n);
out{end + 1} = mixed(-n);
out{end + 1} = fib(n + 3);
out{end + 1} = ign(n, 7);
out{end + 1} = same(n);
out{end + 1} = two(n) + 1;
out{end + 1} = isev(n);
out{end + 1} = nout1(n);
out{end + 1} = cls(n);
out{end + 1} = cls(true);
out{end + 1} = toint(n);
out{end + 1} = nanarg(NaN);
out{end + 1} = nanarg(n);
try
    v = bad(n) + 1;
    out{end + 1} = v;
catch err
    out{end + 1} = err.message;
end
try
    v = bad(-n) + 1;
    out{end + 1} = v;
catch err
    out{end + 1} = err.message;
end
try
    v = undef(n) + 1;
    out{end + 1} = v;
catch err
    out{end + 1} = err.identifier;
end
try
    v = needtwo(n) + 1;
    out{end + 1} = v;
catch err
    out{end + 1} = err.identifier;
end
s = 0;
for k = -2:0.5:2
    if kw(k) > 0.1
        s = s + nest(k, n);
    end
end
out{end + 1} = s;
out{end + 1} = sqrt(abs(kw(0.3))) + max(kw(1.5), kw(0.2));
x = kw(n / 10);
y = [x, kw(2), mixed(n)];
out{end + 1} = y;
v = (1:n) / 3;
A = reshape(1:(2 * n), 2, n);
t = 0;
for k = 1:n
    t = t + wsum(v, 0.5, k) + pick2(A, 2, k) + grow(v);
end
out{end + 1} = t;
out{end + 1} = v;
try
    out{end + 1} = pick2(A, 3, 1);
catch err
    out{end + 1} = err.identifier;
end
end

function w = kw(s)
a = -0.5;
s = abs(s);
if s <= 1
    w = (a + 2) * s * s * s - (a + 3) * s * s + 1;
elseif s < 2
    w = a * s * s * s - 5 * a * s * s + 8 * a * s - 4 * a;
else
    w = 0;
end
end

function r = opt(a, b, c)
if nargin < 2
    b = 2;
end
if nargin < 3
    c = 1;
end
r = a * b + c;
end

function r = mixed(a)
if a > 0
    r = a * 2;
else
    r = [a, a];
end
end

function r = fib(k)
if k <= 2
    r = 1;
else
    r = fib(k - 1) + fib(k - 2);
end
end

function r = ign(~, b)
r = b * 3;
end

function x = same(x)
end

function [p, q] = two(a)
p = a + 1;
q = a - 1;
end

function t = isev(k)
t = mod(k, 2) == 0;
end

function r = nout1(a)
r = nargout * 10 + nargin + a;
end

function r = cls(a)
r = numel(class(a));
end

function r = toint(a)
r = int32(a);
end

function r = nanarg(a)
if isnan(a)
    r = -1;
    return;
end
r = a / 2;
end

function r = bad(a)
if a < 0
    error('gt:bad', 'negatif deger');
end
r = sqrt(a);
end

function r = undef(a)
if a > 100
    r = 1;
end
end

function r = needtwo(a, b)
r = a + b;
end

function r = nest(a, n)
r = 0;
for j = 1:n
    r = r + kw(a + j / n) * opt(j);
end
end

function r = wsum(v, w, k)
% a real double array argument
r = 0;
for j = 1:numel(v)
    r = r + v(j) * w ^ j;
end
r = r + k;
end

function r = pick2(A, i, j)
r = A(i, j) * 2;
end

function r = grow(v)
v(end + 1) = 5;
r = sum(v);
end
