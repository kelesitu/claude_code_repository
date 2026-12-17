function out = cv_dilim(n)
%CV_DILIM  Converter test: slices of typed code (x(a:b), x(:, j), x(:, a:b),
%   x(:), ...) read and assigned, on every class and in the error cases,
%   and the typed arrays of ode45/fminsearch.
out = [oku(n), yaz(n)];
end

function out = oku(n)
% reading slices
out = {};
for m = 0:11
    x = pickx(m, n);
    if n < 0
        x = 'never';   % x: any value (no assumed type)
    end
    out{end + 1} = tryit(@() x(2:n)); %#ok<*AGROW>
    out{end + 1} = sl1(x, 1, n);
    out{end + 1} = sl1(x, n, n + 1);
    out{end + 1} = sl1(x, 0, 2);
    out{end + 1} = sl1(x, 1.5, 3);
    out{end + 1} = sl1(x, 3, 2);
    out{end + 1} = sl2(x, 2, 1, n);
    out{end + 1} = sl2(x, 1, 2, 2);
    out{end + 1} = sl2(x, 4, 1, 1);
    out{end + 1} = sl3(x, 1, 2, 2);
    out{end + 1} = sl3(x, 1, 2, 9);
    out{end + 1} = sl4(x);
    out{end + 1} = sl5(x, 2);
end
% typed arrays: v, fv as in fminsearch
v = reshape(1:(n * (n + 1)), n, n + 1) / 7;
fv = (1:(n + 1)) .^ 2;
out{end + 1} = max(abs(fv(1) - fv(2:n + 1)));
out{end + 1} = max(max(abs(v(:, 2:n + 1) - repmat(v(:, 1), 1, n))));
out{end + 1} = sum(v(:, 1:n), 2) / n;
out{end + 1} = v(:, end);
out{end + 1} = v(:, end - 1:end);
out{end + 1} = v(2:end, 1);
out{end + 1} = v(1, :);
out{end + 1} = v(end, 2:end);
out{end + 1} = fv(end:-1:1);
out{end + 1} = fv(:);
out{end + 1} = fv(2:end)';
c = fv';
out{end + 1} = c(2:3);
out{end + 1} = c(n:end);
s = 0;
for k = 1:n
    s = s + sum(v(:, k)) + sum(fv(k:end));
end
out{end + 1} = s;
e = zeros(0, 3);
out{end + 1} = tryit(@() e(:, 2));
out{end + 1} = size(e(:, 2:3));
out{end + 1} = size(e(:));
z = zeros(2, 3, 2);
z(:) = 1:12;
out{end + 1} = z(:, 2);
out{end + 1} = z(2:5);
out{end + 1} = z(:, 2:4);
q = 7;
out{end + 1} = q(1:1);
out{end + 1} = q(:, 1);
out{end + 1} = tryit(@() q(1:2));
end

function y = sl1(x, a, b)
y = tryit(@() x(a:b));
try
    y = {y, x(a:b)};
catch e
    y = {y, e.message};
end
end

function y = sl2(x, j, a, b)
try
    y = {x(:, j), x(:, a:b), x(a:b, j), x(a:b, :), x(j, :)};
catch e
    y = e.message;
end
end

function y = sl3(x, a, b, j)
try
    y = {x(a:b, j:j), x(a, a:b)};
catch e
    y = e.message;
end
end

function y = sl4(x)
try
    y = {x(:), x(:, :), x(2:end), x(:, end), x(end, :)};
catch e
    y = e.message;
end
end

function y = sl5(x, k)
try
    y = {x(k), x(k:k), x(1:end - 1), x(end:end)};
catch e
    y = e.message;
end
end

function x = pickx(m, n)
base = reshape(1:(3 * n), 3, n) - 2.5;
switch m
    case 0
        x = base;
    case 1
        x = base(:)';
    case 2
        x = base(:);
    case 3
        x = int16(base * 2);
    case 4
        x = single(base);
    case 5
        x = base > 0;
    case 6
        x = char(base + 70);
    case 7
        x = base + 1i;
    case 8
        x = num2cell(base);
    case 9
        x = @(k) k * 10;
    case 10
        x = struct('f', num2cell(base));
    otherwise
        x = 5;
end
end

function r = tryit(f)
try
    r = f();
catch e
    r = e.message;
end
end

function out = yaz(n)
% assigning to slices
out = {};
for m = 0:11
    x = pickx(m, n);
    if n < 0
        x = 'never';
    end
    out{end + 1} = as1(x, 2, n, 7);
    out{end + 1} = as1(x, 1, n, 1:n);
    out{end + 1} = as1(x, 1, n, (1:n)');
    out{end + 1} = as1(x, 2, 3, [1 2 3]);
    out{end + 1} = as1(x, 0, 2, 5);
    out{end + 1} = as1(x, n, n + 3, [9 9 9 9]);
    out{end + 1} = as1(x, 1, 2, []);
    out{end + 1} = as1(x, 1, 2, int8([3 4]));
    out{end + 1} = as1(x, 1, 2, [1i 2]);
    out{end + 1} = as1(x, 1, 2, 'ab');
    out{end + 1} = as2(x, 2, 1, 2, -1);
    out{end + 1} = as2(x, 1, 1, 3, [4; 5; 6]);
    out{end + 1} = as2(x, 1, 1, 3, [4, 5, 6]);
    out{end + 1} = as2(x, n + 1, 1, 3, [7; 8; 9]);
    out{end + 1} = as2(x, 2, 2, 3, ones(2, 2));
    out{end + 1} = as2(x, 2, 2, 3, ones(3, 2) * 3);
    out{end + 1} = as2(x, 2, 2, 3, ones(2, 3));
    out{end + 1} = as2(x, 1, 1, 1, []);
    out{end + 1} = as3(x, 3);
end
% typed arrays as in ode45 / fminsearch
f = zeros(n, 7);
v = zeros(n, n + 1);
fv = zeros(1, n + 1);
for k = 1:7
    f(:, k) = (1:n)' * k;
end
g = f;
g(:, 2) = 1;   % g shared with f before: copied
for j = 2:n + 1
    v(:, j) = v(:, 1) + 0.5 * (f(:, j) - v(:, 1));
    fv(j) = sum(v(:, j));
end
fv(2:end) = fv(end:-1:2);
v(:, end) = -1;
v(1, :) = 2;
v(2:n, 1) = 3;
y = zeros(n, 3);
for jj = 1:3
    y(:, jj) = f(:, 1) + jj * f(:, 3);
end
out{end + 1} = f;
out{end + 1} = g;
out{end + 1} = v;
out{end + 1} = fv;
out{end + 1} = y;
w = 1:5;
w(:) = 10:14;
out{end + 1} = w;
w(:) = 0;
out{end + 1} = w;
u = [];
u(:, 1) = [1; 2];
out{end + 1} = u;
z = zeros(2, 2, 2);
z(:, 2) = [5; 6];
out{end + 1} = z;
z(3:4) = 7;
out{end + 1} = z;
e = zeros(0, 3);
e(:, 2) = [];
out{end + 1} = size(e);
q = 1:4;
q(2:3) = [];
out{end + 1} = q;
end

function x = as1(x, a, b, v)
try
    x(a:b) = v;
catch e
    x = e.message;
end
end

function x = as2(x, j, a, b, v)
try
    x(:, j) = v;
    x(a:b, j) = v;
catch e
    x = e.message;
end
end

function x = as3(x, k)
try
    x(:) = k;
    x(:, end) = k + 1;
    x(end, :) = k + 2;
catch e
    x = e.message;
end
end
