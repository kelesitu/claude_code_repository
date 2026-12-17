function out = cv_aralik(n)
%CV_ARALIK  Converter test: loops over ranges in typed code (the count and
%   the elements without the range's array, MATLAB's colon rules), hand-over
%   to the generic code inside such loops, and element / slice assignments
%   to arrays that share their storage.
out = [araliklar(n), paylasim(n)];
for mode = 0:3
    out{end + 1} = f1(mode, n); %#ok<*AGROW>
    out{end + 1} = f2(mode, n);
    out{end + 1} = f3(mode, n);
end
end

function v = pick(mode, k)
v = k * 1.5;
if mode == 1 && abs(k - 0.3) < 1e-9
    v = int32(7);
elseif mode == 2 && k == 2
    v = 'xy';
elseif mode == 3 && k == -1
    v = [k, k];
end
end

function r = f1(mode, n)
s = 0;
for t = 0:0.1:0.6
    a = pick(mode, t);
    s = s + double(a(1)) * t;
end
r = {s, t, a, class(a)};
end

function r = f2(mode, n)
s = 0;
for i = n:-1:-1
    for j = 1:2:n
        a = pick(mode, i);
        s = s + sum(double(a)) * j;
    end
end
r = {s, i, j};
end

function r = f3(mode, n)
s = 0;
for i = 1:0
    s = s + 1;
end
q = i;
for k = 1:n
    if k > n + 1
        break;
    end
    for m = 0:0.25:1
        b = pick(mode, m + k - 1);
        s = s + double(b(1));
    end
end
r = {s, q, k, m, size(i)};
end

function out = araliklar(n)
% ranges as values and as loop ranges
A = {0, 0.1, 1; 1, 0.2, 2.0000000000000004; -1, 1, 2; 10, -3, -5; NaN, 1, 3; 1, NaN, 3; 1, 1, NaN; ...
    2, Inf, 9; 2, -Inf, 9; 1, 1, 0; 0.1, 0.1, 0.1; 1e15, 1, 1e15 + 5; 0, 0.1, 0.3; 0, 1/3, 1; ...
    -0.5, 0.25, 0.5; 1, 0, 5; 5, -1, 1; 0, -0.1, -1; 1.5, 1, 4.5; 1.5, 1, 4.4999999999999; ...
    3, 2, 10; 3, 2, 3.9; -7, 1, -7; 1e-300, 1e-300, 5e-300; 0, 0.7, 7; 1, 1, n; n, -1, 1; 0, 2^-30, 2^-28};
out = {};
for k = 1:size(A, 1)
    a = A{k, 1}; d = A{k, 2}; b = A{k, 3};
    out{end + 1} = a:d:b; %#ok<*AGROW>
    s = [];
    for v = a:d:b
        s(end + 1) = v;
    end
    out{end + 1} = s;
    out{end + 1} = v;
    m = 0;
    for v = a:b
        m = m + v;
    end
    out{end + 1} = m;
end
end

function out = paylasim(n)
% element and slice assignment to arrays that share their storage
out = {};
p = (1:n) / 2;
q = p;
q(2) = 7;
out{end + 1} = p; %#ok<*AGROW>
out{end + 1} = q;
A = reshape(1:(3 * n), 3, n);
B = A;
B(2, 3) = -1;
out{end + 1} = A;
out{end + 1} = B;
B = A;
B(4, 1) = 9;
out{end + 1} = B;
try
    B = A;
    B(3 * n + 2) = 1;
    out{end + 1} = B;
catch
    out{end + 1} = 'err';
end
try
    B = A;
    B(1.5) = 2;
    out{end + 1} = B;
catch
    out{end + 1} = 'err';
end
try
    B = A;
    B(0, 1) = 2;
    out{end + 1} = B;
catch
    out{end + 1} = 'err';
end
s = 0;
for k = 1:n
    p0 = p;
    p0(k) = 1;
    s = s + sum(p0) * k;
end
out{end + 1} = s;
out{end + 1} = p;
C = A;
C(:, 2) = 5;
out{end + 1} = C;
C = A;
C(1:2, 1) = [8; 9];
out{end + 1} = C;
C = A;
C(2, :) = -(1:n);
out{end + 1} = C;
C = A;
C(:) = C;
out{end + 1} = C;
C = A;
C(1:numel(C)) = C(:)' * 2;
out{end + 1} = C;
out{end + 1} = A;
c = {p};
q = c{1};
q(1) = 0;
out{end + 1} = c;
out{end + 1} = q;
z = [1 2] + 1i;
w = z;
w(1) = 3;
out{end + 1} = z;
out{end + 1} = w;
m = int16(A);
h = m;
h(1, 2) = 100;
out{end + 1} = m;
out{end + 1} = h;
x = 5;
y = x;
y(1) = 2;
out{end + 1} = [x y];
y = x;
y(2) = 3;
out{end + 1} = [x y];
D = zeros(2, 2, 2);
E = D;
E(2, 3) = 1;
out{end + 1} = D;
out{end + 1} = E;
r = p;
r(2:3) = r(1:2);
out{end + 1} = r;
out{end + 1} = p;
end
