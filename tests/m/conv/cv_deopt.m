function out = cv_deopt(n)
%CV_DEOPT  Converter test: typed code handing over to the generic code
%   (deopt) where a checked type assumption fails: at the top level, in
%   while, nested for, if and switch bodies, multiple outputs, typed inputs.
out = {};
for mode = 0:4
    out{end + 1} = top(mode, n); %#ok<AGROW>
    out{end + 1} = inwhile(mode, n); %#ok<AGROW>
    out{end + 1} = infor(mode, n); %#ok<AGROW>
    out{end + 1} = inif(mode, n); %#ok<AGROW>
    [p, q] = multi(mode, n);
    out{end + 1} = p; %#ok<AGROW>
    out{end + 1} = q; %#ok<AGROW>
    out{end + 1} = within(mode + 0.5, [1 2 3], n); %#ok<AGROW>
    out{end + 1} = insw(mode, n); %#ok<AGROW>
end
end

function v = pick(mode, k)
% a double scalar, except for the mode's iteration
v = k * 1.5;
if mode == 1 && k == 3
    v = int32(k);
elseif mode == 2 && k == 2
    v = [k, k + 1];
elseif mode == 3 && k == 4
    v = 'ab';
elseif mode == 4 && k == 1
    v = single(k);
end
end

function r = top(mode, n)
t = 2;
flag = n > 3;
a = pick(mode, 2);
b = a * t + 1;
if flag
    c = b - a;
end
r = {a, b, flag, class(a)};
if flag
    r{end + 1} = c;
end
end

function r = inwhile(mode, n)
s = 0;
k = 0;
done = false;
acc = [];
while ~done
    k = k + 1;
    x = pick(mode, k);
    s = s + x * 2;
    acc = [acc, sum(x)];
    if k >= n
        done = true;
    end
end
r = {s, k, acc, class(s)};
end

function r = infor(mode, n)
tot = 0;
m = zeros(2, n);
for i = 1:2
    for j = 1:n
        y = pick(mode, j + i - 1);
        tot = tot + sum(y) * i;
        m(i, j) = sum(y);
    end
end
r = {tot, m, class(tot)};
end

function r = inif(mode, n)
z = 1;
if n > 2
    w = pick(mode, 3);
    z = w + 1;
else
    z = 0;
end
r = {z, class(z)};
end

function [p, q] = multi(mode, n)
[u, v] = two(mode, n);
p = u + v;
q = u * 2;
end

function [u, v] = two(mode, n)
u = pick(mode, n);
v = pick(mode, 2);
end

function r = within(x, y, n)
% inputs assumed real double: the dispatcher's typed version
acc = x * 2;
for k = 1:n
    g = pick(round(x), k);
    acc = acc + sum(g) + y(1);
end
r = {acc, class(acc)};
end

function r = insw(mode, n)
switch mode
    case {1, 2}
        h = pick(mode, 2);
        r = h * n;
    otherwise
        h = pick(mode, 3);
        r = h - n;
end
r = {r, class(r)};
end
