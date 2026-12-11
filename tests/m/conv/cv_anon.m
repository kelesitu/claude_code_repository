function r = cv_anon(x)
%CV_ANON  Converter test: anonymous functions, handles, local functions.
a = 2;
f = @(t) a * t + 1;
a = 100;
g = @(u, v) u - v;
h = @yerel;
r = [f(x), g(x, 1), h(x), feval(@yerel, 2), feval('cv_anon_yardim', 3), a];
k = @(varargin) numel(varargin);
r(end + 1) = k(1, 2, 3);
m = arrayfun(@(t) t^2, 1:3);
r = [r, m, fakt(5)];
w = @() deal(7, 8);
[p, q] = w();
r = [r, p, q];
comp = @(t) f(g(t, 1));
r(end + 1) = comp(4);
c = cellfun(@(s) [s 'x'], {'a', 'bc'}, 'UniformOutput', false);
r(end + 1) = numel(c{2});
r(end + 1) = cv_anon_yardim(1);
end

function y = yerel(x)
y = 3 * x;
end

function y = fakt(n)
if n <= 1
    y = 1;
else
    y = n * fakt(n - 1);
end
end
