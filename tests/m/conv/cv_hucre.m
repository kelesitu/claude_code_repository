function [out, n] = cv_hucre(a)
%CV_HUCRE  Converter test: cells, structs, comma-separated lists.
c = {1, 'iki', [3 4 5]};
c{end + 1} = a;
s.x = 1;
s.y = {c{2:3}};
s(2).x = 5;
xs = [s.x];
t = struct('p', {10, 20, 30});
ps = [t.p];
n = numel(c) + numel(xs) + sum(ps);
out = [c{3}, xs, ps];
q = c(2:3);
if ischar(q{1})
    out(end + 1) = length(q{1});
end
f = fieldnames(s);
out = [out, numel(f)];
m = cellfun(@numel, c);
out = [out, m];
z = s(2).y;
out(end + 1) = isempty(z);
d = {};
d{3} = 'x';
out(end + 1) = numel(d);
e = [c(1), {2; 3}'];
out(end + 1) = numel(e);
w = {c{:}, 7};
out(end + 1) = numel(w);
v = s(1).y{2}(end);
out(end + 1) = v;
s(1).y{2}(end) = 50;
out(end + 1) = s(1).y{2}(3);
k = 0;
for el = c
    k = k + numel(el{1});
end
out(end + 1) = k;
end
