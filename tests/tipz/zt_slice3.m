function [r1, r2, r3, r4, r5, r6, r7, r8, r9, r10, r11, r12] = zt_slice3(a, b, c)
% x(a:s:b) with a step: typed code gathers the elements (mrt_g_slice3),
% generic code makes colon(a, s, b) and indexes; errors, empties and
% non-integer steps through the generic path
n = numel(a);
r1 = a(end:-1:1);
r2 = a(1:2:end);
A = a.';
r3 = A(end:-2:1);
M = [a; b];
r4 = M(end:-1:1);
s = c(1);
try
    r5 = a(n:s:1);
catch e
    r5 = e.identifier;
end
try
    r6 = A(1:s:end);
catch e
    r6 = e.identifier;
end
t = 'abcdef';
r7 = t(end:-2:1);
P = a > 0;
r8 = P(end:-1:1);
z = complex(a, b);
r9 = z(end:-1:1);
r10 = a(1:-1:2);
r11 = a(end:-1:1) .* b + 1;
y = 0;
for k = 1:2
    q = M(k:k:end);
    y = y + sum(q);
end
r12 = y;
end
