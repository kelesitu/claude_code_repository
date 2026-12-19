function [r1, r2, r3, r4] = zt_idx(a, b)
n = numel(a);
z = zeros(n, 1);
for k = 1:n
    z(k) = a(k) + 1i * b(k);
end
r1 = z;
y = a;
for k = 1:n
    y(k) = y(k) * (1 + 1i * b(k));
end
r2 = y;
s = 0;
for k = 1:n
    s = s + z(k) * conj(y(k));
end
r3 = s;
u = zeros(2, n);
for k = 1:n
    u(2, k) = exp(-1i * a(k)) / (1 + 1i * b(k));
    u(1, k) = b(k);
end
r4 = u;
end
