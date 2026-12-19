function [r1, r2, r3, r4, r5] = zt_idx3(a, b, c)
% x(i, j, k) read and written in typed loops (three subscripts)
n = numel(a);
A = zeros(2, n, 3);
for k = 1:3
    for j = 1:n
        for i = 1:2
            A(i, j, k) = a(j) * i + b(min(j, numel(b))) * k;
        end
    end
end
s = 0;
for k = 1:3
    for j = 1:n
        s = s + A(2, j, k) - A(1, j, k);
    end
end
r1 = A;
r2 = s;
B = A;
B(1, 1, 2) = c(1);
r3 = [A(1, 1, 2), B(1, 1, 2)];
C = a;
t = C(1, n, 1);
C(1, 1, 2) = t + 1;
r4 = C;
k = c(1);
r5 = A(1, 1, k);
end
