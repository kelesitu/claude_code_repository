function [f1, g1, f2, g2, f3, g3, f4, g4, f5, g5, f6, g6, f7, g7, f8, g8, f9, g9, f10, g10, f11, g11, ...
    f12, g12, f13, g13, f14, g14, f15, g15, f16, g16, f17, g17, f18, g18, f19, g19, f20, g20] = zt_red(a, b, t)
% reductions of fused element-wise expressions (one loop) and the same
% by the builtins on stored arrays: each pair must agree bit for bit
f1 = any(a > t);
P = a > t;
g1 = any(P);
f2 = all(a >= b | b < t);
P = a >= b | b < t;
g2 = all(P);
f3 = sum(a ~= b);
P = a ~= b;
g3 = sum(P);
f4 = find(a .* b > t, 1);
P = a .* b > t;
g4 = find(P, 1);
f5 = max(a - 2 * b);
E = a - 2 * b;
g5 = max(E);
f6 = min(abs(a) + b);
E = abs(a) + b;
g6 = min(E);
[f7, f8] = max(a .* b);
E = a .* b;
[g7, g8] = max(E);
[f9, f10] = min(t - a);
E = t - a;
[g9, g10] = min(E);
f11 = prod(1 + a);
E = 1 + a;
g11 = prod(E);
f12 = any(~(a == b) & b > 0);
P = ~(a == b) & b > 0;
g12 = any(P);
f13 = all(a - b);
E = a - b;
g13 = all(E);
f14 = sum((a > 0) .* b) + sum(-(b <= t));
P = (a > 0) .* b;
Q = -(b <= t);
g14 = sum(P) + sum(Q);
f15 = find(complex(a, 0) < t | a == 0, 1);
P = complex(a, 0) < t | a == 0;
g15 = find(P, 1);
f16 = prod(b ./ (a + 1));
E = b ./ (a + 1);
g16 = prod(E);
% anonymous functions: one-output reductions in one loop; max and find give
% [m, k] = h(x) both outputs
h1 = @(v) any(v > t);
f17 = h1(a);
P = a > t;
g17 = any(P);
h2 = @(v) max(v .* b);
[f18, f19] = h2(a);
E = a .* b;
[g18, g19] = max(E);
h3 = @(v) sum(v - b);
f20 = h3(a);
E = a - b;
g20 = sum(E);
end
