function f = b_cloop(w)
% complex scalar arithmetic in a loop
f = 0;
for k = 1:numel(w)
    s = 1i * w(k);
    g = 1 / (s^2 + 0.6 * s + 1);
    f = f + abs(g)^2;
end
end
