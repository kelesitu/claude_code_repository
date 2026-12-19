function f = b_cew(w)
% complex element-wise expression: magnitude in dB and phase
s = 1i * w;
G = (2 + s) ./ (s .* (s + 1) .* (0.1 * s + 1));
m = 20 * log10(abs(G));
p = angle(G) * 180 / pi;
f = sum(m.^2) + sum(p);
end
