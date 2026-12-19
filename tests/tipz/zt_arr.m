function [r1, r2, r3, r4, r5, r6, r7, r8, r9] = zt_arr(a, b, c)
z = a + 1i * b;
w = complex(c, a);
r1 = (2 + z) ./ (z .* (w + 1) .* (0.1 * z + c));
r2 = abs(z) + angle(w) .* real(z) - imag(z .* w);
r3 = -z + conj(w) - (-a);
r4 = exp(z) .* sin(w) - z.^2 + w.^-3;
r5 = round(z) + fix(w) .* floor(-z) - ceil(w) + sign(z);
r6 = z .* 0 - w;
r7 = complex(a, 0) .* b + conj(complex(c, 0)) .* z;
r8 = sum(abs(z - w).^2);
q = 2i;
r9 = (q * a - z) ./ (1 + q) + angle(-z) + imag(-conj(w));
end
