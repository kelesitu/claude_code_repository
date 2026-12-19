function [r1, r2, r3, r4, r5, r6] = zt_sum(a, b, c)
z = a + 1i * b;
w = complex(c, a);
r1 = sum(real(z)) + sum(imag(z).^2);
r2 = sum(abs(z - w));
r3 = polyval([1 -2.5 3], z);
r4 = polyval([2 0.5], w) ./ polyval([1 3 -1 2], z);
r5 = sum(angle(z .* w));
r6 = polyval(c, a) + polyval(4, z);
end
