function f = b_cindex(w)
% complex array written element by element, then reduced
n = numel(w);
z = zeros(n, 1);
for k = 1:n
    z(k) = exp(-1i * w(k) * 0.1) / (1 + 1i * w(k));
end
f = sum(real(z)) + sum(imag(z).^2);
end
