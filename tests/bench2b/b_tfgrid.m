function f = b_tfgrid(w, num, den)
% transfer function on a frequency grid (complex polyval), peak gain
s = 1i * w;
H = polyval(num, s) ./ polyval(den, s);
f = max(abs(H));
end
