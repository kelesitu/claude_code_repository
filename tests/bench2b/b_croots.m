function f = b_croots(c)
% polynomial roots (complex), stability margin
r = roots(c);
f = max(real(r)) + min(abs(r));
end
