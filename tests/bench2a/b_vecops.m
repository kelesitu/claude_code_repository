function [f, g] = b_vecops(x, c)
% vector arithmetic with a gradient output
d = x - c;
f = 0.5 * (d' * d) + sum(abs(d));
g = d + sign(d);
end
