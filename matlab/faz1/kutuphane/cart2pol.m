function [th, r, z] = cart2pol(x, y, z)
%CART2POL  Cartesian to polar coordinates (mrt library).
th = atan2(y, x);
r = hypot(x, y);
end
