function [az, elev, r] = cart2sph(x, y, z)
%CART2SPH  Cartesian to spherical coordinates (mrt library).
hypotxy = hypot(x, y);
r = hypot(hypotxy, z);
elev = atan2(z, hypotxy);
az = atan2(y, x);
end
