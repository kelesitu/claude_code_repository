function [x, y, z] = sph2cart(az, elev, r)
%SPH2CART  Spherical to Cartesian coordinates (mrt library).
z = r .* sin(elev);
rcoselev = r .* cos(elev);
x = rcoselev .* cos(az);
y = rcoselev .* sin(az);
end
