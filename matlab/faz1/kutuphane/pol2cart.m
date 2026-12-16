function [x, y, z] = pol2cart(th, r, z)
%POL2CART  Polar to Cartesian coordinates (mrt library).
x = r .* cos(th);
y = r .* sin(th);
end
