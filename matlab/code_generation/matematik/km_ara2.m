function o = km_ara2(Z, xi, yi) %#codegen
%KM_ARA2  Code-generation test: Mathematics > Interpolation, gridded data
%   in 2-D, 3-D and N-D (interp2, interp3, interpn).
%   Z      : double matrix of grid values (m x n, variable size, m, n >= 4)
%   xi, yi : query coordinates, double row vectors of the same length
%            (x runs over the columns 1..n, y over the rows 1..m)

[m, n] = size(Z);
xg     = 1:n;
yg     = (1:m) * 0.5;               % non-unit row spacing
yq     = yi * 0.5;
[Xq, Yq] = meshgrid(xi, yq);

% --- interp2 -----------------------------------------------------------------
o.i2_default = interp2(Z, xi, yi);
o.i2_lin     = interp2(xg, yg, Z, xi, yq);
o.i2_near    = interp2(xg, yg, Z, xi, yq, 'nearest');
o.i2_cubic   = interp2(xg, yg, Z, xi, yq, 'cubic');
o.i2_spline  = interp2(xg, yg, Z, xi, yq, 'spline');
o.i2_makima  = interp2(xg, yg, Z, xi, yq, 'makima');
o.i2_extrap  = interp2(xg, yg, Z, xi, yq, 'linear', -5);
o.i2_grid    = interp2(xg, yg, Z, Xq, Yq);
o.i2_gridcub = interp2(xg, yg, Z, Xq, Yq, 'cubic');

% --- interpn (ndgrid order: first coordinate runs over the rows) -----------
o.in_lin     = interpn(yg, xg, Z, yq, xi);
o.in_near    = interpn(yg, xg, Z, yq, xi, 'nearest');
o.in_cubic   = interpn(yg, xg, Z, yq, xi, 'cubic');
o.in_spline  = interpn(yg, xg, Z, yq, xi, 'spline');
o.in_extrap  = interpn(yg, xg, Z, yq, xi, 'linear', 0);

% --- interp3 -------------------------------------------------------------------
V            = cat(3, Z, 2 * Z, Z .^ 2, -Z);
zq           = 1 + mod(xi + yi, 3);
o.i3_lin     = interp3(xg, yg, 1:4, V, xi, yq, zq);
o.i3_near    = interp3(xg, yg, 1:4, V, xi, yq, zq, 'nearest');
o.i3_cubic   = interp3(xg, yg, 1:4, V, xi, yq, zq, 'cubic');
end
