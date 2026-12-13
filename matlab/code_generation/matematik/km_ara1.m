function o = km_ara1(x, y, xi) %#codegen
%KM_ARA1  Code-generation test: Mathematics > Interpolation, 1-D
%   (interp1, spline, pchip, makima, piecewise polynomials).
%   x  : strictly increasing double row vector (variable length, >= 4)
%   y  : double row vector with the same length as x
%   xi : query points, double row vector (may lie outside x, may hold NaN)

Y2 = [y; 2 * y + 1]';           % two columns of data

% --- interp1 methods ---------------------------------------------------------
o.lin        = interp1(x, y, xi);
o.lin_name   = interp1(x, y, xi, 'linear');
o.nearest    = interp1(x, y, xi, 'nearest');
o.next       = interp1(x, y, xi, 'next');
o.previous   = interp1(x, y, xi, 'previous');
o.pchip      = interp1(x, y, xi, 'pchip');
o.cubic      = interp1(x, y, xi, 'cubic');
o.v5cubic    = interp1(x, y, xi, 'v5cubic');
o.spline     = interp1(x, y, xi, 'spline');
o.makima     = interp1(x, y, xi, 'makima');

% --- extrapolation -------------------------------------------------------------
o.lin_extrap = interp1(x, y, xi, 'linear', 'extrap');
o.near_ext   = interp1(x, y, xi, 'nearest', 'extrap');
o.pchip_ext  = interp1(x, y, xi, 'pchip', 'extrap');
o.lin_val    = interp1(x, y, xi, 'linear', -1);
o.spline_val = interp1(x, y, xi, 'spline', 0);

% --- other call forms ----------------------------------------------------------
o.implicit_x = interp1(y, [1.5 2 2.25]);
o.columns    = interp1(x, Y2, xi);
o.col_pchip  = interp1(x, Y2, xi, 'pchip');
o.query_col  = interp1(x, y, xi');
o.descend    = interp1(fliplr(x), fliplr(y), xi);

% --- splines and piecewise polynomials ---------------------------------------
o.spline_xi  = spline(x, y, xi);
o.spline_end = spline(x, [0 y 1], xi);
pp           = spline(x, y);
o.pp_breaks  = pp.breaks;
o.pp_coefs   = pp.coefs;
o.pp_order   = [pp.pieces, pp.order, pp.dim];
o.ppval      = ppval(pp, xi);
o.pchip_xi   = pchip(x, y, xi);
pq           = pchip(x, y);
o.pchip_coef = pq.coefs;
o.makima_xi  = makima(x, y, xi);
pm           = mkpp([0 1 3], [1 -2 1; 2 0 -1]);
o.mkpp_val   = ppval(pm, [-1 0 0.5 1 2 3 4]);
[br, cf, l, k, d] = unmkpp(pp);
o.unmkpp_b   = br;
o.unmkpp_c   = cf;
o.unmkpp_lkd = [l, k, d];
end
