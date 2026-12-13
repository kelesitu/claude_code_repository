function o = km_integral(a, b, x, y) %#codegen
%KM_INTEGRAL  Code-generation test: Mathematics > Numerical Integration
%   and Differential Equations > numerical integration (integral,
%   integral2, integral3, quadgk, trapz, cumtrapz). ODE solvers are in
%   km_ode.
%   a, b : double scalars, a < b (integration limits / parameters)
%   x, y : data row vectors of the same length (x increasing)

% --- integral --------------------------------------------------------------------
o.int_gauss  = integral(@(t) exp(-t .^ 2), 0, Inf);
o.int_ab     = integral(@(t) 1 ./ (1 + t .^ 2), a, b);
o.int_tol    = integral(@(t) sin(t) .* exp(-t / 4), a, b, 'RelTol', 1e-12, 'AbsTol', 1e-14);
o.int_way    = integral(@(t) abs(t - (a + b) / 2), a, b, 'Waypoints', (a + b) / 2);
o.int_arr    = integral(@(t) [sin(t), cos(t), t .^ 2], a, b, 'ArrayValued', true);
o.int_sing   = integral(@(t) 1 ./ sqrt(t), 0, 1);
o.int_minf   = integral(@(t) 1 ./ (1 + t .^ 2), -Inf, Inf);
o.int_rev    = integral(@(t) t .^ 3, b, a);
o.int_cplx   = integral(@(t) exp(1i * t), 0, pi);

% --- integral2 and integral3 ---------------------------------------------------
o.int2_rect  = integral2(@(s, t) s .* t + a, 0, 1, 0, 2);
o.int2_var   = integral2(@(s, t) s .^ 2 + t, 0, 1, 0, @(s) s);
o.int2_iter  = integral2(@(s, t) exp(-s .^ 2 - t .^ 2), -1, 1, -1, 1, 'Method', 'iterated');
o.int2_tiled = integral2(@(s, t) cos(s + t), 0, 1, 0, 1, 'Method', 'tiled', 'AbsTol', 1e-12);
o.int3_box   = integral3(@(s, t, r) s .* t .* r + b, 0, 1, 0, 1, 0, 1);
o.int3_var   = integral3(@(s, t, r) ones(size(s)), 0, 1, 0, @(s) 1 - s, 0, @(s, t) 1 - s - t);

% --- quadgk --------------------------------------------------------------------
[q1, e1]     = quadgk(@(t) log(t), 0, 1);
o.quadgk_log = [q1, e1];
o.quadgk_inf = quadgk(@(t) exp(-t) .* cos(t), 0, Inf);
o.quadgk_ab  = quadgk(@(t) t .* sin(t), a, b, 'RelTol', 1e-10);
o.quadgk_way = quadgk(@(t) abs(sin(t)), 0, 2 * pi, 'Waypoints', pi);

% --- trapezoidal rule -----------------------------------------------------------
o.trapz_y    = trapz(y);
o.trapz_xy   = trapz(x, y);
o.trapz_mat  = trapz(x, [y; 2 * y]');
o.trapz_dim  = trapz([y; y .^ 2], 2);
o.cumtrapz_y = cumtrapz(y);
o.cumtrapz_x = cumtrapz(x, y);
end
