function o = km_integral(a, b, x, y) %#codegen
%KM_INTEGRAL  Code-generation test: Mathematics > Numerical Integration
%   and Differential Equations > numerical integration (quadgk, trapz,
%   cumtrapz; integral, integral2 and integral3 are not supported by
%   Coder R2019b). ODE solvers are in
%   km_ode.
%   a, b : double scalars, a < b (integration limits / parameters)
%   x, y : data row vectors of the same length (x increasing)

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
