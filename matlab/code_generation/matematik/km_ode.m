function o = km_ode(w, tf, y0) %#codegen
%KM_ODE  Code-generation test: Mathematics > Numerical Integration and
%   Differential Equations > ordinary differential equations (ode45,
%   ode23, odeset).
%   w  : positive double scalar (angular frequency / parameter)
%   tf : positive double scalar (final time)
%   y0 : initial state, double column vector with 2 elements

f    = @(t, y) [y(2); -w ^ 2 * y(1) - 0.1 * y(2)];        % damped oscillator
vdp  = @(t, y) [y(2); (1 - y(1) ^ 2) * y(2) - y(1)];      % van der Pol, mu = 1
ts   = linspace(0, tf, 11);

% --- output at given times --------------------------------------------------
[t1, y1]     = ode45(f, ts, y0);
o.ode45_t    = t1;
o.ode45_y    = y1;
[t2, y2]     = ode23(f, ts, y0);
o.ode23_t    = t2;
o.ode23_y    = y2;
opts         = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[t3, y3]     = ode45(f, ts, y0, opts);
o.ode45tol_t = t3;
o.ode45tol_y = y3;
[t4, y4]     = ode45(vdp, ts, y0);
o.vdp_t      = t4;
o.vdp_y      = y4;

% --- solver's own steps ([t0 tf]) -------------------------------------------------
[t5, y5]     = ode45(f, [0 tf], y0);
o.steps45_t  = t5;
o.steps45_y  = y5;
[t6, y6]     = ode23(vdp, [0 tf], y0);
o.steps23_t  = t6;
o.steps23_y  = y6;
opts2        = odeset('RelTol', 1e-6, 'MaxStep', tf / 20, 'InitialStep', 1e-3);
[t7, y7]     = ode45(f, [0 tf], y0, opts2);
o.stepsopt_t = t7;
o.stepsopt_y = y7;

% --- backwards in time --------------------------------------------------------------
[t8, y8]     = ode45(f, [tf 0], y0);
o.back_t     = t8;
o.back_y     = y8;
end
