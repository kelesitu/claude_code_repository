function cases = ip_ref_cases_temel3()
%IP_REF_CASES_TEMEL3  Faz1: how MATLAB rounds the functions built on its
%   elementary functions.
%   mrt computes the double elementary functions (exp, log, sin, atan,
%   pow, ...) as fdlibm 5.3 does, as MATLAB does. These cases pin down the
%   functions on top of them whose formula is not known yet: the degree
%   functions (sind ... atand), complex log near |z| = 1, complex log1p,
%   expm1 and power, on dense grids of fixed values. exist() tells which
%   of these functions are .m files (2) and which are built in (5).
%   The 'ozel' section multiplies and divides complex special values (Inf,
%   NaN, signed zeros) in every combination of parts.
%
%   Only fixed values are used.
L = {};
L = ip_ref_section(L, 'temel3/var', @() sec_var());
L = ip_ref_section(L, 'temel3/derece', @() sec_derece());
L = ip_ref_section(L, 'temel3/karmasik', @() sec_karmasik());
L = ip_ref_section(L, 'temel3/ozel', @() sec_ozel());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = ev(L, id, fn, args, nout)
if nargin < 5
    nout = 1;
end
L{end + 1} = ip_ref_eval(['temel3/' id], fn, args, nout);
end

% ------------------------------------------------------------------------
function L = sec_var()
L = {};
f = {'sind', 'cosd', 'tand', 'secd', 'cscd', 'cotd', 'asind', 'acosd', 'atand', ...
    'atan2d', 'deg2rad', 'rad2deg', 'sinpi', 'cospi', 'log1p', 'expm1', 'log2', ...
    'nthroot', 'realpow', 'hypot'};
for k = 1:numel(f)
    L = ev(L, ['exist/' f{k}], 'exist', {f{k}});
end
end

% ------------------------------------------------------------------------
function L = sec_derece()
L = {};
k = (-1200:1200)';
ozel = [15 30 45 60 75 90 105 120 135 150 165 180 210 225 240 270 300 315 330 360 ...
    450 540 720 -15 -30 -45 -60 -90 -135 -180 -270 1e3 1e4 1e5 1e6 1e10 1e15 1e20 ...
    1e100 1e300 -1e300 0.001 1e-5 1e-10 1e-300 -0]';
x = [k * 0.5; k * 0.7316 + 0.0123; k * 0.0371 - 0.0029; ozel];
f = {'sind', 'cosd', 'tand', 'secd', 'cscd', 'cotd'};
for i = 1:numel(f)
    L = ev(L, [f{i} '/izgara'], f{i}, {x});
end
u = [(-1000:1000)' / 1000; (-999:2:999)' / 1000 + 0.000123; ...
    (-100:100)' / 100 * 0.999 + 0.0004; 0.5; sqrt(0.5); sqrt(3) / 2; -0];
f = {'asind', 'acosd'};
for i = 1:numel(f)
    L = ev(L, [f{i} '/izgara'], f{i}, {u});
end
e = (-8:0.25:8)';
t = [(-1000:1000)' / 50; (-1000:1000)' / 50 + 0.0037; 10 .^ e; -(10 .^ e); 1; sqrt(3); ...
    1 / sqrt(3); 1e20; 1e300; -0];
L = ev(L, 'atand/izgara', 'atand', {t});
L = ev(L, 'atan2d/izgara', 'atan2d', {t, flipud(t) + 0.25});
L = ev(L, 'rad2deg/izgara', 'rad2deg', {t});
L = ev(L, 'deg2rad/izgara', 'deg2rad', {x});
L = ev(L, 'sinpi/izgara', 'sinpi', {x / 180});
L = ev(L, 'cospi/izgara', 'cospi', {x / 180});
end

% ------------------------------------------------------------------------
function L = sec_karmasik()
L = {};
% log near |z| = 1: radii 0.3 ... 2 at fixed angles
r = (0.30:0.005:2.0)';
a = [0.1 0.4 0.7 1.0 1.3 1.6 2.0 2.5 2.9];
z = r * exp(1i * a);
z = z(:);
L = ev(L, 'log/polar', 'log', {z});
L = ev(L, 'log2/polar', 'log2', {z});
L = ev(L, 'log10/polar', 'log10', {z});
L = ev(L, 'sqrt/polar', 'sqrt', {z});
% log1p, expm1 and exp on grids of the real part
[xr, yi] = ndgrid(-2.5:0.02:2.5, [-2.2 -1.3 -0.6 -0.2 0.05 0.3 0.9 1.7 2.4]);
w = complex(xr(:), yi(:));
L = ev(L, 'log1p/izgara', 'log1p', {w});
[xr, yi] = ndgrid(-3:0.025:3, [-2.5 -1.1 -0.4 -0.07 0.01 0.2 0.75 1.4 3.0]);
v = complex(xr(:), yi(:));
L = ev(L, 'expm1/izgara', 'expm1', {v});
L = ev(L, 'exp/izgara', 'exp', {v});
% power: negative real bases, complex bases, real and complex exponents
b = -(0.05:0.01:3)';
p = (-3:0.013:3)';
L = ev(L, 'power/neg_s', 'power', {b, -0.75});
L = ev(L, 'power/neg_s2', 'power', {b, 1.37});
L = ev(L, 'power/s_neg', 'power', {-0.6833, p});
L = ev(L, 'power/z_s', 'power', {z, 1.3});
L = ev(L, 'power/z_s2', 'power', {z, -0.45});
L = ev(L, 'power/z_z', 'power', {z, 0.4 - 0.7i});
L = ev(L, 'power/s_z', 'power', {2.5, z});
L = ev(L, 'power/z_tam', 'power', {z, 3});
end

% ------------------------------------------------------------------------
function L = sec_ozel()
% complex special values in every combination of real and imaginary parts:
% the Inf/NaN/signed-zero rules of times, mtimes with a scalar, prod and
% cumprod along both dimensions, rdivide, power, sqrt, log and exp
L = {};
v = [Inf, -Inf, NaN, 0, -0, 1, -1, 0.5];
[re, im] = ndgrid(v, v);
z = complex(re(:), im(:));
L = ev(L, 'times', 'times', {z, z.'});
L = ev(L, 'rdivide', 'rdivide', {z, z.'});
L = ev(L, 'times_reel', 'times', {z, v});
L = ev(L, 'reel_times', 'times', {v.', z.'});
L = ev(L, 'rdivide_reel', 'rdivide', {z, v});
L = ev(L, 'reel_rdivide', 'rdivide', {v.', z.'});
s = {complex(Inf, Inf), complex(Inf, -1), complex(0, Inf), 0, -0, complex(0, -0), ...
    complex(-0, -0), NaN, Inf, complex(NaN, 1), 2};
for k = 1:numel(s)
    L = ev(L, sprintf('mtimes_s/%d', k), 'mtimes', {s{k}, z.'});
    L = ev(L, sprintf('s_mtimes/%d', k), 'mtimes', {z, s{k}});
end
M = reshape(z(1:63), 7, 9);
L = ev(L, 'prod/m1', 'prod', {M});
L = ev(L, 'prod/m2', 'prod', {M, 2});
L = ev(L, 'cumprod/m1', 'cumprod', {M});
L = ev(L, 'cumprod/m2', 'cumprod', {M, 2});
P = [complex(Inf, -1) complex(NaN, 1); complex(0, Inf) complex(NaN, 0); complex(-0, -0) 1];
L = ev(L, 'prod/p1', 'prod', {P});
L = ev(L, 'prod/p2', 'prod', {P, 2});
L = ev(L, 'prod/p_sutun', 'prod', {P(:, 1)});
L = ev(L, 'prod/p_satir', 'prod', {P(:, 1).'});
L = ev(L, 'cumprod/p1', 'cumprod', {P});
L = ev(L, 'power/yarim', 'power', {z, 0.5});
L = ev(L, 'power/iki', 'power', {z, 2});
L = ev(L, 'power/uc', 'power', {z, 3});
L = ev(L, 'power/eksi1', 'power', {z, -1});
L = ev(L, 'power/z_iki', 'power', {z, complex(2, 0)});
L = ev(L, 'mpower/iki', 'mpower', {complex(Inf, Inf), 2});
L = ev(L, 'sqrt', 'sqrt', {z});
L = ev(L, 'log', 'log', {z});
L = ev(L, 'exp', 'exp', {z});
L = ev(L, 'abs', 'abs', {z});
L = ev(L, 'trapz', 'trapz', {M});
L = ev(L, 'cumtrapz', 'cumtrapz', {M});
L = ev(L, 'trapz_x', 'trapz', {[0 1 3 4 7 8 10], M});
L = ev(L, 'cumtrapz_x', 'cumtrapz', {[0 1 3 4 7 8 10], M});
L = ev(L, 'trapz_s', 'trapz', {0.5, M});
L = ev(L, 'cumtrapz_s', 'cumtrapz', {0.5, M});
end
