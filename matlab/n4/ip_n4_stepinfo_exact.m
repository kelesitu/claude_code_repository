function S = ip_n4_stepinfo_exact(sys, st, rt)
%IP_N4_STEPINFO_EXACT  Exact stepinfo of a stable model, independent of C
%   S = ip_n4_stepinfo_exact(sys, st, rt)   (st = 0.02, rt = [0.1 0.9])
%
%   The reference of ctrl's stepinfo(sys) (ctrl_stepinfo.c): the
%   characteristics of the step response itself, not of samples of it.
%   Continuous models from the modal closed form
%       y(t) = yfinal + sum_k c_k exp(lambda_k t),
%       c_k = (C v_k)(w_k B)/lambda_k,
%   on a grid over 40 time constants of every mode (4001 points, 30 per
%   period of an oscillation), the
%   extrema at the roots of dy/dt (fzero), the rise crossings and the last
%   exit from the settling band refined by fzero. Discrete models: their
%   samples until the response has converged (MATLAB's discrete rules).
%   The limit t -> Inf counts: SettlingMin/Max include yfinal, and a
%   response whose |y| stays below |yfinal| has Peak = |yfinal| at
%   PeakTime = Inf.
%
%   S is a ny-by-nu struct array with stepinfo's fields, plus Scale (the
%   size of the channel's response, for tolerances) and PeakSure (false
%   when the peak is within 1e-8 Scale of |yfinal|: then Peak/PeakTime are
%   not checked). S = [] for models the closed form does not cover:
%   generalized, uncertain, improper or static models, unstable ones and
%   ones with poles on the stability boundary (to 1e-9, as ctrl),
%   eigenvector bases with condition above 1e6.
if nargin < 2 || isempty(st)
    st = 0.02;
end
if nargin < 3 || isempty(rt)
    rt = [0.1 0.9];
end
S = [];
T = [];
try
    if isa(sys, 'genss') || isa(sys, 'uss') || ~isa(sys, 'lti')
        return;
    end
    if hasdelay(sys)
        % discrete: delays absorbed; continuous input/output delays: the
        % zero-delay model's characteristics with the times after the step
        % moved by the total delay; internal delays: not covered
        if sys.Ts ~= 0
            sys = absorbDelay(sys);
        elseif isa(sys, 'ss') && ~isempty(sys.InternalDelay)
            return;
        else
            T = totaldelay(sys);
            sys.InputDelay = 0 * sys.InputDelay;
            sys.OutputDelay = 0 * sys.OutputDelay;
            if ~isa(sys, 'ss')
                sys.IODelay = 0 * sys.IODelay;
            end
        end
    end
    sys = ss(sys, 'explicit');
    [A, B, C, D] = ssdata(sys);
    Ts = sys.Ts;
catch
    return;
end
S = ip_n4_stepinfo_exact_abcd(A, B, C, D, Ts, st, rt);
if ~isempty(S) && ~isempty(T)
    f = intersect({'SettlingTime', 'TransientTime', 'PeakTime'}, fieldnames(S));
    for k = 1:numel(S)
        for i = 1:numel(f)
            S(k).(f{i}) = S(k).(f{i}) + T(k);
        end
    end
end
end

% ------------------------------------------------------------------------
function S = ip_n4_stepinfo_exact_abcd(A, B, C, D, Ts, st, rt)
S = [];
n = size(A, 1);
if n == 0
    return;
end
[V, L] = eig(A);
lam = diag(L);
% stable with the margin of ctrl (ctrl__stable_margin): undamped modes
% (poles on the boundary to rounding) are outside the closed form
if Ts == 0
    if any(real(lam) >= -1e-9 * max(1, abs(lam)))
        return;
    end
elseif any(abs(lam) >= 1 - 1e-9)
    return;
end
if cond(V) > 1e6
    return;
end
W = V \ eye(n);
[p, m] = size(D);
S = repmat(struct('RiseTime', NaN, 'SettlingTime', NaN, 'SettlingMin', NaN, ...
    'SettlingMax', NaN, 'Overshoot', NaN, 'Undershoot', NaN, 'Peak', NaN, ...
    'PeakTime', NaN, 'Scale', NaN, 'PeakSure', true), p, m);
for j = 1:m
    for i = 1:p
        if Ts == 0
            c = ((C(i, :) * V).' .* (W * B(:, j))) ./ lam;
            S(i, j) = chan_cont(lam, c, D(i, j), st, rt);
        else
            if Ts < 0
                Ts = 1;
            end
            S(i, j) = chan_disc(A, B(:, j), C(i, :), D(i, j), Ts, max(abs(lam)), st, rt);
        end
    end
end
end

% ------------------------------------------------------------------------
function s = chan_cont(lam, c, d, st, rt)
yf = d - real(sum(c));
Sc = max([abs(c); abs(yf - d)]);
s = struct('RiseTime', 0, 'SettlingTime', 0, 'SettlingMin', yf, 'SettlingMax', yf, ...
    'Overshoot', 0, 'Undershoot', 0, 'Peak', abs(yf), 'PeakTime', 0, 'Scale', 1, ...
    'PeakSure', true);
if Sc == 0
    return;
end
s.Scale = Sc;
yfun = @(t) yf + real(sum(c .* exp(lam * t)));
dfun = @(t) real(sum(c .* lam .* exp(lam * t)));
sig = -real(lam);
t = 0;
for k = 1:numel(sig)
    % 40 time constants, 30 points per period of an oscillation
    t = [t, linspace(0, 40 / sig(k), min(2e6, max(4001, ceil(200 * abs(lam(k)) / sig(k)))))]; %#ok<AGROW>
end
t = unique(t(:));
E = exp(t * lam.');
Y = yf + real(E * c);
G = real(E * (c .* lam));
opt = optimset('TolX', 0, 'Display', 'off');
kk = find(G(1:end-1) .* G(2:end) < 0);
ext = zeros(numel(kk), 1);
ye = zeros(numel(kk), 1);
for q = 1:numel(kk)
    ext(q) = fzero(dfun, [t(kk(q)) t(kk(q) + 1)], opt);
    ye(q) = yfun(ext(q));
end
[P, o] = sort([t; ext]);
YP = [Y; ye];
YP = YP(o);
% peak
ct = [0; ext];
cy = [Y(1); ye];
[pk, k] = max(abs(cy));
dpk = pk - abs(yf);
if dpk > 1e-8 * Sc
    s.Peak = pk;
    s.PeakTime = ct(k);
elseif dpk < -1e-8 * Sc
    s.Peak = abs(yf);
    s.PeakTime = Inf;
else
    s.Peak = pk;
    s.PeakTime = NaN;
    s.PeakSure = false;
end
% overshoot, undershoot
ymx = max([cy; yf]);
ymn = min([cy; yf]);
if yf > 0
    ex = ymx - yf;
    un = -ymn;
else
    ex = yf - ymn;
    un = ymx;
end
s.Overshoot = 100 * max(ex, 0) / abs(yf);
s.Undershoot = 100 * max(un, 0) / abs(yf);
% settling: the last exit from the band
emax = max(abs(cy - yf));
tol = st * emax;
kx = find(abs(YP - yf) > tol, 1, 'last');
if isempty(kx)
    s.SettlingTime = 0;
else
    s.SettlingTime = fzero(@(u) abs(yfun(u) - yf) - tol, [P(kx) P(kx + 1)], opt);
end
% rise and SettlingMin/Max (with the limit)
y0 = Y(1);
dy = yf - y0;
sg = sign(dy);
z = (YP - y0) * sg;
t10 = cross(rt(1), z, dy, P, yfun, y0, sg, opt);
t90 = cross(rt(2), z, dy, P, yfun, y0, sg, opt);
s.RiseTime = t90 - t10;
lv = y0 + rt(2) * dy;
aft = ye(ext >= t90);
s.SettlingMin = min([lv; yf; aft]);
s.SettlingMax = max([lv; yf; aft]);
end

function tc = cross(f, z, dy, P, yfun, y0, sg, opt)
% first crossing of the level f*|dy| (refined between the points)
kc = find(z >= f * abs(dy), 1);
if kc == 1
    tc = 0;
else
    tc = fzero(@(u) (yfun(u) - y0) * sg - f * abs(dy), [P(kc - 1) P(kc)], opt);
end
end

% ------------------------------------------------------------------------
function s = chan_disc(A, b, c, d, Ts, zmax, st, rt)
K = ceil(log(1e-17) / log(max(zmax, 1e-300))) + 20;
K = max(K, 20 + size(A, 1));
x = zeros(size(A, 1), 1);
Y = zeros(K, 1);
for k = 1:K
    Y(k) = c * x + d;
    x = A * x + b;
end
t = (0:K-1).' * Ts;
yf = d + c * ((eye(size(A, 1)) - A) \ b);
Sc = max([abs(Y - yf); abs(yf - d)]);
s = struct('RiseTime', 0, 'SettlingTime', 0, 'SettlingMin', yf, 'SettlingMax', yf, ...
    'Overshoot', 0, 'Undershoot', 0, 'Peak', abs(yf), 'PeakTime', 0, 'Scale', max(Sc, 1), ...
    'PeakSure', true);
if Sc == 0
    return;
end
% peak (first sample), or the limit
[pk, k] = max(abs(Y));
dpk = pk - abs(yf);
if dpk > 1e-8 * Sc
    s.Peak = pk;
    s.PeakTime = t(k);
elseif dpk < 1e-13 * Sc
    s.Peak = abs(yf);
    s.PeakTime = Inf;
else
    s.Peak = pk;
    s.PeakTime = NaN;
    s.PeakSure = false;
end
r = Y / yf;
s.Overshoot = 100 * max(0, max(r) - 1);
s.Undershoot = -100 * min(0, min(r));
e = abs(Y - yf);
tol = st * max(e);
kx = find(e > tol, 1, 'last');
if isempty(kx)
    s.SettlingTime = t(1);
else
    s.SettlingTime = t(kx + 1);
end
y0 = Y(1);
dy = yf - y0;
z = (Y - y0) * sign(dy);
i10 = find(z >= rt(1) * abs(dy), 1);
i90 = find(z >= rt(2) * abs(dy), 1);
s.RiseTime = t(i90) - t(i10);
s.SettlingMin = min([Y(i90:end); yf]);
s.SettlingMax = max([Y(i90:end); yf]);
end
