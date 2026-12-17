function Vq = ipcl_interpn(varargin)
%IPCL_INTERPN  N-D interpolation on a grid given by vectors (mrt library).
%   interpn is a C builtin of mrt (mrt_interpn.c) with the same steps; it
%   runs this file for the inputs it does not take (not real double, ...).
%   Vq = interpn(X1, ..., Xn, V, Xq1, ..., Xqn [, method [, extrapval]])
%   method: 'linear' (default), 'nearest', 'cubic' (Keys' cubic
%   convolution on equally spaced grids). Queries outside the grid give
%   extrapval (default NaN).
m = numel(varargin) + 1;
for k = 1:numel(varargin)
    if ischar(varargin{k})
        m = k;
        break;
    end
end
base = m - 1;
if numel(varargin) > base + 1 && ~ischar(varargin{end})
    xval = varargin{end};
elseif m <= numel(varargin) && numel(varargin) > m
    xval = varargin{m + 1};
else
    xval = NaN;
end
if base == 1
    error('mrt:notImplemented', 'interpn(V, ...) without grid vectors is not implemented.');
end
nd = (base - 1) / 2;
if nd ~= floor(nd)
    error('MATLAB:interpn:nargin', 'Wrong number of input arguments.');
end
method = 'linear';
if m <= numel(varargin)
    method = lower(varargin{m});
end
g = cell(1, nd);
for d = 1:nd
    g{d} = varargin{d}(:);
end
V = varargin{nd + 1};
q = cell(1, nd);
for d = 1:nd
    q{d} = varargin{nd + 1 + d};
end
Vq = zeros(size(q{1}));
sz = zeros(1, nd);
for d = 1:nd
    sz(d) = numel(g{d});
end
for k = 1:numel(q{1})
    s = zeros(1, nd);
    t = zeros(1, nd);
    out = false;
    for d = 1:nd
        v = q{d}(k);
        gd = g{d};
        n = sz(d);
        if isnan(v) || v < gd(1) || v > gd(n)
            out = true;
        end
        s(d) = seg(gd, n, v);
        t(d) = (v - gd(s(d))) / (gd(s(d) + 1) - gd(s(d)));
    end
    if out
        Vq(k) = xval;
        continue;
    end
    if strcmp(method, 'nearest')
        idx = cell(1, nd);
        for d = 1:nd
            v = q{d}(k);
            gd = g{d};
            if (v - gd(s(d))) < (gd(s(d) + 1) - v)
                idx{d} = s(d);
            else
                idx{d} = s(d) + 1;
            end
        end
        Vq(k) = V(lind(sz, cell2mat(idx)));
    elseif strcmp(method, 'cubic')
        Vq(k) = cub(V, sz, s, t, nd);
    elseif nd == 2
        Vq(k) = lin2(V, sz(1), s(1), s(2), t(1), t(2));
    elseif nd == 3
        Vq(k) = lin3(V, sz(1), sz(2), s(1), s(2), s(3), t(1), t(2), t(3));
    else
        Vq(k) = lin(V, sz, s, t, nd, zeros(1, nd));
    end
end
end

function s = seg(g, n, v)
if v < g(2)
    s = 1;
elseif v >= g(n - 1)
    s = n - 1;
else
    lo = 1;
    hi = n;
    while hi - lo > 1
        mid = floor((lo + hi) / 2);
        if v >= g(mid)
            lo = mid;
        else
            hi = mid;
        end
    end
    s = lo;
end
end

function r = lin(V, sz, s, t, d, off)
% interpolate along dimension d after the higher ones (the last dimension
% first, as MATLAB's griddedInterpolant does)
if d == 0
    r = V(lind(sz, s + off));
    return;
end
off0 = off;
off1 = off;
off1(d) = 1;
r0 = lin(V, sz, s, t, d - 1, off0);
r1 = lin(V, sz, s, t, d - 1, off1);
r = (1 - t(d)) * r0 + t(d) * r1;
end

function r = lin2(V, n1, s1, s2, t1, t2)
% lin for two dimensions (the same operations)
b = s1 + (s2 - 1) * n1;
r0 = (1 - t1) * V(b) + t1 * V(b + 1);
r1 = (1 - t1) * V(b + n1) + t1 * V(b + n1 + 1);
r = (1 - t2) * r0 + t2 * r1;
end

function r = lin3(V, n1, n2, s1, s2, s3, t1, t2, t3)
% lin for three dimensions (the same operations)
m = n1 * n2;
b = s1 + (s2 - 1) * n1 + (s3 - 1) * m;
r00 = (1 - t1) * V(b) + t1 * V(b + 1);
r01 = (1 - t1) * V(b + n1) + t1 * V(b + n1 + 1);
r0 = (1 - t2) * r00 + t2 * r01;
r10 = (1 - t1) * V(b + m) + t1 * V(b + m + 1);
r11 = (1 - t1) * V(b + m + n1) + t1 * V(b + m + n1 + 1);
r1 = (1 - t2) * r10 + t2 * r11;
r = (1 - t3) * r0 + t3 * r1;
end

function r = cub(V, sz, s, t, nd)
% Keys' cubic convolution (a = -0.5) with the boundary extension; the grid
% values inside the grid read directly
if nd == 2
    n1 = sz(1);
    n2 = sz(2);
    r = 0;
    for j = -1:2
        wx = keys(t(2) - j);
        jj = s(2) + j;
        acc = 0;
        for i = -1:2
            ii = s(1) + i;
            if ii >= 1 && ii <= n1 && jj >= 1 && jj <= n2
                v = V(ii + (jj - 1) * n1);
            else
                v = vext(V, sz, [ii, jj]);
            end
            acc = acc + keys(t(1) - i) * v;
        end
        r = r + wx * acc;
    end
elseif nd == 3
    n1 = sz(1);
    n2 = sz(2);
    n3 = sz(3);
    r = 0;
    for l = -1:2
        wz = keys(t(3) - l);
        ll = s(3) + l;
        accz = 0;
        for j = -1:2
            wx = keys(t(2) - j);
            jj = s(2) + j;
            acc = 0;
            for i = -1:2
                ii = s(1) + i;
                if ii >= 1 && ii <= n1 && jj >= 1 && jj <= n2 && ll >= 1 && ll <= n3
                    v = V(ii + (jj - 1) * n1 + (ll - 1) * (n1 * n2));
                else
                    v = vext(V, sz, [ii, jj, ll]);
                end
                acc = acc + keys(t(1) - i) * v;
            end
            accz = accz + wx * acc;
        end
        r = r + wz * accz;
    end
else
    error('mrt:notImplemented', 'interpn ''cubic'' is implemented for 2-D and 3-D only.');
end
end

function w = keys(s)
a = -0.5;
s = abs(s);
if s <= 1
    w = (a + 2) * s * s * s - (a + 3) * s * s + 1;
elseif s < 2
    w = a * s * s * s - 5 * a * s * s + 8 * a * s - 4 * a;
else
    w = 0;
end
end

function v = vext(V, sz, p)
% grid value with Keys' extension one node beyond each edge (the last
% dimension's extension outermost, as in interp2)
d = numel(p);
for k = d:-1:1
    if p(k) < 1
        p0 = p; p0(k) = 1;
        p1 = p; p1(k) = 2;
        p2 = p; p2(k) = 3;
        v = 3 * vext(V, sz, p0) - 3 * vext(V, sz, p1) + vext(V, sz, p2);
        return;
    elseif p(k) > sz(k)
        p0 = p; p0(k) = sz(k);
        p1 = p; p1(k) = sz(k) - 1;
        p2 = p; p2(k) = sz(k) - 2;
        v = 3 * vext(V, sz, p0) - 3 * vext(V, sz, p1) + vext(V, sz, p2);
        return;
    end
end
v = V(lind(sz, p));
end

function li = lind(sz, p)
% linear index of the subscripts p
li = p(1);
m = 1;
for k = 2:numel(p)
    m = m * sz(k - 1);
    li = li + (p(k) - 1) * m;
end
end
