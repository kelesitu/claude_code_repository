function [y, zf] = ipcl_filter(b, a, x, zi, dim)
%IPCL_FILTER  1-D digital filter, direct form II transposed (mrt library).
%   filter is a C builtin of mrt (mrt_filter.c) with the same steps; it
%   runs this file for the inputs it does not take (not real double, ...).
if a(1) == 0
    error('MATLAB:filter:firstElementOfDenominatorFilterIsZero', ...
        'First denominator filter coefficient must be non-zero.');
end
if nargin < 5 || isempty(dim)
    dim = find(size(x) ~= 1, 1);
    if isempty(dim)
        dim = 1;
    end
end
nb = numel(b);
na = numel(a);
L = max(nb, na);
bb = zeros(1, L);
aa = zeros(1, L);
bb(1:nb) = b;
aa(1:na) = a;
if aa(1) ~= 1
    bb = bb / aa(1);
    aa = aa / aa(1);
end
sz = size(x);
if dim > numel(sz)
    sz(end + 1:dim) = 1;
end
n = sz(dim);
pre = prod(sz(1:dim - 1));
post = prod(sz(dim + 1:end));
nv = pre * post;
if nargin < 4 || isempty(zi)
    Z = zeros(L - 1, nv);
else
    if isvector(zi)
        Z = repmat(zi(:), 1, nv);
    else
        Z = reshape(zi, L - 1, nv);
    end
end
xr = reshape(x, pre, n, post);
yr = zeros(pre, n, post);
if ~isreal(x) || ~isreal(bb) || ~isreal(aa) || ~isreal(Z)
    yr = complex(yr);
end
col = 0;
for q = 1:post
    for p = 1:pre
        col = col + 1;
        z = Z(:, col);
        for k = 1:n
            xk = xr(p, k, q);
            if L > 1
                yk = bb(1) * xk + z(1);
                for i = 2:L - 1
                    z(i - 1) = bb(i) * xk + z(i) - aa(i) * yk;
                end
                z(L - 1) = bb(L) * xk - aa(L) * yk;
            else
                yk = bb(1) * xk;
            end
            yr(p, k, q) = yk;
        end
        Z(:, col) = z;
    end
end
y = reshape(yr, size(x));
if nargout > 1
    if dim == 1 || nv == 1
        zf = Z;
    else
        zf = reshape(Z, [L - 1, sz(1:dim - 1), sz(dim + 1:end)]);
    end
end
end
