function v = del2(f, varargin)
%DEL2  Discrete Laplacian (mrt library; same operations as MATLAB):
%   L = del2(U[, h] | [, hx, hy, ...]).
if isvector(f)
    ndim = 1;
    cflag = size(f, 2) > 1 && size(f, 1) == 1;
    if cflag
        f = f(:);
    end
else
    ndim = ndims(f);
    cflag = false;
end
siz = size(f);
loc = cell(1, ndim);
if isempty(varargin)
    for k = 1:ndim
        loc{k} = 1:siz(k);
    end
elseif numel(varargin) == 1 && isscalar(varargin{1})
    for k = 1:ndim
        loc{k} = varargin{1} * (1:siz(k));
    end
elseif numel(varargin) == ndim
    if ndim > 1
        order = [2 1 3:ndim];
    else
        order = 1;
    end
    for k = 1:ndim
        h = varargin{k};
        d = order(k);
        if isscalar(h)
            loc{d} = h * (1:siz(d));
        else
            loc{d} = h;
        end
    end
else
    error('MATLAB:del2:InvalidInputs', 'Invalid inputs to del2.');
end
if ndim == 1
    perm = [1 2];
else
    perm = [2:ndim 1];
end
v = zeros(size(f), class(f));
nd = ndims(f);
for k = 1:ndim
    sz = size(f);
    n = sz(1);
    p = prod(sz(2:end));
    f2 = reshape(f, n, p);
    h = diff(loc{k}(:));
    g = zeros(n, p, class(f));
    if n > 2
        g(2:n - 1, :) = bsxfun(@rdivide, bsxfun(@rdivide, diff(f2(2:n, :)), h(2:n - 1)) - ...
            bsxfun(@rdivide, diff(f2(1:n - 1, :)), h(1:n - 2)), h(2:n - 1) + h(1:n - 2));
    end
    if n > 3
        g(1, :) = g(2, :) * (h(1) + h(2)) / h(2) - g(3, :) * h(1) / h(2);
        g(n, :) = -g(n - 2, :) * h(n - 1) / h(n - 2) + g(n - 1, :) * (h(n - 1) + h(n - 2)) / h(n - 2);
    elseif n == 3
        g(1, :) = g(2, :);
        g(n, :) = g(2, :);
    else
        g(1, :) = 0;
        g(n, :) = 0;
    end
    g = reshape(g, sz);
    if ndim == 1
        v = v + g;
    else
        v = v + ipermute(g, [k:ndim 1:k - 1]);
    end
    f = permute(f, perm);
end
v = v ./ nd;
if cflag
    v = v.';
end
end
