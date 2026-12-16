function varargout = gradient(f, varargin)
%GRADIENT  Numerical gradient (mrt library; same operations as MATLAB).
%   [FX, FY, ...] = gradient(F[, h] | [, hx, hy, ...]); a spacing is a
%   scalar or a vector of coordinates.
rflag = false;
if isvector(f)
    ndim = 1;
    if size(f, 2) > 1
        f = f(:);
        rflag = true;
    end
else
    ndim = ndims(f);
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
        order = [2 1 3:ndim];      % hx is the 2nd dimension, hy the 1st
    else
        order = 1;
    end
    for k = 1:ndim
        h = varargin{k};
        d = order(k);
        if isscalar(h)
            loc{d} = h * (1:siz(d));
        else
            if numel(h) ~= siz(d)
                error('MATLAB:gradient:InvalidGridSpacing', 'Spacing values must be scalars or vectors of the same length as the corresponding dimension of F.');
            end
            loc{d} = h;
        end
    end
else
    error('MATLAB:gradient:InvalidInputs', 'Invalid inputs to gradient.');
end
varargout = cell(1, ndim);
g = zeros(size(f), class(f));
h = loc{1}(:);
n = siz(1);
if n > 1
    g(1, :) = (f(2, :) - f(1, :)) / (h(2) - h(1));
    g(n, :) = (f(n, :) - f(n - 1, :)) / (h(end) - h(end - 1));
end
if n > 2
    g(2:n - 1, :) = bsxfun(@rdivide, f(3:n, :) - f(1:n - 2, :), h(3:n) - h(1:n - 2));
end
varargout{1} = g;
for k = 2:ndim
    n = siz(k);
    newsiz = [prod(siz(1:k - 1)) siz(k) prod(siz(k + 1:end))];
    nf = reshape(f, newsiz);
    h = reshape(loc{k}, 1, []);
    g = zeros(size(nf), class(f));
    if n > 1
        g(:, 1, :) = (nf(:, 2, :) - nf(:, 1, :)) / (h(2) - h(1));
        g(:, n, :) = (nf(:, n, :) - nf(:, n - 1, :)) / (h(end) - h(end - 1));
    end
    if n > 2
        h = h(3:n) - h(1:n - 2);
        g(:, 2:n - 1, :) = bsxfun(@rdivide, nf(:, 3:n, :) - nf(:, 1:n - 2, :), h);
    end
    varargout{k} = reshape(g, siz);
end
if ndim > 1
    t = varargout{1};
    varargout{1} = varargout{2};
    varargout{2} = t;
elseif rflag
    varargout{1} = varargout{1}.';
end
if nargout > ndim
    error('MATLAB:nargoutchk:tooManyOutputs', 'Too many output arguments.');
end
end
