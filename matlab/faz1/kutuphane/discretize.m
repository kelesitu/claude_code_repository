function y = discretize(x, edges, varargin)
%DISCRETIZE  Bin numbers of data (mrt library): y = discretize(x, edges
%   [, values][, 'IncludedEdge', 'left' | 'right']). Values outside the
%   edges give NaN; the last bin includes both of its edges.
values = [];
right = false;
k = 1;
if k <= numel(varargin) && ~ischar(varargin{k})
    values = varargin{k};
    k = k + 1;
end
while k <= numel(varargin)
    if k + 1 > numel(varargin) || ~strcmpi(varargin{k}, 'IncludedEdge')
        error('MATLAB:discretize:InvalidOption', 'Invalid parameter name.');
    end
    right = strcmpi(varargin{k + 1}, 'right');
    k = k + 2;
end
if isscalar(edges)
    nb = edges;
    xf = x(isfinite(x));
    lo = min(xf(:));
    hi = max(xf(:));
    if isempty(lo)
        lo = 0;
        hi = 1;
    end
    edges = linspace(lo, hi, nb + 1);
end
edges = edges(:).';
ne = numel(edges);
if ne < 2 || any(diff(edges) <= 0)
    error('MATLAB:discretize:InvalidSecondInput', 'Bin edges must be a vector that is real, numeric or logical, and monotonically increasing.');
end
if ~isempty(values) && numel(values) ~= ne - 1
    error('MATLAB:discretize:ValuesSizeMismatch', 'Values must have one element fewer than the number of edges.');
end
y = NaN(size(x));
for i = 1:numel(x)
    v = x(i);
    if isnan(v) || v < edges(1) || v > edges(ne)
        continue;
    end
    if right
        b = sum(edges < v);
        if b == 0
            b = 1;
        end
    else
        b = sum(edges <= v);
        if b == ne
            b = ne - 1;
        end
    end
    if isempty(values)
        y(i) = b;
    else
        y(i) = values(b);
    end
end
end
