function y = movsum(x, k, varargin)
%MOVSUM  Moving sum (mrt library): window k (scalar) or [kb kf], optional
%   dimension, 'omitnan'/'includenan', 'Endpoints','shrink'.
dim = 0;
omit = false;
i = 1;
while i <= numel(varargin)
    a = varargin{i};
    if ischar(a)
        if strcmpi(a, 'omitnan')
            omit = true;
        elseif strcmpi(a, 'includenan')
            omit = false;
        elseif strcmpi(a, 'Endpoints')
            i = i + 1;
            if ~strcmpi(varargin{i}, 'shrink')
                error('mrt:notImplemented', 'movsum: only ''Endpoints'',''shrink'' is implemented.');
            end
        end
    else
        dim = a;
    end
    i = i + 1;
end
if dim == 0
    dim = find(size(x) ~= 1, 1);
    if isempty(dim)
        dim = 1;
    end
end
if isscalar(k)
    if mod(k, 2) == 1
        kb = (k - 1) / 2;
        kf = kb;
    else
        kb = k / 2;
        kf = k / 2 - 1;
    end
else
    kb = k(1);
    kf = k(2);
end
kb = floor(kb);
kf = floor(kf);
sz = size(x);
if dim > numel(sz)
    sz(end + 1:dim) = 1;
end
n = sz(dim);
pre = prod(sz(1:dim - 1));
post = prod(sz(dim + 1:end));
xr = reshape(x, pre, n, post);
yr = zeros(pre, n, post, 'like', x);
for q = 1:post
    for p = 1:pre
        for j = 1:n
            lo = max(1, j - kb);
            hi = min(n, j + kf);
            s = 0;
            for t = lo:hi
                v = xr(p, t, q);
                if ~(omit && isnan(v))
                    s = s + v;
                end
            end
            yr(p, j, q) = s;
        end
    end
end
y = reshape(yr, size(x));
end
