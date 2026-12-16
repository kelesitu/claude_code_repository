function [F, TF] = fillmissing(A, method, varargin)
%FILLMISSING  Fill missing entries (mrt library): fillmissing(A, method
%   [, v | window][, dim][, 'EndValues', ev][, 'SamplePoints', x]).
%   method: 'constant' (value v), 'previous', 'next', 'nearest',
%   'linear', 'spline', 'pchip', 'makima', 'movmean' or 'movmedian'
%   (window); ev: 'extrap' (default), 'previous', 'next', 'nearest',
%   'none' or a constant. Vectors are filled along their length,
%   matrices along dim (1 by default). TF marks the filled entries.
if ~ischar(method)
    error('MATLAB:fillmissing:MethodInvalid', 'Fill method must be ''constant'', ''previous'', ''next'', ''nearest'', ''linear'', ''spline'', ''pchip'', ''makima'', ''movmean'', or ''movmedian''.');
end
method = lower(method);
known = {'constant', 'previous', 'next', 'nearest', 'linear', 'spline', 'pchip', ...
    'makima', 'movmean', 'movmedian'};
if ~any(strcmp(method, known))
    error('MATLAB:fillmissing:MethodInvalid', 'Fill method must be ''constant'', ''previous'', ''next'', ''nearest'', ''linear'', ''spline'', ''pchip'', ''makima'', ''movmean'', or ''movmedian''.');
end
k = 1;
val = [];
if any(strcmp(method, {'constant', 'movmean', 'movmedian'}))
    if isempty(varargin)
        error('MATLAB:fillmissing:MissingValue', 'The fill method requires a value.');
    end
    val = varargin{1};
    k = 2;
end
dim = 0;
ev = 'extrap';
sp = [];
while k <= numel(varargin)
    a = varargin{k};
    if ischar(a)
        if k == numel(varargin)
            error('MATLAB:fillmissing:NameValuePairs', 'Name-value arguments must come in pairs.');
        end
        if strcmpi(a, 'EndValues')
            ev = varargin{k + 1};
            if ischar(ev)
                ev = lower(ev);
                if ~any(strcmp(ev, {'extrap', 'previous', 'next', 'nearest', 'none'}))
                    error('MATLAB:fillmissing:EndValuesInvalid', 'Invalid EndValues.');
                end
            end
        elseif strcmpi(a, 'SamplePoints')
            sp = varargin{k + 1};
            sp = sp(:);
        else
            error('MATLAB:fillmissing:NameValueNames', 'Unknown name-value argument.');
        end
        k = k + 2;
    else
        dim = a;
        k = k + 1;
    end
end
if ~ismatrix(A)
    error('MATLAB:fillmissing:NDArrays', 'Input must be a vector or a matrix.');
end
if dim == 0
    if isrow(A)
        dim = 2;
    else
        dim = 1;
    end
end
M = ismissing(A);
F = A;
if dim == 1
    nv = size(A, 2);
    n = size(A, 1);
else
    nv = size(A, 1);
    n = size(A, 2);
end
if isempty(sp)
    x = (1:n)';
else
    if numel(sp) ~= n
        error('MATLAB:fillmissing:SamplePointsLength', 'Sample points must match the length of the data.');
    end
    x = double(sp);
end
TF = false(size(A));
for j = 1:nv
    if dim == 1
        idx = (1:n)' + (j - 1) * n;
    else
        idx = j + ((1:n)' - 1) * nv;
    end
    m = M(idx);
    if ~any(m)
        continue;
    end
    col = A(idx);
    [col, fil] = doldur(col(:), m(:), x, method, val, ev);
    if iscell(A)
        for q = 1:n
            F{idx(q)} = col{q};
        end
    else
        F(idx) = col;
    end
    TF(idx) = fil;
end
end

function [y, fil] = doldur(y, m, x, method, val, ev)
n = numel(y);
g = find(~m);
mi = find(m);
src = zeros(n, 1);                  % index of the value that fills (0: none)
yv = [];                            % numeric fill values for interpolation methods
isnum = ~(iscell(y) || ischar(y));
switch method
    case 'constant'
        if iscell(y)
            for q = 1:numel(mi)
                y{mi(q)} = val;
            end
        else
            y(mi) = val;
        end
        fil = m;
        return;
    case {'previous', 'next', 'nearest'}
        src = kaynak(g, mi, x, method);
    case {'linear', 'spline', 'pchip', 'makima'}
        if ~isnum
            error('MATLAB:fillmissing:MethodInvalidForChar', 'Interpolation methods need numeric data.');
        end
        yv = NaN(n, 1);
        inside = mi(mi > min([g; Inf]) & mi < max([g; -Inf]));
        if numel(g) >= 2
            yv(inside) = interp1(x(g), double(y(g)), x(inside), method);
            if ischar(ev) && strcmp(ev, 'extrap')
                outside = setdiff(mi, inside);
                yv(outside) = interp1(x(g), double(y(g)), x(outside), method, 'extrap');
            end
        end
        src(inside) = -1;
        if ischar(ev) && strcmp(ev, 'extrap') && numel(g) >= 2
            src(mi) = -1;
        end
    case {'movmean', 'movmedian'}
        if ~isnum
            error('MATLAB:fillmissing:MethodInvalidForChar', 'Moving-window methods need numeric data.');
        end
        yv = NaN(n, 1);
        if isscalar(val)
            if x(end) - x(1) == n - 1 && all(diff(x) == 1)
                kb = floor(val / 2);         % MATLAB: even k is one longer behind
                kf = val - kb - 1;
                if rem(val, 2) == 1
                    kf = kb;
                end
            else
                kb = val / 2;
                kf = val / 2;
            end
        else
            kb = val(1);
            kf = val(2);
        end
        yd = double(y);
        for q = 1:numel(mi)
            i = mi(q);
            w = ~m & x >= x(i) - kb & x <= x(i) + kf;
            if any(w)
                if strcmp(method, 'movmean')
                    yv(i) = mean(yd(w));
                else
                    yv(i) = median(yd(w));
                end
            end
        end
        src(mi(~isnan(yv(mi)))) = -1;
end
% end values outside the first/last non-missing entry
if ~isempty(g)
    ends = mi(mi < g(1) | mi > g(end));
else
    ends = mi;
end
if ~(ischar(ev) && strcmp(ev, 'extrap'))
    src(ends) = 0;
    if ischar(ev)
        if ~strcmp(ev, 'none') && ~isempty(g)
            s2 = kaynak(g, ends, x, ev);
            src(ends) = s2(ends);
        end
    else
        for q = 1:numel(ends)
            if iscell(y)
                y{ends(q)} = ev;
            else
                y(ends(q)) = ev;
            end
        end
        src(ends) = -2;
    end
end
fil = false(n, 1);
yo = y;
for q = 1:numel(mi)
    i = mi(q);
    if src(i) > 0
        if iscell(y)
            y{i} = yo{src(i)};
        else
            y(i) = yo(src(i));
        end
        fil(i) = true;
    elseif src(i) == -1
        y(i) = yv(i);
        fil(i) = ~isnan(yv(i));
    elseif src(i) == -2
        fil(i) = true;
    end
end
end

function src = kaynak(g, mi, x, method)
% index of the previous/next/nearest non-missing entry for each in mi
src = zeros(max([g; mi; 0]), 1);
for q = 1:numel(mi)
    i = mi(q);
    p = g(g < i);
    nx = g(g > i);
    switch method
        case 'previous'
            if ~isempty(p)
                src(i) = p(end);
            end
        case 'next'
            if ~isempty(nx)
                src(i) = nx(1);
            end
        otherwise
            if isempty(p) && ~isempty(nx)
                src(i) = nx(1);
            elseif isempty(nx) && ~isempty(p)
                src(i) = p(end);
            elseif ~isempty(p)
                if x(nx(1)) - x(i) <= x(i) - x(p(end))
                    src(i) = nx(1);
                else
                    src(i) = p(end);
                end
            end
    end
end
end
