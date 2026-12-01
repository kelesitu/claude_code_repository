function d = ip_n4_diff(a, b)
%IP_N4_DIFF  Largest relative difference between two ctrl_mex results
%   (numeric arrays, structs, cells; inf if the structure differs).
if isstruct(a)
    if ~isstruct(b) || ~isequal(size(a), size(b)) || ~isequal(sort(fieldnames(a)), sort(fieldnames(b)))
        d = inf;
        return;
    end
    d = 0;
    f = fieldnames(a);
    for i = 1:numel(a)
        for k = 1:numel(f)
            d = max(d, ip_n4_diff(a(i).(f{k}), b(i).(f{k})));
        end
    end
elseif iscell(a)
    if ~iscell(b) || ~isequal(size(a), size(b))
        d = inf;
        return;
    end
    d = 0;
    for i = 1:numel(a)
        d = max(d, ip_n4_diff(a{i}, b{i}));
    end
elseif ischar(a)
    if isequal(a, b)
        d = 0;
    else
        d = inf;
    end
else
    if ~isequal(size(a), size(b))
        d = inf;
    elseif isempty(a)
        d = 0;
    else
        x = double(a(:));
        y = double(b(:));
        fin = isfinite(x) & isfinite(y);
        if any(isfinite(x) ~= isfinite(y))
            d = inf;
        elseif ~any(fin)
            d = 0;
        else
            d = max(abs(x(fin) - y(fin))) / max(1, max(abs(y(fin))));
        end
    end
end
end
