function o = ctrl_opts(op, args, spec)
%CTRL_OPTS  Options of an operation, in every form MATLAB has accepted
%   since R2019b.
%
%   o = ctrl_opts(op, args, spec)
%
%   spec : n-by-3 cell, one row per option: {field, names, default}. names
%          is a cell of every name MATLAB has used for the option in some
%          release (e.g. {'RiseTimeLimits', 'RiseTimeThreshold'}); field is
%          the field of o that receives the value.
%   args : what follows the positional arguments: name/value pairs (char
%          or string names, any letter case, a prefix that names one option
%          only, as MATLAB's name/value parsers accept) and option objects
%          or structs (stepDataOptions, RespConfig, robOptions, c2dOptions,
%          ...), whose properties are read by the same names. Properties
%          of an option object that name no option of spec are ignored;
%          unknown names in name/value pairs are an error.
%   o    : struct with one field per option (its default when not given)
%          and o.given_, the fields that were given.

o = struct();
for i = 1:size(spec, 1)
    o.(spec{i, 1}) = spec{i, 3};
end
o.given_ = {};
lower_names = cellfun(@(c) lower(c), spec(:, 2), 'UniformOutput', false);
i = 1;
while i <= numel(args)
    x = args{i};
    if isstring(x) && isscalar(x)
        x = char(x);
    end
    if ischar(x)
        if i == numel(args)
            error('ctrl:arg', '%s: the option ''%s'' has no value', op, x);
        end
        k = find_opt(op, x, lower_names, false);
        o.(spec{k, 1}) = strval(args{i + 1});
        o.given_{end+1} = spec{k, 1};
        i = i + 2;
    elseif isstruct(x) || isobject(x)
        try
            f = fieldnames(x);
        catch
            f = properties(x);
        end
        for q = 1:numel(f)
            k = find_opt(op, f{q}, lower_names, true);
            if ~isempty(k)
                o.(spec{k, 1}) = strval(x.(f{q}));
                o.given_{end+1} = spec{k, 1};
            end
        end
        i = i + 1;
    else
        error('ctrl:arg', '%s: unexpected argument of class %s', op, class(x));
    end
end
o.given_ = unique(o.given_);
end

function k = find_opt(op, name, lower_names, exact)
% option row named name: an exact name first, then a unique prefix (not
% for the properties of option objects)
nm = lower(name);
k = find(cellfun(@(c) any(strcmp(c, nm)), lower_names), 1);
if ~isempty(k) || exact
    return;
end
hit = find(cellfun(@(c) any(strncmp(c, nm, numel(nm))), lower_names));
if numel(hit) == 1 && ~isempty(nm)
    k = hit;
elseif isempty(hit)
    error('ctrl:arg', '%s: unknown option ''%s''', op, name);
else
    error('ctrl:arg', '%s: ''%s'' matches more than one option', op, name);
end
end

function v = strval(v)
if isstring(v) && isscalar(v)
    v = char(v);
end
end
