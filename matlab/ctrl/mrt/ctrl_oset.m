function x = ctrl_oset(x, name, v)
%CTRL_OSET  (mrt) x.name = v for a model object x.
%
%   Checks and expands the value as MATLAB does (one name per channel, a
%   single name 'u' on several channels becomes u(1), u(2), ...; scalar
%   delays apply to every channel) and stores it in the ctrl data or the
%   properties struct of the object.
%
%   Part of the Control glue (mrt_ctrlglue.c): x.name = v in converted
%   code.

cls = class(x);
[~, prop] = ctrl_props(cls, name);
[p, m] = ctrl_odata(x);
[ny, nu] = ctrl_dims(p);
switch prop
    case {'A', 'B', 'C', 'D', 'E'}
        if isfield(p, 'delay') && ~isempty(p.delay.tau)
            error('ctrl:unsupported', 'setting %s of a model with internal delays is not supported', prop);
        end
        p.(prop) = full(double(v));
        if strcmp(prop, 'E') && ~isempty(p.E) && isequal(p.E, eye(size(p.A, 1)))
            p.E = [];
        end
        check_ss(p);
    case 'Ts'
        if ~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ~(v >= 0 || v == -1)
            error('Control:ltiobject:setLTI1', ...
                'The value of the "Ts" property must be a positive number, 0, or -1.');
        end
        if isfield(p, 'M')
            p.M.Ts = double(v);
            if isfield(p, 'value') && isstruct(p.value)
                p.value.Ts = double(v);
            end
        else
            p.Ts = double(v);
        end
    case {'InputName', 'InputUnit'}
        m.(prop) = channel_names(v, nu, prop, 'input');
    case {'OutputName', 'OutputUnit'}
        m.(prop) = channel_names(v, ny, prop, 'output');
    case {'StateName', 'StateUnit'}
        m.(prop) = channel_names(v, ctrl_nstates(p), prop, 'state');
    case {'InputGroup', 'OutputGroup', 'SamplingGrid', 'Notes', 'UserData', 'Name', ...
            'TimeUnit', 'Scaled', 'Variable', 'DisplayFormat', 'Type', 'Bound', ...
            'SampleStateDimension', 'SampleMaxFrequency', 'Location', 'Minimum', 'Maximum', ...
            'Free', 'Scale', 'Info'}
        if any(strcmp(prop, {'Name', 'TimeUnit', 'Variable', 'DisplayFormat', 'Type'})) && ...
                ~(ischar(v) && (isrow(v) || isempty(v)))
            error('Control:ltiobject:setLTI2', 'The "%s" property must be set to a character vector.', prop);
        end
        if strcmp(prop, 'Notes') && ischar(v)
            v = {v};
        end
        m.(prop) = v;
    case 'InputDelay'
        p = set_delay(p, 'Ti', expand(v, [nu 1], prop));
    case 'OutputDelay'
        p = set_delay(p, 'To', expand(v, [ny 1], prop));
    case 'IODelay'
        p = set_delay(p, 'Tio', expand(v, [ny nu], prop));
    case 'Numerator'
        p.num = rows_cell(v, 'Numerator');
    case 'Denominator'
        p.den = rows_cell(v, 'Denominator');
    case 'Z'
        p.z = cols_cell(v);
    case 'P'
        p.p = cols_cell(v);
    case 'K'
        p.k = double(v);
    case {'Gain', 'Value'}
        if strcmp(prop, 'Gain')
            if ~isstruct(v) || ~isfield(v, 'Value')
                error('ctrl:arg', 'Gain must be a parameter with the field Value');
            end
            m.Gain = rmfield(v, 'Value');
            val = full(double(v.Value));
        else
            val = full(double(v));
        end
        if ~isequal(size(val), size(p.blk(1).value))
            error('Control:general:InvalidBlockValue', ...
                'The value of block "%s" must be a %d-by-%d matrix.', m.Name, ...
                size(p.blk(1).value, 1), size(p.blk(1).value, 2));
        end
        p.blk(1).value = val;
        p.value = ctrl_mex('getValue', rmfield_if(p, 'value'));
    case 'Open'
        o = logical(v(:));
        if numel(o) ~= p.blk(1).ny
            error('ctrl:arg', 'Open must have one entry per channel');
        end
        p.blk(1).value = diag(double(~o));
        p.value = ctrl_mex('getValue', rmfield_if(p, 'value'));
    case {'Blocks', 'Uncertainty'}
        p = set_blocks(p, m, v);
    otherwise
        error('ctrl:unsupported', 'setting the property %s of %s models is not supported', prop, cls);
end
x = ctrl_onew(cls, p, m);
end

function p = rmfield_if(p, f)
if isfield(p, f)
    p = rmfield(p, f);
end
end

function check_ss(p)
nx = size(p.A, 1);
[ny, nu] = size(p.D);
if size(p.A, 2) ~= nx || size(p.B, 1) ~= nx || size(p.C, 2) ~= nx || size(p.B, 2) ~= nu || ...
        size(p.C, 1) ~= ny || (~isempty(p.E) && ~isequal(size(p.E), [nx nx]))
    error('Control:ltiobject:ssProperties2', ...
        'The values of the "a", "b", "c", "d", and "e" properties must be matrices of compatible sizes.');
end
end

function c = channel_names(v, n, prop, what)
% n-by-1 cell of names: a single name on several channels is expanded
% to name(1), ..., name(n)
if ischar(v) && (isrow(v) || isempty(v))
    if n == 1 || isempty(v)
        c = repmat({v}, n, 1);
        if isempty(v)
            c = repmat({''}, n, 1);
        end
    else
        c = arrayfun(@(i) sprintf('%s(%d)', v, i), (1:n)', 'UniformOutput', false);
    end
    return;
end
if iscellstr(v) && numel(v) == n
    c = v(:);
    return;
end
if iscell(v) && isempty(v) && n == 0
    c = cell(0, 1);
    return;
end
if strcmp(what, 'state')
    error('Control:ltiobject:ssProperties05', ...
        'The "%s" property must be set to a vector of names (one per state).', prop);
end
error('Control:ltiobject:ltiProperties05', ...
    'Property "%s" must specify one name per %s channel. Type "help DynamicSystem.%s" for more information.', ...
    prop, what, prop);
end

function v = expand(v, sz, prop)
v = double(v);
if isscalar(v)
    v = repmat(v, sz);
elseif numel(v) == prod(sz)
    v = reshape(v, sz);
else
    error('Control:ltiobject:setLTI3', 'The "%s" property must be a vector with one entry per channel.', prop);
end
if any(v(:) < 0) || ~all(isfinite(v(:)))
    error('Control:ltiobject:setLTI4', 'The "%s" property must contain nonnegative finite numbers.', prop);
end
end

function p = set_delay(p, f, v)
[ny, nu] = ctrl_dims(p);
if isfield(p, 'blk')
    error('ctrl:unsupported', 'setting delays of %s models is not supported', p.cls);
end
if isfield(p, 'delay')
    d = p.delay;
else
    d = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), 'tau', zeros(0, 1));
end
if strcmp(f, 'Tio') && strcmp(p.cls, 'ss')
    error('Control:ltiobject:setLTI5', 'The "IODelay" property is not available for state-space models.');
end
d.(f) = v;
p.delay = d;
if ~(any(d.Ti(:)) || any(d.To(:)) || any(d.Tio(:)) || ~isempty(d.tau))
    p = rmfield(p, 'delay');
end
end

function c = rows_cell(v, what)
if isnumeric(v)
    c = {double(v(:).')};
elseif iscell(v)
    c = cellfun(@(r) double(r(:).'), v, 'UniformOutput', false);
else
    error('ctrl:arg', 'the %s must be a vector or a cell of vectors', what);
end
end

function c = cols_cell(v)
if isnumeric(v)
    c = {double(v(:))};
else
    c = cellfun(@(r) double(r(:)), v, 'UniformOutput', false);
end
end

function p = set_blocks(p, m, v)
% new block values from a struct of blocks (or values)
if ~isstruct(v) || ~isfield(m, 'reg_')
    error('ctrl:arg', 'Blocks must be a struct of blocks');
end
f = fieldnames(v);
for i = 1:numel(f)
    k = find(strcmp(m.reg_.names, f{i}), 1);
    if isempty(k)
        continue;
    end
    b = v.(f{i});
    if isobject(b)
        q = ctrl_odata(b);
        val = q.blk(1).value;
    else
        val = full(double(b));
    end
    for j = 1:numel(p.blk)
        if p.blk(j).type ~= 5 && p.blk(j).id == k
            p.blk(j).value = val;
        end
    end
end
p.value = ctrl_mex('getValue', rmfield_if(p, 'value'));
end
