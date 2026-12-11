function v = ctrl_oget(x, name)
%CTRL_OGET  (mrt) v = x.name for a model object x.
%
%   Properties held in the ctrl data (A ... E, Ts, Numerator, Z, delays,
%   block values) are read from them; the others (names, units, groups,
%   Notes, UserData, ...) from the object's properties struct, with
%   MATLAB's defaults when they were never set.
%
%   Part of the Control glue (mrt_ctrlglue.c): x.name in converted code.

cls = class(x);
[~, prop] = ctrl_props(cls, name);
[p, m] = ctrl_odata(x);
v = getp(x, cls, prop, p, m);
end

function v = getp(x, cls, prop, p, m)
if any(strcmp(cls, {'realp'}))
    v = realp_prop(prop, p, m);
    return;
end
[ny, nu] = ctrl_dims(p);
switch prop
    case {'A', 'B', 'C', 'D', 'E'}
        if isfield(p, 'M')
            % genss / uss: the matrices of the current value (MATLAB: a
            % generalized matrix where they depend on the blocks)
            v = ctrl_call('getprop', x, prop);
            return;
        end
        v = p.(prop);
        if isfield(p, 'delay') && ~isempty(p.delay.tau)
            % the channels of the internal delays are not those of the model
            if strcmp(prop, 'B')
                v = v(:, 1:nu);
            elseif strcmp(prop, 'C')
                v = v(1:ny, :);
            elseif strcmp(prop, 'D')
                v = v(1:ny, 1:nu);
            end
        end
    case 'Ts'
        v = ts_of(p);
    case 'TimeUnit'
        v = field_or(m, prop, 'seconds');
    case {'InputName', 'InputUnit'}
        v = names_of(m, prop, nu);
    case {'OutputName', 'OutputUnit'}
        v = names_of(m, prop, ny);
    case {'StateName', 'StateUnit'}
        v = names_of(m, prop, ctrl_nstates(p));
    case {'InputGroup', 'OutputGroup', 'SamplingGrid'}
        v = field_or(m, prop, struct());
    case 'Notes'
        v = field_or(m, prop, cell(0, 1));
    case 'UserData'
        v = field_or(m, prop, []);
    case 'Name'
        v = field_or(m, prop, '');
    case 'Scaled'
        v = field_or(m, prop, false);
    case {'InputDelay', 'OutputDelay', 'InternalDelay'}
        v = delay_prop(prop, p, ny, nu);
    case 'IODelay'
        v = zeros(ny, nu);
        if isfield(p, 'delay') && ~isempty(p.delay.Tio)
            v = p.delay.Tio;
        end
    case 'Numerator'
        v = p.num;
    case 'Denominator'
        v = p.den;
    case 'Variable'
        if ts_of(p) == 0
            def = 's';
        else
            def = 'z';
        end
        v = field_or(m, prop, def);
    case 'Z'
        v = p.z;
    case 'P'
        v = p.p;
    case 'K'
        v = p.k;
    case 'DisplayFormat'
        v = field_or(m, prop, 'roots');
    case 'Frequency'
        v = p.w;
    case 'ResponseData'
        v = p.resp;
    case 'FrequencyUnit'
        v = p.unit;
    case {'Blocks', 'Uncertainty'}
        v = blocks_of(p, m, strcmp(prop, 'Uncertainty'));
    case 'NominalValue'
        v = ctrl_method('nominal', x);
    case 'Gain'
        val = p.blk(1).value;
        v = field_or(m, 'Gain', struct());
        v.Value = val;
        if ~isfield(v, 'Free')
            v.Free = true(size(val));
        end
        if ~isfield(v, 'Minimum')
            v.Minimum = -Inf(size(val));
        end
        if ~isfield(v, 'Maximum')
            v.Maximum = Inf(size(val));
        end
        if ~isfield(v, 'Scale')
            v.Scale = ones(size(val));
        end
    case 'Location'
        n = p.blk(1).ny;
        if isfield(m, 'Location')
            v = m.Location;
        elseif n == 1
            v = {field_or(m, 'Name', '')};
        else
            v = arrayfun(@(i) sprintf('%s(%d)', field_or(m, 'Name', ''), i), (1:n)', ...
                'UniformOutput', false);
        end
        v = v(:);
    case 'Open'
        v = diag(p.blk(1).value) == 0;
        v = v(:);
    case 'Type'
        v = field_or(m, prop, 'GainBounded');
    case 'Bound'
        v = field_or(m, prop, 1);
    case 'SampleStateDimension'
        v = field_or(m, prop, 1);
    case 'SampleMaxFrequency'
        v = field_or(m, prop, Inf);
    otherwise
        error('MATLAB:noSuchMethodOrField', ...
            'Unrecognized method, property, or field ''%s'' for class ''%s''.', prop, cls);
end
end

function v = delay_prop(prop, p, ny, nu)
% InputDelay / OutputDelay / InternalDelay: the field delay of ss/tf/zpk
% data; for genss / uss with delay blocks those of the model MATLAB makes
% (ctrl_lftdelays: delays of one input or output only are I/O delays)
Ti = zeros(nu, 1);
To = zeros(ny, 1);
tau = zeros(0, 1);
if isfield(p, 'delay')
    if ~isempty(p.delay.Ti)
        Ti = p.delay.Ti(:);
    end
    if ~isempty(p.delay.To)
        To = p.delay.To(:);
    end
    tau = p.delay.tau(:);
elseif isfield(p, 'blk') && ~isempty(p.occ) && any([p.blk(p.occ).type] == 5)
    [~, ~, ~, ~, ~, tau, ti, to] = ctrl_lftdelays(p);
    Ti = ti(1:nu);
    To = to(1:ny);
    tau = [tau(:); ti(nu + 1:end); to(ny + 1:end)];
    tau = tau(tau ~= 0);
end
switch prop
    case 'InputDelay'
        v = Ti;
    case 'OutputDelay'
        v = To;
    otherwise
        v = tau;
end
end

function v = realp_prop(prop, p, m)
val = p.blk(1).value;
switch prop
    case 'Name'
        v = field_or(m, 'Name', '');
    case 'Value'
        v = val;
    case 'Minimum'
        v = field_or(m, prop, -Inf(size(val)));
    case 'Maximum'
        v = field_or(m, prop, Inf(size(val)));
    case 'Free'
        v = field_or(m, prop, true(size(val)));
    case 'Scale'
        v = field_or(m, prop, ones(size(val)));
    otherwise
        v = field_or(m, prop, []);
end
end

function Ts = ts_of(p)
if isfield(p, 'M')
    Ts = p.M.Ts;
else
    Ts = p.Ts;
end
end

function v = field_or(m, f, def)
if isfield(m, f)
    v = m.(f);
else
    v = def;
end
end

function v = names_of(m, f, n)
% n-by-1 cell of character vectors ('' where not set)
if isfield(m, f) && numel(m.(f)) == n
    v = m.(f);
    v = v(:);
else
    v = repmat({''}, n, 1);
end
end

function v = blocks_of(p, m, uonly)
% struct of the blocks (field = block name, value = the block with its
% current value)
v = struct();
if ~isfield(m, 'reg_')
    return;
end
Ts = ts_of(p);
for k = 1:numel(m.reg_.names)
    j = find([p.blk.id] == k & [p.blk.type] ~= 5, 1);
    if isempty(j)
        continue;
    end
    b = p.blk(j);
    if uonly && b.type ~= 3
        continue;
    end
    obj = m.reg_.objs{k};
    names = {'tunableGain', 'AnalysisPoint', 'ultidyn', 'realp'};
    bcls = names{b.type};
    if isobject(obj) && strcmp(class(obj), bcls)
        [~, bm] = ctrl_odata(obj);
    else
        bm = struct();
        if isstruct(obj) && isfield(obj, 'Location')
            bm.Location = obj.Location;
        end
    end
    bm.Name = m.reg_.names{k};
    s = ctrl_lftblock(b.type, 1, b.value, Ts);
    v.(matlab_name(m.reg_.names{k})) = ctrl_onew(bcls, s, bm);
end
end

function n = matlab_name(n)
% a block name as a struct field name
n = regexprep(n, '[^A-Za-z0-9_]', '_');
if isempty(n) || ~isletter(n(1))
    n = ['x' n];
end
end
