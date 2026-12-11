function y = ipc_obj(op, x)
%IPC_OBJ  Control models across the MEX boundary of converted code.
%
%   S = ipc_obj('in', x)    model object -> struct the MEX gateway turns
%                           into an mrt object: S.mrt_object_ (class),
%                           S.p (ctrl data, the form of matlab/ctrl/mrt)
%                           and S.meta (the other properties)
%   x = ipc_obj('out', S)   that struct (from an mrt object) -> model
%
%   Called by the MEX files of ipc_build (mex/ipc/ipc_mex.c) for inputs
%   and outputs of the classes ss, tf, zpk, frd, genss, uss, tunableGain,
%   AnalysisPoint, ultidyn and realp; models inside cells, structs and
%   properties (Blocks, UserData) are converted by the gateway the same
%   way. Needs matlab/ctrl (ctrl_pack, ctrl_unpack), which it puts on the
%   path when it is missing. Model arrays, complex data and other classes
%   give an error (ctrl:unsupported); errors are returned as
%   struct('ipc_error_', {{identifier, message}}) for the gateway.
%
%   See also ipc_build.

if ~exist('ctrl_pack', 'file')
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(fileparts(here), 'ctrl'));
end
try
    switch op
        case 'in'
            y = obj_in(x);
        case 'out'
            y = obj_out(x);
        otherwise
            error('ipc:obj:op', 'Unknown operation: %s', op);
    end
catch e
    % the gateway raises it with the same identifier and message
    y = struct('ipc_error_', {{e.identifier, e.message}});
end
end

% ---- MATLAB model -> mrt object data --------------------------------------
function S = obj_in(x)
cls = class(x);
if numel(size(x)) > 2
    error('ctrl:unsupported', 'model arrays are not supported');
end
reg = ctrl_reg();
switch cls
    case {'ss', 'tf', 'zpk'}
        p = ctrl_pack(x, reg, true);
    case {'genss', 'uss'}
        [p, reg] = ctrl_pack(x, reg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        p = ctrl_pack(x, reg);
        p.blk(1).id = 1;
    case 'realp'
        p = ctrl_lftblock(4, 1, double(x.Value), 0);
    case 'frd'
        if any(x.InputDelay(:)) || any(x.OutputDelay(:)) || any(x.IODelay(:))
            error('ctrl:unsupported', 'frd models with time delays are not supported');
        end
        p = struct('cls', 'frd', 'resp', x.ResponseData, 'w', x.Frequency(:), 'Ts', x.Ts, ...
            'unit', x.FrequencyUnit);
    otherwise
        error('ctrl:unsupported', 'class %s is not supported', cls);
end
m = struct();
if any(strcmp(cls, {'genss', 'uss'}))
    % the object's own block list (the ids of p.blk); the gateway converts
    % the block objects
    m.reg_ = struct('names', {reg.names}, 'objs', {reg.objs});
end
if strcmp(cls, 'realp')
    m.Name = x.Name;
    m = nondef(m, x, 'Minimum', -Inf(size(x.Value)));
    m = nondef(m, x, 'Maximum', Inf(size(x.Value)));
    m = nondef(m, x, 'Free', true(size(x.Value)));
    m = nondef(m, x, 'Scale', ones(size(x.Value)));
    m = nondef(m, x, 'Info', []);
    S = struct('mrt_object_', cls, 'p', p, 'meta', m);
    return;
end
lone = any(strcmp(cls, {'tunableGain', 'AnalysisPoint', 'ultidyn'}));
if lone
    m.Name = x.Name;
    switch cls
        case 'tunableGain'
            g = x.Gain;
            v = g.Value;
            gm = struct();
            if ~isequal(g.Free, true(size(v)))
                gm.Free = g.Free;
            end
            if ~isequal(g.Minimum, -Inf(size(v)))
                gm.Minimum = g.Minimum;
            end
            if ~isequal(g.Maximum, Inf(size(v)))
                gm.Maximum = g.Maximum;
            end
            if ~isequal(g.Scale, ones(size(v)))
                gm.Scale = g.Scale;
            end
            if ~isempty(fieldnames(gm))
                m.Gain = gm;
            end
        case 'AnalysisPoint'
            m.Location = cellstr(x.Location);
            m.Location = m.Location(:);
        case 'ultidyn'
            m = nondef(m, x, 'Type', 'GainBounded');
            m = nondef(m, x, 'Bound', 1);
            m = nondef(m, x, 'SampleStateDimension', 1);
            m = nondef(m, x, 'SampleMaxFrequency', Inf);
    end
elseif ~isempty(x.Name)
    m.Name = x.Name;
end
m = names_in(m, x, 'InputName');
m = names_in(m, x, 'OutputName');
m = names_in(m, x, 'InputUnit');
m = names_in(m, x, 'OutputUnit');
if any(strcmp(cls, {'ss', 'genss', 'uss'}))
    m = names_in(m, x, 'StateName');
    m = names_in(m, x, 'StateUnit');
end
m = groups_in(m, x, 'InputGroup');
m = groups_in(m, x, 'OutputGroup');
if ~isempty(x.Notes)
    n = x.Notes;
    if isstring(n)
        n = cellstr(n);
    end
    m.Notes = n(:);
end
if ~isempty(x.UserData)
    m.UserData = x.UserData;
end
m = nondef(m, x, 'TimeUnit', 'seconds');
if any(strcmp(cls, {'ss', 'tf', 'zpk', 'frd', 'genss', 'uss'}))
    sg = x.SamplingGrid;
    if isstruct(sg) && ~isempty(fieldnames(sg))
        m.SamplingGrid = sg;
    end
end
switch cls
    case 'ss'
        if x.Scaled
            m.Scaled = true;
        end
    case {'tf', 'zpk'}
        if x.Ts == 0
            m = nondef(m, x, 'Variable', 's');
        else
            m = nondef(m, x, 'Variable', 'z');
        end
        if strcmp(cls, 'zpk')
            m = nondef(m, x, 'DisplayFormat', 'roots');
        end
end
S = struct('mrt_object_', cls, 'p', p, 'meta', m);
end

function m = nondef(m, x, f, def)
v = x.(f);
if isstring(v)
    v = char(v);
end
if ~isequal(v, def)
    m.(f) = v;
end
end

function m = names_in(m, x, f)
v = x.(f);
if isstring(v)
    v = cellstr(v);
end
if iscell(v) && any(~cellfun(@isempty, v(:)))
    m.(f) = v(:);
end
end

function m = groups_in(m, x, f)
v = x.(f);
if isstruct(v) && ~isempty(fieldnames(v))
    m.(f) = v;
end
end

% ---- mrt object data -> MATLAB model --------------------------------------
function x = obj_out(S)
cls = S.mrt_object_;
p = S.p;
m = S.meta;
if ~isstruct(m)
    m = struct();
end
switch cls
    case {'ss', 'tf', 'zpk', 'frd'}
        p.cls = cls;
        x = ctrl_unpack(p);
    case {'genss', 'uss'}
        if isfield(m, 'reg_')
            reg = struct('names', {m.reg_.names}, 'objs', {m.reg_.objs});
        else
            reg = ctrl_reg();
        end
        p.cls = cls;
        x = ctrl_unpack(p, reg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        obj = [];
        if strcmp(cls, 'AnalysisPoint') && isfield(m, 'Location')
            obj = struct('Location', {m.Location});
        end
        p.blk(1).id = 1;
        p.cls = cls;
        x = ctrl_unpack(p, struct('names', {{field_or(m, 'Name', '')}}, 'objs', {{obj}}));
        if strcmp(cls, 'tunableGain') && isfield(m, 'Gain')
            g = m.Gain;
            f = fieldnames(g);
            for i = 1:numel(f)
                x.Gain.(f{i}) = g.(f{i});
            end
        end
    case 'realp'
        x = realp(field_or(m, 'Name', ''), p.blk(1).value);
        f = {'Minimum', 'Maximum', 'Free', 'Scale', 'Info'};
        for i = 1:numel(f)
            if isfield(m, f{i})
                x.(f{i}) = m.(f{i});
            end
        end
        return;
    otherwise
        error('ctrl:unsupported', 'class %s cannot be returned to MATLAB', cls);
end
if ~strcmp(class(x), cls)
    % ctrl_unpack gives the class MATLAB's operations give; the class of
    % the mrt object (that of the converted code) wins
    x = feval(cls, x);
end
[ny, nu] = size(x);
skip = {'reg_', 'Gain', 'Location'};
f = fieldnames(m);
for i = 1:numel(f)
    if any(strcmp(f{i}, skip))
        continue;
    end
    v = m.(f{i});
    switch f{i}
        case {'InputName', 'InputUnit'}
            if numel(v) ~= nu
                continue;
            end
        case {'OutputName', 'OutputUnit'}
            if numel(v) ~= ny
                continue;
            end
        case {'StateName', 'StateUnit'}
            if numel(v) ~= order(x)
                continue;
            end
    end
    x.(f{i}) = v;
end
end

function v = field_or(m, f, def)
if isfield(m, f)
    v = m.(f);
else
    v = def;
end
end
