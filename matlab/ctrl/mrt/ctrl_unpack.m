function x = ctrl_unpack(s, reg)
%CTRL_UNPACK  (mrt version) ctrl_mex data -> model object.
%
%   The version of matlab/ctrl/ctrl_unpack.m for converted code: the
%   object keeps the ctrl data as they are (ctrl_onew), so nothing is
%   rebuilt. genss/uss data get their own block list (names and block
%   objects from the registry reg), with the block ids mapped to it; ss
%   data with delay blocks only (LFT operations on delayed ss/tf/zpk)
%   become ss data with the field delay, as ctrl_pack(x, reg, true) gives.
%   Calls as in ctrl_unpack.m.
%
%   This file is converted to C with the Control glue (mrt_ctrlglue.c);
%   MATLAB uses matlab/ctrl/ctrl_unpack.m.

if ~isstruct(s) || ~isfield(s, 'cls') || numel(s) ~= 1
    x = s;              % numeric data, plain struct results (stepinfo, allmargin)
    return;
end
switch s.cls
    case {'ss', 'tf', 'zpk'}
        x = ctrl_onew(s.cls, clean_delay(s), struct());
    case {'genss', 'uss'}
        if nargin < 2
            error('ctrl:arg', 'the block registry is needed to rebuild %s', s.cls);
        end
        x = unpack_lft(s, reg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn', 'realp'}
        if nargin < 2
            error('ctrl:arg', 'the block registry is needed to rebuild %s', s.cls);
        end
        b = s.blk(1);
        m = block_meta(reg.names{b.id}, reg.objs{b.id}, s.cls);
        s.blk(1).id = 1;
        x = ctrl_onew(s.cls, s, m);
    case 'frd'
        x = ctrl_onew('frd', s, struct());
    case 'struct'
        x = s.val;
    case 'fields'
        nr = size(s.vals, 1);
        if nr > 1
            x = repmat(struct(), nr, 1);
        else
            x = struct();
            nr = 1;
        end
        for r = 1:nr
            for i = 1:numel(s.names)
                if nargin < 2
                    x(r).(s.names{i}) = ctrl_unpack(s.vals{r, i});
                else
                    x(r).(s.names{i}) = ctrl_unpack(s.vals{r, i}, reg);
                end
            end
        end
    otherwise
        error('ctrl:arg', 'unknown data class %s', s.cls);
end
end

function s = clean_delay(s)
% the field delay only when a delay is not zero (as ctrl_pack gives it)
if isfield(s, 'delay')
    d = s.delay;
    if isempty(d) || ~(any(d.Ti(:)) || any(d.To(:)) || any(d.Tio(:)) || ~isempty(d.tau))
        s = rmfield(s, 'delay');
    end
end
end

function m = block_meta(name, obj, cls)
% properties of a block object of class cls named name: those of the
% registered object when it is one
if isobject(obj) && strcmp(class(obj), cls)
    [~, m] = ctrl_odata(obj);
else
    m = struct();
    if isstruct(obj) && isfield(obj, 'Location')
        m.Location = obj.Location;
    end
end
m.Name = name;
end

function x = unpack_lft(s, reg)
nocc = numel(s.occ);
types = zeros(1, nocc);
for q = 1:nocc
    types(q) = s.blk(s.occ(q)).type;
end
if ~any(types ~= 5) && s.kind == 0
    if nocc == 0
        x = ctrl_onew('ss', s.M, struct());
    else
        x = ctrl_onew('ss', dlft_ss(s), struct());
    end
    return;
end
% the object's own block list: the blocks in order of first use
ids = zeros(1, 0);
for k = 1:numel(s.blk)
    if s.blk(k).type ~= 5 && ~any(ids == s.blk(k).id)
        ids(end + 1) = s.blk(k).id; %#ok<AGROW>
    end
end
for k = 1:numel(s.blk)
    if s.blk(k).type ~= 5
        s.blk(k).id = find(ids == s.blk(k).id, 1);
    end
end
m = struct('reg_', struct('names', {reg.names(ids)}, 'objs', {reg.objs(ids)}));
if s.kind == 1
    cls = 'uss';
else
    cls = 'genss';
end
s.cls = cls;
x = ctrl_onew(cls, s, m);
end

function p = dlft_ss(s)
% LFT data whose blocks are all delay blocks -> ss data with the field
% delay (H of getDelayModel with the internal delays last; delays that
% only delay one input or output become InputDelay / OutputDelay), as
% matlab/ctrl/ctrl_unpack.m (unpack_dlft) builds the MATLAB model
[A, B, C, D, E, tau, Ti, To] = ctrl_lftdelays(s);
ny = numel(To);
nu = numel(Ti);
p = struct('cls', 'ss', 'A', A, 'B', B, 'C', C, 'D', D, 'E', E, 'Ts', s.M.Ts);
if any(Ti) || any(To) || ~isempty(tau)
    p.delay = struct('Ti', Ti, 'To', To, 'Tio', zeros(ny, nu), 'tau', tau(:));
end
end
