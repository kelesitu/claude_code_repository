function x = ctrl_unpack(s, reg)
%CTRL_UNPACK  ctrl_mex data -> MATLAB model.
%
%   x = ctrl_unpack(s)        numeric, ss, tf, zpk, frd data
%   x = ctrl_unpack(s, reg)   also genss/uss data; reg is the block registry
%                             used when the operands were packed (names and
%                             block objects)
%
%   genss/uss data (M, blocks with offsets) are rebuilt as
%   lft(M', blkdiag(blocks)), where M' folds the offsets back into M, so
%   that getValue / NominalValue and the block values are those of the C
%   result. The state order is that of M.

if ~isstruct(s) || ~isfield(s, 'cls')
    x = s;              % numeric data, plain struct results (stepinfo, allmargin)
    return;
end
if numel(s) ~= 1
    x = s;
    return;
end
switch s.cls
    case 'ss'
        x = set_delays(unpack_ss(s), s);
    case 'tf'
        x = set_delays(tf(s.num, s.den, s.Ts), s);
    case 'zpk'
        x = set_delays(zpk(s.z, s.p, s.k, s.Ts), s);
    case {'genss', 'uss'}
        if nargin < 2
            error('ctrl:arg', 'the block registry is needed to rebuild %s', s.cls);
        end
        x = unpack_lft(s, reg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        if nargin < 2
            error('ctrl:arg', 'the block registry is needed to rebuild %s', s.cls);
        end
        x = make_block(s.blk(1), reg);
        if s.M.Ts ~= 0
            x.Ts = s.M.Ts;
        end
    case 'frd'
        if strcmp(s.unit, 'rad/TimeUnit')     % the default unit
            x = frd(s.resp, s.w, s.Ts);
        else
            x = frd(s.resp, s.w, s.Ts, 'FrequencyUnit', s.unit);
        end
    case 'struct'
        % plain MATLAB struct (array) result
        x = s.val;
    case 'fields'
        % struct result (getBlockValue(M)): field names and ctrl data; a
        % vals cell with several rows is a struct array (one row each)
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

function x = set_delays(x, s)
% the field delay of ctrl data (ctrl_pack(x, reg, true)): ss with internal
% delays from H by setDelayModel
if ~isfield(s, 'delay') || isempty(s.delay)
    return;
end
d = s.delay;
if ~isempty(d.tau)
    x = setDelayModel(x, d.tau(:));
end
x.InputDelay = d.Ti(:);
x.OutputDelay = d.To(:);
if ~isa(x, 'ss') && ~isempty(d.Tio)
    x.IODelay = d.Tio;
end
end

function x = unpack_ss(s)
if isempty(s.E)
    x = ss(s.A, s.B, s.C, s.D, s.Ts);
else
    x = dss(s.A, s.B, s.C, s.D, s.E, s.Ts);
end
end

function x = unpack_lft(s, reg)
M = unpack_ss(s.M);
nocc = numel(s.occ);
if nocc == 0
    x = M;
else
    blocks = cell(1, nocc);
    O = zeros(0, 0);
    NW = 0;
    NZ = 0;
    anyoff = false;
    for q = 1:nocc
        b = s.blk(s.occ(q));
        blocks{q} = make_block(b, reg);
        if isempty(b.offset)
            off = zeros(b.ny, b.nu);
        else
            off = b.offset;
            anyoff = anyoff || any(off(:) ~= 0);
        end
        O = blkdiag(O, off);
        NW = NW + b.ny;
        NZ = NZ + b.nu;
    end
    if anyoff
        % w = (value - offset) z  ->  w = w' - O z with w' = value z
        K = ss([-O, eye(NW); eye(NZ), zeros(NZ, NW)]);
        M = lft(M, K, NW, NZ);
    end
    x = lft(M, blkdiag(blocks{:}), NW, NZ);
end
if s.kind == 2 && ~isa(x, 'genss')
    x = genss(x);
elseif s.kind == 1 && isa(x, 'ss')
    x = uss(x);
end
end

function blk = make_block(b, reg)
name = reg.names{b.id};
obj = reg.objs{b.id};
switch b.type
    case 1
        if isa(obj, 'tunableGain')
            blk = obj;
        else
            blk = tunableGain(name, b.ny, b.nu);
        end
        blk.Gain.Value = b.value;
    case 2
        if isa(obj, 'AnalysisPoint')
            blk = obj;
        else
            blk = AnalysisPoint(name, b.ny);
            if isstruct(obj) && isfield(obj, 'Location')
                blk.Location = obj.Location;
            end
        end
        % open channels have value 0 (getLoopTransfer & co. open them)
        op = diag(b.value) == 0;
        blk.Open = reshape(op, size(blk.Open));
    case 3
        if isa(obj, 'ultidyn')
            blk = obj;
        else
            blk = ultidyn(name, [b.ny b.nu]);
        end
    otherwise
        error('ctrl:unsupported', 'block type %d cannot be rebuilt', b.type);
end
end
