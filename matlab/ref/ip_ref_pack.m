function s = ip_ref_pack(x, depth, isarg)
%IP_REF_PACK  Convert a MATLAB value or Control/Robust Control object into
%   plain data (double, char, cellstr, cell, struct) so that the reference
%   files can be read outside MATLAB (scipy.io.loadmat, matio).
%
%   s = ip_ref_pack(x)               full packing of an output
%   s = ip_ref_pack(x, depth, isarg) depth: nesting level of objects inside
%                                    objects (0 = top); isarg: lighter
%                                    packing for case inputs
%
%   Nested objects (blocks, LFT parts, lftdata pieces, block values) are
%   packed "shallow": no further lftdata/getLFTModel/getValue. This bounds
%   the work; without it, uss objects recurse through lftdata's Delta.
%
%   s.kind : 'num' | 'char' | 'cell' | 'struct' | 'lti' | 'block' |
%            'genmat' | 'frd' | 'fh' | 'deep' | 'unknown'
%   s.cls  : class(x)
%
%   Every property is read inside a try/catch: a property that does not
%   exist or errors is stored as [] and its message is added to s.notes.

if nargin < 2, depth = 0; end
if nargin < 3, isarg = false; end

s = struct('kind', '', 'cls', class(x), 'notes', {{}});
cls = class(x);

if depth > 3
    s.kind = 'deep';
    s = tryset(s, 'size', @() size(x));
    return;
end

switch cls
    case {'double', 'single', 'logical', 'int8', 'int16', 'int32', 'int64', ...
          'uint8', 'uint16', 'uint32', 'uint64'}
        s.kind = 'num';
        s.val = double(x);
        s.size = size(x);   % keeps row/column orientation for readers
        s.isreal = isreal(x);   % complex flag (complex(1,0) is not real)
    case 'char'
        s.kind = 'char';
        s.val = x;
    case 'cell'
        s.kind = 'cell';
        v = cell(size(x));
        for i = 1:numel(x)
            v{i} = ip_ref_pack(x{i}, depth, isarg);
        end
        s.val = v;
    case 'struct'
        s.kind = 'struct';
        f = fieldnames(x);
        v = cell(numel(x), numel(f));
        for i = 1:numel(x)
            for j = 1:numel(f)
                v{i, j} = ip_ref_pack(x(i).(f{j}), depth, isarg);
            end
        end
        s.fields = f;
        s.val = v;
        s.size = size(x);
    case 'function_handle'
        s.kind = 'fh';
        s.val = func2str(x);
    case {'ss', 'tf', 'zpk'}
        s = pack_lti(s, x, depth, isarg);
    case {'genss', 'uss'}
        s = pack_lti(s, x, depth, isarg);
        s = pack_generalized(s, x, depth, isarg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        s = pack_lti(s, x, depth, isarg);
        s.kind = 'block';
        s = pack_block(s, x, depth);
    case 'frd'
        s.kind = 'frd';
        s = tryset(s, 'size', @() size(x));
        s = tryset(s, 'Ts', @() x.Ts);
        s = tryset(s, 'Frequency', @() x.Frequency);
        s = tryset(s, 'FrequencyUnit', @() x.FrequencyUnit);
        s = tryset(s, 'ResponseData', @() x.ResponseData);
    case {'genmat', 'umat', 'realp', 'ureal'}
        s.kind = 'genmat';
        s = tryset(s, 'size', @() size(x));
        s = tryset(s, 'value', @() getValue(x));
        s = tryset(s, 'double', @() double(x));
        s = tryset(s, 'blocknames', @() fieldnames(x.Blocks));
        if depth <= 1
            s = tryset(s, 'lft', @() lftpack(x, depth));
        end
    otherwise
        s.kind = 'unknown';
        s = tryset(s, 'disp', @() evalc('disp(x)'));
end
end

% ----------------------------------------------------------------------
function s = pack_lti(s, x, depth, isarg)
s.kind = 'lti';
s = tryset(s, 'size', @() size(x));
s = tryset(s, 'order', @() order(x));
s = tryset(s, 'Ts', @() x.Ts);
s = tryset(s, 'InputName', @() x.InputName);
s = tryset(s, 'OutputName', @() x.OutputName);
s = tryset(s, 'InputDelay', @() x.InputDelay);
s = tryset(s, 'OutputDelay', @() x.OutputDelay);
if isa(x, 'tf') || isa(x, 'zpk')
    s = tryset(s, 'IODelay', @() x.IODelay);
elseif isa(x, 'ss')
    s = tryset(s, 'InternalDelay', @() x.InternalDelay);
    if ~isarg
        s = tryset(s, 'DelayModel', @() delaymodel(x));
    end
end
if depth == 0
    s = tryset(s, 'length', @() length(x));
    s = tryset(s, 'numel', @() numel(x));
    s = tryset(s, 'ndims', @() ndims(x));
    s = tryset(s, 'isempty', @() isempty(x));
    s = tryset(s, 'isstatic', @() isstatic(x));
end

switch class(x)
    case 'ss'
        s = tryset(s, 'A', @() x.A);
        s = tryset(s, 'B', @() x.B);
        s = tryset(s, 'C', @() x.C);
        s = tryset(s, 'D', @() x.D);
        s = tryset(s, 'E', @() x.E);
    case 'tf'
        s = tryset(s, 'Numerator', @() x.Numerator);
        s = tryset(s, 'Denominator', @() x.Denominator);
        s = tryset(s, 'Variable', @() x.Variable);
    case 'zpk'
        s = tryset(s, 'Z', @() x.Z);
        s = tryset(s, 'P', @() x.P);
        s = tryset(s, 'K', @() x.K);
        s = tryset(s, 'Variable', @() x.Variable);
    case {'genss', 'uss'}
        % A,B,C,D of generalized models are generalized matrices
        if depth == 0 && ~isarg
            s = tryset(s, 'Agen', @() ip_ref_pack(x.A, depth + 1, isarg));
            s = tryset(s, 'Bgen', @() ip_ref_pack(x.B, depth + 1, isarg));
            s = tryset(s, 'Cgen', @() ip_ref_pack(x.C, depth + 1, isarg));
            s = tryset(s, 'Dgen', @() ip_ref_pack(x.D, depth + 1, isarg));
            s = tryset(s, 'Egen', @() ip_ref_pack(x.E, depth + 1, isarg));
        end
end

% frequency response of the (current / nominal) value: outputs only
if depth == 0 && ~isarg
    s = tryset(s, 'fr_w', @() frgrid(x));
    s = tryset(s, 'fr', @() frvalue(x, s.fr_w));
end
end

% ----------------------------------------------------------------------
function s = pack_generalized(s, x, depth, isarg)
if depth > 0
    s = tryset(s, 'blocknames', @() fieldnames(x.Blocks));
    return;
end
s = tryset(s, 'blocks', @() blockpack(x, depth, isarg));
s = tryset(s, 'value', @() ip_ref_pack(getValue(x), depth + 1, isarg));
if isa(x, 'uss')
    s = tryset(s, 'nominal', @() ip_ref_pack(x.NominalValue, depth + 1, isarg));
    s = tryset(s, 'lftdata', @() lftdatapack(x, depth));
end
s = tryset(s, 'lft', @() lftpack(x, depth));
end

% ----------------------------------------------------------------------
function s = pack_block(s, x, depth)
s = tryset(s, 'Name', @() x.Name);
switch class(x)
    case 'tunableGain'
        s = tryset(s, 'GainValue', @() x.Gain.Value);
        s = tryset(s, 'GainFree', @() double(x.Gain.Free));
    case 'AnalysisPoint'
        s = tryset(s, 'Location', @() x.Location);
        s = tryset(s, 'Open', @() double(x.Open));
    case 'ultidyn'
        s = tryset(s, 'Type', @() x.Type);
        s = tryset(s, 'Bound', @() x.Bound);
        s = tryset(s, 'SampleStateDimension', @() x.SampleStateDimension);
end
if depth == 0
    s = tryset(s, 'value', @() ip_ref_pack(getValue(x), depth + 1, true));
end
end

% ----------------------------------------------------------------------
function b = blockpack(x, depth, isarg)
B = x.Blocks;
f = fieldnames(B);
b = struct('names', {f}, 'items', {cell(numel(f), 1)});
for i = 1:numel(f)
    b.items{i} = ip_ref_pack(B.(f{i}), depth + 1, isarg);
end
end

function L = lftpack(x, depth)
[H, B] = getLFTModel(x);
L = struct('H', ip_ref_pack(H, depth + 1, false), 'B', {cell(numel(B), 1)});
for i = 1:numel(B)
    L.B{i} = ip_ref_pack(B{i}, depth + 1, true);
end
end

function L = lftdatapack(x, depth)
[M, Delta, BlkStruct] = lftdata(x);
L = struct('M', ip_ref_pack(M, depth + 1, false), ...
    'Delta', ip_ref_pack(Delta, depth + 1, true), ...
    'BlkStruct', ip_ref_pack(BlkStruct, depth + 1, true));
end

% ----------------------------------------------------------------------
function w = frgrid(x)
Ts = x.Ts;
if Ts == 0
    w = [0.013 0.37 1.9 11 230];
else
    if Ts < 0, Ts = 1; end
    w = [0.01 0.3 1.1 2.5 3.0] / Ts;
end
end

function H = frvalue(x, w)
switch class(x)
    case 'genss'
        x = getValue(x);
    case 'uss'
        x = x.NominalValue;
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        x = ss(getValue(x));
end
H = freqresp(x, w);
end

% ----------------------------------------------------------------------
function s = tryset(s, field, fn)
% s.(field) = fn(), or [] plus a note when fn errors
try
    s.(field) = fn();
catch err
    s.(field) = [];
    s.notes{end+1} = sprintf('%s: %s', field, err.message);
end
end

function d = delaymodel(x)
% getDelayModel of an ss with internal delays: H = [A B1 B2; C1 D11 D12;
% C2 D21 D22] and tau (empty struct when there are none)
d = struct();
if isempty(x.InternalDelay)
    return;
end
[A, B1, B2, C1, C2, D11, D12, D21, D22, E, tau] = getDelayModel(x);
d = struct('A', A, 'B1', B1, 'B2', B2, 'C1', C1, 'C2', C2, 'D11', D11, ...
    'D12', D12, 'D21', D21, 'D22', D22, 'E', E, 'tau', tau);
end
