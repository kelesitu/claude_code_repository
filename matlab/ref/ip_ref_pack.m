function s = ip_ref_pack(x)
%IP_REF_PACK  Convert a MATLAB value or Control/Robust Control object into
%   plain data (double, char, cellstr, cell, struct) so that the reference
%   files can be read outside MATLAB (scipy.io.loadmat, matio).
%
%   s.kind : 'num' | 'char' | 'cell' | 'struct' | 'lti' | 'block' |
%            'genmat' | 'fh' | 'unknown'
%   s.cls  : class(x)
%   further fields depend on the kind (see the code below).
%
%   Every property is read inside a try/catch: a property that does not
%   exist or errors is stored as [] and its message is added to s.notes.

s = struct('kind', '', 'cls', class(x), 'notes', {{}});
cls = class(x);

switch cls
    case {'double', 'single', 'logical', 'int8', 'int16', 'int32', 'int64', ...
          'uint8', 'uint16', 'uint32', 'uint64'}
        s.kind = 'num';
        s.val = double(x);
        s.size = size(x);   % keeps row/column orientation for readers
    case 'char'
        s.kind = 'char';
        s.val = x;
    case 'cell'
        s.kind = 'cell';
        v = cell(size(x));
        for i = 1:numel(x)
            v{i} = ip_ref_pack(x{i});
        end
        s.val = v;
    case 'struct'
        s.kind = 'struct';
        f = fieldnames(x);
        v = cell(numel(x), numel(f));
        for i = 1:numel(x)
            for j = 1:numel(f)
                v{i, j} = ip_ref_pack(x(i).(f{j}));
            end
        end
        s.fields = f;
        s.val = v;
        s.size = size(x);
    case 'function_handle'
        s.kind = 'fh';
        s.val = func2str(x);
    case {'ss', 'tf', 'zpk'}
        s = pack_lti(s, x);
    case {'genss', 'uss'}
        s = pack_lti(s, x);
        s = pack_generalized(s, x);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        s = pack_lti(s, x);
        s.kind = 'block';
        s = pack_block(s, x);
    case {'genmat', 'umat', 'realp', 'ureal'}
        s.kind = 'genmat';
        s = tryset(s, 'size', @() size(x));
        s = tryset(s, 'value', @() getValue(x));
        s = tryset(s, 'double', @() double(x));
        s = tryset(s, 'blocknames', @() fieldnames(x.Blocks));
        s = tryset(s, 'lft', @() lftpack(x));
    otherwise
        s.kind = 'unknown';
        s = tryset(s, 'disp', @() evalc('disp(x)'));
end
end

% ----------------------------------------------------------------------
function s = pack_lti(s, x)
s.kind = 'lti';
s = tryset(s, 'size', @() size(x));
s = tryset(s, 'order', @() order(x));
s = tryset(s, 'length', @() length(x));
s = tryset(s, 'numel', @() numel(x));
s = tryset(s, 'ndims', @() ndims(x));
s = tryset(s, 'Ts', @() x.Ts);
s = tryset(s, 'InputName', @() x.InputName);
s = tryset(s, 'OutputName', @() x.OutputName);
s = tryset(s, 'isempty', @() isempty(x));
s = tryset(s, 'isstatic', @() isstatic(x));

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
        s = tryset(s, 'Agen', @() ip_ref_pack(x.A));
        s = tryset(s, 'Bgen', @() ip_ref_pack(x.B));
        s = tryset(s, 'Cgen', @() ip_ref_pack(x.C));
        s = tryset(s, 'Dgen', @() ip_ref_pack(x.D));
end

% frequency response of the (current / nominal) value
s = tryset(s, 'fr_w', @() frgrid(x));
s = tryset(s, 'fr', @() frvalue(x, s.fr_w));
end

% ----------------------------------------------------------------------
function s = pack_generalized(s, x)
s = tryset(s, 'blocks', @() blockpack(x));
s = tryset(s, 'value', @() ip_ref_pack(getValue(x)));
if isa(x, 'uss')
    s = tryset(s, 'nominal', @() ip_ref_pack(x.NominalValue));
    s = tryset(s, 'lftdata', @() lftdatapack(x));
end
s = tryset(s, 'lft', @() lftpack(x));
end

% ----------------------------------------------------------------------
function s = pack_block(s, x)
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
        s = tryset(s, 'SampleStateDimension', ...
            @() x.SampleStateDimension);
end
s = tryset(s, 'value', @() ip_ref_pack(getValue(x)));
end

% ----------------------------------------------------------------------
function b = blockpack(x)
B = x.Blocks;
f = fieldnames(B);
b = struct('names', {f}, 'items', {cell(numel(f), 1)});
for i = 1:numel(f)
    b.items{i} = ip_ref_pack(B.(f{i}));
end
end

function L = lftpack(x)
[H, B] = getLFTModel(x);
L = struct('H', ip_ref_pack(H), 'B', {cell(numel(B), 1)});
for i = 1:numel(B)
    L.B{i} = ip_ref_pack(B{i});
end
end

function L = lftdatapack(x)
[M, Delta, BlkStruct] = lftdata(x);
L = struct('M', ip_ref_pack(M), 'Delta', ip_ref_pack(Delta), ...
    'BlkStruct', ip_ref_pack(BlkStruct));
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
