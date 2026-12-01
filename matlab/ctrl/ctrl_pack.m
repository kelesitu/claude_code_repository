function [s, reg] = ctrl_pack(x, reg)
%CTRL_PACK  MATLAB model or matrix -> data understood by ctrl_mex.
%
%   [s, reg] = ctrl_pack(x)
%   [s, reg] = ctrl_pack(x, reg)   reg: block registry shared by all
%                                  operands of one operation (ctrl_reg)
%
%   double / logical      -> real double matrix (static gain)
%   ss, dss               -> struct cls='ss',  A, B, C, D, E ([] = explicit), Ts
%   tf                    -> struct cls='tf',  num, den (cells of rows), Ts
%   zpk                   -> struct cls='zpk', z, p (cells of columns), k, Ts
%   genss, uss            -> struct cls='genss'|'uss', M (ss struct), blk,
%                            occ, kind (from getLFTModel)
%   tunableGain, AnalysisPoint, ultidyn -> lone block (ctrl_lftblock)
%
%   Errors with identifier 'ctrl:unsupported' for anything else (model
%   arrays, complex data, open analysis points, other classes).

if nargin < 2 || isempty(reg)
    reg = ctrl_reg();
end
if isnumeric(x) || islogical(x)
    if ~ismatrix(x) || ~isreal(x)
        error('ctrl:unsupported', 'only real 2-D numeric arrays are supported');
    end
    s = full(double(x));
    return;
end
if ~ismatrix(x) || numel(size(x)) > 2
    error('ctrl:unsupported', 'model arrays are not supported');
end
switch class(x)
    case 'ss'
        s = struct('cls', 'ss', 'A', full(x.A), 'B', full(x.B), 'C', full(x.C), ...
            'D', full(x.D), 'E', full(x.E), 'Ts', x.Ts);
    case 'tf'
        [num, den] = tfdata(x);
        s = struct('cls', 'tf', 'num', {num}, 'den', {den}, 'Ts', x.Ts);
    case 'zpk'
        [z, p, k] = zpkdata(x);
        s = struct('cls', 'zpk', 'z', {z}, 'p', {p}, 'k', k, 'Ts', x.Ts);
    case {'genss', 'uss'}
        [s, reg] = pack_lft(x, reg);
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        [t, val] = block_info(x);
        [id, reg] = ctrl_reg(reg, x.Name, x);
        s = ctrl_lftblock(t, id, val, x.Ts);
    otherwise
        error('ctrl:unsupported', 'class %s is not supported', class(x));
end
end

% ----------------------------------------------------------------------
function [s, reg] = pack_lft(x, reg)
[H, B] = getLFTModel(x);
if ~isa(H, 'ss')
    H = ss(H);
end
M = struct('cls', 'ss', 'A', full(H.A), 'B', full(H.B), 'C', full(H.C), 'D', full(H.D), ...
    'E', full(H.E), 'Ts', x.Ts);
blk = struct('type', {}, 'id', {}, 'ny', {}, 'nu', {}, 'value', {}, 'offset', {});
occ = zeros(1, numel(B));
for q = 1:numel(B)
    b = B{q};
    [t, val, folded] = block_info(b);
    [id, reg] = ctrl_reg(reg, b.Name, b);
    k = find([blk.id] == id, 1);
    if isempty(k)
        % getLFTModel folds the current value of tunable blocks into H
        if folded
            off = val;
        else
            off = [];
        end
        k = numel(blk) + 1;
        blk(k) = struct('type', t, 'id', id, 'ny', size(val, 1), 'nu', size(val, 2), ...
            'value', val, 'offset', off);
    end
    occ(q) = k;
end
if isa(x, 'uss')
    kind = 1;
else
    kind = 2;
end
s = struct('cls', class(x), 'M', M, 'blk', {blk}, 'occ', occ, 'kind', kind);
end

function [t, val, folded] = block_info(b)
switch class(b)
    case 'tunableGain'
        t = 1;
        val = double(b.Gain.Value);
        folded = true;
    case 'AnalysisPoint'
        if any(b.Open)
            error('ctrl:unsupported', 'open analysis points are not supported');
        end
        t = 2;
        val = full(eye(size(b, 1)));
        folded = false;
    case 'ultidyn'
        t = 3;
        val = zeros(size(b));
        folded = false;
    case 'realp'
        t = 4;
        val = double(b.Value);
        folded = true;
    otherwise
        error('ctrl:unsupported', 'block class %s is not supported', class(b));
end
end
