function [s, reg] = ctrl_pack(x, reg, dly)
%CTRL_PACK  MATLAB model or matrix -> data understood by ctrl_mex.
%
%   [s, reg] = ctrl_pack(x)
%   [s, reg] = ctrl_pack(x, reg)   reg: block registry shared by all
%                                  operands of one operation (ctrl_reg)
%   [s, reg] = ctrl_pack(x, reg, true)  time delays allowed (operations
%                                  with delay support): ss/tf/zpk with
%                                  delays get the field delay = struct(Ti,
%                                  To, Tio, tau), ss with internal delays
%                                  the model H of getDelayModel (ctrl_delays)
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
if nargin >= 3 && dly && any(strcmp(class(x), {'ss', 'tf', 'zpk'})) && ismatrix(x)
    [x0, d] = ctrl_delays(x);
    [s, reg] = ctrl_pack(x0, reg);
    if any(d.Ti) || any(d.To) || any(d.Tio(:)) || ~isempty(d.tau)
        s.delay = struct('Ti', d.Ti, 'To', d.To, 'Tio', d.Tio, 'tau', d.tau);
    end
    return;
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
if has_delay(x)
    % the C data have no delays: ignoring them would give wrong results
    error('ctrl:unsupported', ['this operation does not yet support models with ' ...
        'time delays: approximate them first with ctrl_call(''pade'', sys, N) ' ...
        '(continuous) or absorbDelay (discrete)']);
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
if ~realdata(s)
    error('ctrl:unsupported', 'models with complex data are not supported');
end
end

function tf = has_delay(x)
% any input, output, I/O or internal delay (hasdelay; false where it does
% not exist)
tf = false;
if any(strcmp(class(x), {'ss', 'tf', 'zpk', 'genss', 'uss'}))
    try
        tf = logical(hasdelay(x));
    catch
        tf = false;
    end
end
end

function ok = realdata(s)
% real coefficients: ss/tf data real; zpk gain real and roots in conjugate
% pairs (isreal of the model)
ok = true;
if ~isstruct(s) || ~isfield(s, 'cls')
    return;
end
switch s.cls
    case 'ss'
        ok = isreal(s.A) && isreal(s.B) && isreal(s.C) && isreal(s.D) && isreal(s.E);
    case 'tf'
        ok = all(cellfun(@isreal, s.num(:))) && all(cellfun(@isreal, s.den(:)));
    case 'zpk'
        ok = isreal(s.k) && all(cellfun(@conjclosed, s.z(:))) && all(cellfun(@conjclosed, s.p(:)));
end
end

function ok = conjclosed(r)
r = r(:);
if isreal(r)
    ok = true;
    return;
end
a = sortrows([real(r), imag(r)]);
b = sortrows([real(r), -imag(r)]);
d = abs(a - b);
ok = all(d(:) <= 1e-12 * max(1, max(abs(r))));
end

% ----------------------------------------------------------------------
function [s, reg] = pack_lft(x, reg)
[H, B, offs] = lft_model(x);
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
        % getLFTModel folds a value of tunable blocks into H (lft_model)
        if folded
            off = offs{q};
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
        % value I, with 0 on the open channels (getValue of the model)
        t = 2;
        val = full(double(diag(~b.Open(:))));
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

% ----------------------------------------------------------------------
function [H, B, offs] = lft_model(x)
% getLFTModel and the block values folded into H. A tunable block is
% folded at the value it had when the model was built; after setBlockValue
% that is no longer its current value. Candidates (extra getLFTModel
% outputs, the current values, zero) are checked against getValue at two
% frequencies; the first that reproduces the model is used.
outs = {};
for n = 4:-1:2
    try
        outs = cell(1, n);
        [outs{:}] = getLFTModel(x);
        break;
    catch
        outs = {};
    end
end
H = outs{1};
B = outs{2};
nb = numel(B);
cur = cell(1, nb);
zer = cell(1, nb);
anyfold = false;
for q = 1:nb
    [~, v, folded] = block_info(B{q});
    zer{q} = zeros(size(v));
    if folded
        cur{q} = v;
        anyfold = true;
    else
        cur{q} = zer{q};
    end
end
offs = cur;
if ~anyfold || isa(x, 'uss')
    return;
end
cands = {};
for k = 3:numel(outs)
    c = offsets_from(outs{k}, B);
    if ~isempty(c)
        cands{end+1} = c; %#ok<AGROW>
    end
end
cands = [cands, {cur, zer}];
for k = 1:numel(cands)
    if lft_matches(x, H, B, cands{k})
        offs = cands{k};
        return;
    end
end
error('ctrl:unsupported', ['the block values folded into the LFT data of this model ' ...
    'could not be determined']);
end

function c = offsets_from(X, B)
% a getLFTModel output read as per-occurrence offsets, or {}
c = {};
nb = numel(B);
sz = zeros(nb, 2);
for q = 1:nb
    sz(q, :) = size(B{q});
end
try
    if iscell(X) && numel(X) == nb
        c = cell(1, nb);
        for q = 1:nb
            v = X{q};
            if ~isnumeric(v)
                v = getValue(v);
            end
            if ~isnumeric(v)
                v = ss(v);
                if order(v) ~= 0
                    c = {};
                    return;
                end
                v = v.D;
            end
            if ~isequal(size(v), sz(q, :))
                c = {};
                return;
            end
            c{q} = full(double(v));
        end
    elseif isnumeric(X) && isequal(size(X), sum(sz, 1))
        c = cell(1, nb);
        r = 0;
        k = 0;
        for q = 1:nb
            c{q} = full(double(X(r + (1:sz(q, 1)), k + (1:sz(q, 2)))));
            r = r + sz(q, 1);
            k = k + sz(q, 2);
        end
    end
catch
    c = {};
end
end

function ok = lft_matches(x, H, B, offs)
% lft(H, blkdiag(value - offset)) == getValue(x) at two frequencies
w = [0.37 1.7];
if x.Ts > 0
    w = w * min(1, 0.9 * pi / x.Ts / 1.7);
end
nb = numel(B);
Dl = zeros(0, 0);
for q = 1:nb
    [~, v] = block_info(B{q});
    Dl = blkdiag(Dl, v - offs{q});
end
[nw, nz] = size(Dl);
try
    Hf = freqresp(H, w);
    Gf = freqresp(getValue(x), w);
catch
    ok = false;
    return;
end
[p, m] = size(H);
ny = p - nz;
nu = m - nw;
ok = true;
for i = 1:numel(w)
    P = Hf(:, :, i);
    G = P(1:ny, 1:nu) + P(1:ny, nu+1:end) * Dl * ((eye(nz) - P(ny+1:end, nu+1:end) * Dl) \ P(ny+1:end, 1:nu));
    R = Gf(:, :, i);
    if ~(norm(G - R, 1) <= 1e-8 * max(1, norm(R, 1)))
        ok = false;
        return;
    end
end
end
