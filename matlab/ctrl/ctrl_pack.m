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
if nargin >= 3 && ischar(dly) && strcmp(dly, 'lft') && any(strcmp(class(x), {'ss', 'tf', 'zpk'})) && ...
        ismatrix(x)
    [p, reg] = ctrl_pack(x, reg, true);
    if ~isfield(p, 'delay')
        s = p;
        return;
    end
    % operand of an LFT operation: LFT data without blocks (kind 0) whose
    % delays are delay blocks (ctrl_lft.h, CTRL_BLK_DELAY); the realization
    % is that of the C conversion with delays
    q = ctrl_mex('dconvert', p, 'ss');
    [M, tau] = delay_channels(q, q.delay);
    s = struct('cls', 'genss', 'M', M, 'blk', {delay_blocks(tau)}, 'occ', 1:numel(tau), 'kind', 0);
    return;
end
if nargin >= 3 && ~ischar(dly) && dly && any(strcmp(class(x), {'ss', 'tf', 'zpk'})) && ismatrix(x)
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
if has_delay(x) && ~any(strcmp(class(x), {'genss', 'uss'}))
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
tau = zeros(0, 1);
if has_delay(H)
    % time delays of H (I/O and internal) become delay blocks after the
    % blocks of the model
    [H0, d] = ctrl_delays(H);
    q = struct('cls', 'ss', 'A', full(H0.A), 'B', full(H0.B), 'C', full(H0.C), 'D', full(H0.D), ...
        'E', full(H0.E), 'Ts', x.Ts);
    [M, tau] = delay_channels(q, d);
else
    M = struct('cls', 'ss', 'A', full(H.A), 'B', full(H.B), 'C', full(H.C), 'D', full(H.D), ...
        'E', full(H.E), 'Ts', x.Ts);
end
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
% ultidyn channels of H for the normalized block (|Delta| <= 1): scaled
% to the block's own units (the C data take Delta itself)
sc = udyn_scale(x, H, B, offs);
if any(sc ~= 1)
    nu0 = size(x, 2);
    col = nu0;
    for q = 1:numel(B)
        k = size(B{q}, 1);
        idx = col + (1:k);
        M.B(:, idx) = M.B(:, idx) * sc(q);
        M.D(:, idx) = M.D(:, idx) * sc(q);
        col = col + k;
    end
end
if isa(x, 'uss')
    kind = 1;
else
    kind = 2;
end
if ~isempty(tau)
    nb = numel(blk);
    if nb == 0
        blk = delay_blocks(tau);
    else
        blk = [blk, delay_blocks(tau)];
    end
    occ = [occ, nb + (1:numel(tau))];
end
s = struct('cls', class(x), 'M', M, 'blk', {blk}, 'occ', occ, 'kind', kind);
end

function sc = udyn_scale(x, H, B, offs)
% per-occurrence scale of the w channels of H: 1/Bound for an ultidyn
% block whose channels in H are those of the normalized block (found by
% substituting a value of the block and comparing with lft(H, .) at two
% frequencies), else 1
nb = numel(B);
sc = ones(1, nb);
names = {};
for q = 1:nb
    b = B{q};
    if isa(b, 'ultidyn') && ~any(strcmp(names, b.Name)) && isfinite(b.Bound) && ...
            b.Bound > 0 && b.Bound ~= 1
        names{end + 1} = b.Name; %#ok<AGROW>
    end
end
if isempty(names)
    return;
end
w = [0.37 1.7];
if x.Ts > 0
    w = w * min(1, 0.9 * pi / x.Ts / 1.7);
end
try
    Hf = freqresp(H, w);
catch
    return;
end
for k = 1:numel(names)
    occ = false(1, nb);
    for q = 1:nb
        occ(q) = isa(B{q}, 'ultidyn') && strcmp(B{q}.Name, names{k});
    end
    b = B{find(occ, 1)};
    g = zeros(size(b));
    g(1, 1) = 0.5 * b.Bound;
    try
        y = replaceBlock(x, names{k}, g);
        for it = 1:3
            if isa(y, 'uss')
                y = y.NominalValue;
            elseif isa(y, 'genss')
                y = getValue(y);
            end
        end
        Gf = freqresp(y, w);
    catch
        continue;
    end
    e = zeros(1, 2);
    cand = [1, 1 / b.Bound];
    for c = 1:2
        Dl = zeros(0, 0);
        for q = 1:nb
            if occ(q)
                Dl = blkdiag(Dl, g * cand(c));
            else
                [~, v] = block_info(B{q});
                o = offs{q};
                if isempty(o)
                    o = zeros(size(v));
                end
                Dl = blkdiag(Dl, v - o);
            end
        end
        e(c) = lft_err(Hf, Gf, Dl);
    end
    if e(2) < 1e-8 && e(1) > 1e-6
        sc(occ) = 1 / b.Bound;
    end
end
end

function e = lft_err(Hf, Gf, Dl)
% largest relative 1-norm error of lft(H, Dl) against Gf over the pages
[nw, nz] = size(Dl);
[p, m, nf] = size(Hf);
ny = p - nz;
nu = m - nw;
e = 0;
for i = 1:nf
    P = Hf(:, :, i);
    G = P(1:ny, 1:nu) + P(1:ny, nu+1:end) * Dl * ((eye(nz) - P(ny+1:end, nu+1:end) * Dl) \ P(ny+1:end, 1:nu));
    R = Gf(:, :, i);
    e = max(e, norm(G - R, 1) / max(1, norm(R, 1)));
end
end

function blk = delay_blocks(tau)
% one delay block per delay (ctrl_lft.h: type 5, value tau, id unused)
blk = struct('type', {}, 'id', {}, 'ny', {}, 'nu', {}, 'value', {}, 'offset', {});
for k = 1:numel(tau)
    blk(k) = struct('type', 5, 'id', 0, 'ny', 1, 'nu', 1, 'value', tau(k), 'offset', []);
end
end

function [M, tau] = delay_channels(q, d)
% ss data q with delays d (ctrl_delays: q is H with the internal delay
% channels last when d.tau is not empty) -> M with every delay as a
% channel pair: inputs [v; w_tau; w_in; w_out], outputs [r; z_tau; z_in;
% z_out] (v, r: the I/O of q; z_in = the delayed inputs, w_out = the
% delayed outputs), tau = [d.tau; Ti(in); To(out)]
nt = numel(d.tau);
ni = size(q.D, 2) - nt;
no = size(q.D, 1) - nt;
Ti = zeros(ni, 1);
To = zeros(no, 1);
if ~isempty(d.Ti), Ti = d.Ti(:); end
if ~isempty(d.To), To = d.To(:); end
I = find(Ti ~= 0);
O = find(To ~= 0);
Kv = diag(double(Ti == 0));
Mo = diag(double(To == 0));
Ei = eye(ni);
PI = Ei(:, I);
Eo = eye(no);
PO = Eo(:, O);
nx = size(q.A, 1);
Bv = q.B(:, 1:ni);
Bt = q.B(:, ni + 1:end);
Cr = q.C(1:no, :);
Ct = q.C(no + 1:end, :);
Drv = q.D(1:no, 1:ni);
Drt = q.D(1:no, ni + 1:end);
Dtv = q.D(no + 1:end, 1:ni);
Dtt = q.D(no + 1:end, ni + 1:end);
nI = numel(I);
nO = numel(O);
B = [Bv * Kv, Bt, Bv * PI, zeros(nx, nO)];
C = [Mo * Cr; Ct; zeros(nI, nx); PO' * Cr];
D = [Mo * Drv * Kv, Mo * Drt, Mo * Drv * PI, PO; ...
    Dtv * Kv, Dtt, Dtv * PI, zeros(nt, nO); ...
    PI', zeros(nI, nt + nI + nO); ...
    PO' * Drv * Kv, PO' * Drt, PO' * Drv * PI, zeros(nO, nO)];
M = struct('cls', 'ss', 'A', q.A, 'B', B, 'C', C, 'D', D, 'E', q.E, 'Ts', q.Ts);
tau = [d.tau(:); Ti(I); To(O)];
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
