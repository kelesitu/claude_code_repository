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
    x = setdm(x, d.tau(:));
end
x.InputDelay = d.Ti(:);
x.OutputDelay = d.To(:);
if ~isa(x, 'ss') && ~isempty(d.Tio)
    x.IODelay = d.Tio;
end
end

function x = setdm(H, tau)
% setDelayModel(H, tau). MATLAB needs H with more inputs and outputs than
% delays; a model without inputs or outputs (an lft closing every channel,
% delay/ic/mimo_ss/lft: 0x0 with internal delays) gets one unconnected
% input and output for setDelayModel, removed after by indexing
nt = numel(tau);
[p, m] = size(H);
ny = p - nt;
nu = m - nt;
if ny > 0 && nu > 0
    x = setDelayModel(H, tau);
    return;
end
n = size(H.A, 1);
B = [H.B(:, 1:nu), zeros(n, 1), H.B(:, nu + 1:end)];
C = [H.C(1:ny, :); zeros(1, n); H.C(ny + 1:end, :)];
D = H.D;
D = [D(1:ny, 1:nu), zeros(ny, 1), D(1:ny, nu + 1:end); zeros(1, m + 1); ...
    D(ny + 1:end, 1:nu), zeros(nt, 1), D(ny + 1:end, nu + 1:end)];
if isempty(H.E)
    Hp = ss(H.A, B, C, D, H.Ts);
else
    Hp = dss(H.A, B, C, D, H.E, H.Ts);
end
x = setDelayModel(Hp, tau);
x = x(1:ny, 1:nu);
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
types = zeros(1, nocc);
for q = 1:nocc
    types(q) = s.blk(s.occ(q)).type;
end
if any(types == 5)
    x = unpack_dlft(s, reg, types);
elseif nocc == 0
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

function x = unpack_dlft(s, reg, types)
% LFT data with delay blocks (type 5): the delays close their channels of
% M (setDelayModel; pure input/output delays become InputDelay /
% OutputDelay), the other blocks as in unpack_lft
nocc = numel(s.occ);
[p, m] = size(s.M.D);
NW = 0;
NZ = 0;
for q = 1:nocc
    b = s.blk(s.occ(q));
    NW = NW + b.ny;
    NZ = NZ + b.nu;
end
nu = m - NW;
ny = p - NZ;
wi = cell(1, nocc);
zi = cell(1, nocc);
cw = nu;
cz = ny;
for q = 1:nocc
    b = s.blk(s.occ(q));
    wi{q} = cw + (1:b.ny);
    zi{q} = cz + (1:b.nu);
    cw = cw + b.ny;
    cz = cz + b.nu;
end
R = find(types ~= 5);
Dq = find(types == 5);
wR = [wi{R}];
zR = [zi{R}];
wD = [wi{Dq}];
zD = [zi{Dq}];
tau = zeros(numel(Dq), 1);
for k = 1:numel(Dq)
    tau(k) = s.blk(s.occ(Dq(k))).value;
end
% offsets of the other blocks folded back into M (as in unpack_lft)
O = zeros(0, 0);
blocks = cell(1, numel(R));
for k = 1:numel(R)
    b = s.blk(s.occ(R(k)));
    blocks{k} = make_block(b, reg);
    if isempty(b.offset)
        O = blkdiag(O, zeros(b.ny, b.nu));
    else
        O = blkdiag(O, b.offset);
    end
end
nwr = numel(wR);
nzr = numel(zR);
A = s.M.A;
B = s.M.B(:, [1:nu, wD, wR]);
C = s.M.C([1:ny, zD, zR], :);
D = s.M.D([1:ny, zD, zR], [1:nu, wD, wR]);
E = s.M.E;
if any(O(:) ~= 0)
    % w_R = w' - O z_R: [B; D] columns of w_R act through -O on the z_R rows
    nd = numel(wD);
    iw = nu + nd + (1:nwr);
    iz = ny + nd + (1:nzr);
    G = eye(nzr) + D(iz, iw) * O;
    if rcond(G) < eps
        error('ctrl:arg', 'algebraic loop in the block offsets');
    end
    % z_R = G \ (C_z x + D_z,rest v + D_z,w w'),  w = w' - O z_R
    Cz = G \ C(iz, :);
    Dz = G \ D(iz, :);
    Bw = B(:, iw);
    Dw = D(:, iw);
    B = B - Bw * O * Dz;
    A = A - Bw * O * Cz;
    Cn = C - Dw * O * Cz;
    Dn = D - Dw * O * Dz;
    C = Cn;
    D = Dn;
    C(iz, :) = Cz;
    D(iz, :) = Dz;
end
% order [u; w_R; w_D], [y; z_R; z_D]
nd = numel(wD);
ci = [1:nu, nu + nd + (1:nwr), nu + (1:nd)];
ri = [1:ny, ny + nd + (1:nzr), ny + (1:nd)];
B = B(:, ci);
C = C(ri, :);
D = D(ri, ci);
[A, B, C, D, E, tau, Ti, To] = pull_io(A, B, C, D, E, tau);
if isempty(E)
    H = ss(A, B, C, D, s.M.Ts);
else
    H = dss(A, B, C, D, E, s.M.Ts);
end
if ~isempty(tau)
    H = setdm(H, tau);
end
H.InputDelay = Ti;
H.OutputDelay = To;
if isempty(R)
    x = H;
else
    x = lft(H, blkdiag(blocks{:}), nwr, nzr);
end
end

function [A, B, C, D, E, tau, Ti, To] = pull_io(A, B, C, D, E, tau)
% delay channels (the last numel(tau) I/O) that only delay one external
% output (y_i = w_k, w_k nowhere else) or one external input (z_k = u_j,
% u_j nowhere else) become OutputDelay / InputDelay
nt = numel(tau);
ni = size(D, 2) - nt;
no = size(D, 1) - nt;
Ti = zeros(ni, 1);
To = zeros(no, 1);
k = 1;
while k <= numel(tau)
    nt = numel(tau);
    wk = ni + k;
    zk = no + k;
    done = false;
    col = [B(:, wk); D(:, wk)];
    nzc = find(col ~= 0);
    if numel(nzc) == 1 && nzc > size(B, 1) && nzc - size(B, 1) <= no && col(nzc) == 1
        i = nzc - size(B, 1);
        row = [C(i, :), D(i, :)];
        if nnz(row) == 1
            % y_i = delay(z_k)
            To(i) = To(i) + tau(k);
            C(i, :) = C(zk, :);
            D(i, :) = D(zk, :);
            done = true;
        end
    end
    if ~done
        row = [C(zk, :), D(zk, :)];
        nzr = find(row ~= 0);
        nx = size(A, 1);
        if numel(nzr) == 1 && nzr > nx && nzr - nx <= ni && row(nzr) == 1
            j = nzr - nx;
            col = [B(:, j); D(:, j)];
            if nnz(col) == 1
                % z_k = u_j: u_j delayed enters where w_k did
                Ti(j) = Ti(j) + tau(k);
                B(:, j) = B(:, wk);
                D(:, j) = D(:, wk);
                done = true;
            end
        end
    end
    if done
        keepc = [1:wk - 1, wk + 1:ni + nt];
        keepr = [1:zk - 1, zk + 1:no + nt];
        B = B(:, keepc);
        C = C(keepr, :);
        D = D(keepr, keepc);
        tau(k) = [];
    else
        k = k + 1;
    end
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
