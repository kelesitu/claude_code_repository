function [s, reg] = ctrl_pack(x, reg, dly)
%CTRL_PACK  (mrt version) model or matrix -> ctrl_mex data.
%
%   The version of matlab/ctrl/ctrl_pack.m for converted code: a model is
%   an mrt object that holds its ctrl data (ctrl_odata), so packing reads
%   them; the block ids of genss/uss data are mapped from the object's own
%   block list to the registry reg of the operation. Calls as in
%   ctrl_pack.m:
%
%   [s, reg] = ctrl_pack(x[, reg])        no time delays allowed
%   [s, reg] = ctrl_pack(x, reg, true)    ss/tf/zpk with the field delay
%   [s, reg] = ctrl_pack(x, reg, 'lft')   delays as delay blocks (LFT data)
%
%   This file is converted to C with the Control glue (mrt_ctrlglue.c);
%   MATLAB uses matlab/ctrl/ctrl_pack.m.

if nargin < 2 || isempty(reg)
    reg = ctrl_reg();
end
if nargin < 3
    dly = false;
end
if isnumeric(x) || islogical(x)
    if ~ismatrix(x) || ~isreal(x)
        error('ctrl:unsupported', 'only real 2-D numeric arrays are supported');
    end
    s = full(double(x));
    return;
end
if ~isobject(x) || ~ctrl_ismodel(x)
    error('ctrl:unsupported', 'class %s is not supported', class(x));
end
[s, m] = ctrl_odata(x);
cls = class(x);
lone = any(strcmp(cls, {'tunableGain', 'AnalysisPoint', 'ultidyn', 'realp'}));
if lone
    % a lone block: the block object itself is registered
    [id, reg] = ctrl_reg(reg, m.Name, x);
    s.blk(1).id = id;
elseif isfield(s, 'blk') && ~isempty(s.blk)
    % blocks of genss/uss: local ids (the object's list m.reg_) -> reg
    map = zeros(1, numel(m.reg_.names));
    for k = 1:numel(map)
        [map(k), reg] = ctrl_reg(reg, m.reg_.names{k}, m.reg_.objs{k});
    end
    for k = 1:numel(s.blk)
        if s.blk(k).type ~= 5
            s.blk(k).id = map(s.blk(k).id);
        end
    end
end
hasd = isfield(s, 'delay');
if ischar(dly) && strcmp(dly, 'lft')
    if ~hasd || ~any(strcmp(cls, {'ss', 'tf', 'zpk'}))
        return;
    end
    % operand of an LFT operation: LFT data without blocks (kind 0) whose
    % delays are delay blocks; the realization is that of the C conversion
    q = ctrl_mex('dconvert', s, 'ss');
    [M, tau] = delay_channels(q, q.delay);
    s = struct('cls', 'genss', 'M', M, 'blk', {delay_blocks(tau)}, 'occ', 1:numel(tau), 'kind', 0);
    return;
end
if hasd && ~(~ischar(dly) && dly)
    % the C data of this operation have no delays: ignoring them would
    % give wrong results
    error('ctrl:unsupported', ['this operation does not yet support models with ' ...
        'time delays: approximate them first with ctrl_call(''pade'', sys, N) ' ...
        '(continuous) or absorbDelay (discrete)']);
end
end

% ---- as in matlab/ctrl/ctrl_pack.m ------------------------------------
function blk = delay_blocks(tau)
% one delay block per delay (ctrl_lft.h: type 5, value tau, id unused)
blk = struct('type', {}, 'id', {}, 'ny', {}, 'nu', {}, 'value', {}, 'offset', {});
for k = 1:numel(tau)
    blk(k) = struct('type', 5, 'id', 0, 'ny', 1, 'nu', 1, 'value', tau(k), 'offset', []);
end
end

function [M, tau] = delay_channels(q, d)
% ss data q with delays d (q is H with the internal delay channels last
% when d.tau is not empty) -> M with every delay as a channel pair:
% inputs [v; w_tau; w_in; w_out], outputs [r; z_tau; z_in; z_out],
% tau = [d.tau; Ti(in); To(out)]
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
