function out = ip_n4_check(varargin)
%IP_N4_CHECK  N4 hook: evaluate one N2 case with the ctrl C library
%   (ctrl_eval) and compare with MATLAB's own result.
%
%   ip_n4_check('reset')            clear the collected records
%   R = ip_n4_check('get')          collected records (struct array)
%   ip_n4_check(id, op, args, nout, ok, out, err, sec)   (from ip_ref_eval)
%
%   Record fields: id, op, status ('pass' | 'FAIL' | 'skip' |
%   'error agrees' | 'betik hatasi'), detail, info, tm (MATLAB seconds),
%   tc (C seconds, including the MATLAB-side packing).
%
%   stepinfo(sys): C's MATLAB-grid version ('Method', 'grid') is compared
%   with MATLAB's result; C's default (the exact response, ctrl_stepinfo.c)
%   is checked against the independent exact reference
%   ip_n4_stepinfo_exact (a disagreement is a FAIL, agreement is noted in
%   info with the largest relative difference).
%
%   getGainCrossover(sys, g): besides MATLAB's result, the ctrl extension
%   getGainCrossover(sys, g, 'all') is checked with MATLAB's sigma (see
%   allcross).
%
%   mussv: the bounds are optimization results; C passes when its upper
%   bound is at most MATLAB's (1e-3 slack, fast option 'f': information
%   only) and its lower bound at least MATLAB's (1e-3 slack), the output
%   classes, sizes and frequencies agree, and C's own muinfo certifies its
%   lower bound: mussvextract(muinfo) gives VDelta with sigma_min(I -
%   M*VDelta) ~ 0 and norm(VDelta)*lb = 1 at every frequency. muinfo's D
%   and G scalings may differ from MATLAB's (another optimal scaling).
%   mussvextract of MATLAB's muinfo must equal MATLAB's result.
%   mussv of a model: also the ctrl extension mussv(sys, blk, 'peak'),
%   whose certified upper bound must not be below any grid lower bound
%   (MATLAB's) or C grid upper bound; certified for complex structures.
%
%   diskmargin: struct sizes and fields must agree, and a NaN Frequency
%   (unstable closed loop) on the same entries. Where MATLAB's margin is
%   exact (LowerBound = UpperBound: one loop at a time, SISO) C's
%   DiskMargin / LowerBound / UpperBound must agree to 1e-6; multiloop
%   margins (MM, MMIO) are mu bounds: C's [LowerBound, UpperBound] must lie
%   within MATLAB's (1e-3 slack). C's GainMargin / PhaseMargin must follow
%   from its DiskMargin; Frequency (flat peaks) is information only.
%
%   robstab: the stabmarg bounds as for the multiloop disk margins and the
%   same nominal stability (NaN CriticalFrequency). wcu: ss blocks of
%   MATLAB's sizes and sample time, each stable with peak gain
%   UpperBound * Bound, and replaceBlock(usys, wcu) must have a pole at the
%   critical frequency (1e-6). Its realization may differ from MATLAB's.
%   info: fields, Model, Frequency and Bounds. VaryFrequency (grid info):
%   C's grid ascending with the critical point and the stabmarg bounds on
%   it; C's robstab(usys, w) at MATLAB's frequencies within MATLAB's
%   per-frequency bounds (1e-3 slack).
%
%   Model results (one output) that pass: also the object ctrl_call
%   returns (ctrl_unpack of the C data, objcmp) against MATLAB's object:
%   class, size, sample time, NaN/Inf pattern of the frequency response
%   (MATLAB keeps an infinite static gain as NaN) and the response of the
%   C data kept by the conversion (1e-9).
%
%   State-basis dependent results (ssdata/dssdata, ctrb, obsv and the
%   state trajectory of step for a descriptor model, or an improper model)
%   that differ element by element are checked with ip_n4_basis: C may use
%   another state basis of the same model (info names the check).

persistent acc
out = [];
if nargin == 1
    switch varargin{1}
        case 'reset'
            acc = [];
        case 'get'
            out = acc;
    end
    return;
end
[id, op, args, nout, ok, o, err, tm] = varargin{:}; %#ok<ASGLU>
r = struct('id', id, 'op', op, 'status', '', 'detail', '', 'info', '', ...
    'tm', tm, 'tc', NaN);
try
    opx = op;
    if nout > 1
        opx = sprintf('%s:%d', op, nout);
    end
    cid = '';
    cmsg = '';
    t = tic;
    try
        [Rs, reg, cinfo] = ctrl_eval(opx, args{:});
        cok = true;
    catch e
        cok = false;
        cid = e.identifier;
        cmsg = e.message;
    end
    r.tc = toc(t);
    if ~cok && strcmp(cid, 'ctrl:unsupported') && ok && strncmp(id, 'classes/', 8)
        % round 13: an input MATLAB accepts and ctrl rejects
        r.status = 'FAIL';
        r.detail = ['MATLAB kabul ediyor, C reddediyor: ' cmsg];
    elseif ~cok && strcmp(cid, 'ctrl:unsupported') && ok
        % MATLAB runs it, C does not support it yet; when MATLAB
        % rejects it too, both errors agree (below)
        r.status = 'skip';
        r.detail = cmsg;
    elseif ~ok
        if cok
            r.status = 'FAIL';
            r.detail = 'MATLAB hata verdi, C basarili';
        else
            r.status = 'error agrees';
            mid = '';
            if isa(err, 'MException') || (isstruct(err) && isfield(err, 'identifier'))
                mid = err.identifier;
            end
            if ~isempty(mid) && ~strcmp(mid, cid)
                r.info = sprintf('hata kimligi farkli: MATLAB %s / C %s', mid, cid);
            end
        end
    elseif ~cok
        r.status = 'FAIL';
        r.detail = ['C hatasi: ' cmsg];
    elseif any(strcmp(op, {'mussv', 'mussvextract'}))
        [r.status, r.detail, r.info] = mucmp(op, o, [{Rs}, cinfo.out], args, nout, reg);
    elseif strcmp(op, 'diskmargin')
        [r.status, r.detail, r.info] = dmcmp(o, [{Rs}, cinfo.out], args, nout, reg);
    elseif strcmp(op, 'robstab')
        [r.status, r.detail, r.info] = rscmp(o, [{Rs}, cinfo.out], args, nout, reg);
    elseif strcmp(op, 'step') && nout >= 2 && ~isempty(args) && isa(args{1}, 'lti') && ...
            hasdelay(args{1}) && args{1}.Ts == 0 && numel(cinfo.out) >= nout - 1
        [r.status, r.detail, r.info] = dstepcmp(o, [{Rs}, cinfo.out], args, nout);
    elseif nout == 1 && strcmp(op, 'stepinfo') && ~isempty(args) && isa(args{1}, 'lti')
        % stepinfo(sys): C's MATLAB-grid version against MATLAB, and C's
        % exact characteristics against an independent exact reference
        Rg = ctrl_eval('stepinfo', args{:}, 'Method', 'grid');
        if hasdelay(args{1}) && args{1}.Ts == 0
            [r.status, r.detail, r.info] = dsicmp(o{1}, Rg, args{1});
        else
            [r.status, r.detail, r.info] = ip_n4_compare(op, o{1}, Rg, reg, args);
        end
        [xst, xdet, xinf] = exactcmp(Rs, args);
        if strcmp(xst, 'FAIL') && ~strcmp(r.status, 'FAIL')
            r.status = 'FAIL';
            r.detail = xdet;
        end
        ri = {r.info, xinf};
        r.info = strjoin(ri(~cellfun(@isempty, ri)), '; ');
    elseif nout == 1
        [r.status, r.detail, r.info] = ip_n4_compare(op, o{1}, Rs, reg, args);
        if strcmp(op, 'getGainCrossover') && numel(args) == 2
            % ctrl extension getGainCrossover(sys, g, 'all')
            [xst, xdet, xinf] = allcross(Rs, args);
            if strcmp(xst, 'FAIL') && ~strcmp(r.status, 'FAIL')
                r.status = 'FAIL';
                r.detail = xdet;
            end
            r.info = strtrim([r.info ' ' xinf]);
        end
        if strcmp(r.status, 'FAIL') && any(strcmp(op, {'ctrb', 'obsv'})) && basis_dep(args)
            [bok, binf] = ip_n4_basis(op, o{1}, Rs, args{1});
            if bok
                r.status = 'pass';
                r.detail = '';
                r.info = binf;
            end
        end
    else
        C = [{Rs}, cinfo.out];
        if numel(C) < nout
            r.status = 'skip';
            r.detail = sprintf('%s: %d cikis destekleniyor', op, numel(C));
        elseif any(strcmp(op, {'freqresp', 'sigma'})) && autogrid(args)
            [r.status, r.detail, r.info] = gridcmp(op, o, C, args, reg);
        else
            r.status = 'pass';
            for k = 1:nout
                if strcmp(op, 'margin')
                    % margins of delayed models: the model decides the tolerance
                    [st1, det1, inf1] = ip_n4_compare(op, o{k}, C{k}, reg, args);
                else
                    [st1, det1, inf1] = ip_n4_compare(op, o{k}, C{k}, reg);
                end
                if k == 2 && ~strcmp(st1, 'pass') && any(strcmp(op, {'norm', 'getPeakGain'})) ...
                        && strcmp(r.status, 'pass')
                    % the gain agreed: on a flat peak MATLAB stops anywhere
                    % within its tolerance, C returns the polished maximum
                    st1 = 'pass';
                    inf1 = 'tepe frekansi farkli (kazanc MATLAB toleransi icinde)';
                end
                if strcmp(st1, 'FAIL') && strcmp(op, 'step') && k == 3 && basis_dep(args)
                    % state trajectory of a singular-E model: C's state basis
                    [bok, binf] = ip_n4_basis('step_x', o{k}, C{k}, args{1});
                    if bok
                        st1 = 'pass';
                        inf1 = binf;
                    end
                end
                if ~isempty(inf1)
                    r.info = inf1;
                end
                if ~strcmp(st1, 'pass')
                    r.status = st1;
                    r.detail = sprintf('cikis %d: %s', k, det1);
                    break;
                end
            end
            if strcmp(r.status, 'FAIL') && any(strcmp(op, {'ssdata', 'dssdata'})) && basis_dep(args)
                [bok, binf] = ip_n4_basis(op, o(1:nout), C(1:nout), args{1});
                if bok
                    r.status = 'pass';
                    r.detail = '';
                    r.info = binf;
                end
            end
        end
    end
    if strcmp(r.status, 'pass') && nout == 1 && cok && ok && ismodelobj(o{1}) && ...
            isstruct(Rs) && isfield(Rs, 'cls')
        % round 24: the object ctrl_call returns (ctrl_unpack of the C
        % result) against MATLAB's object
        [ost, odet, oinf] = objcmp(o{1}, Rs, reg);
        if ~strcmp(ost, 'pass')
            r.status = ost;
            r.detail = ['ctrl_call nesnesi: ' odet];
        elseif ~isempty(oinf)
            r.info = strtrim([r.info ' ' oinf]);
        end
    end
    if strcmp(r.status, 'FAIL') && any(strcmp(op, {'step', 'stepinfo'})) && numel(args) == 1 && ...
            ~strncmp(r.detail, 'kesin stepinfo', 14) && restie(args{1})
        % a mode whose residue is 0.1 of the largest to rounding: whether
        % it sets the time step depends on the arithmetic (round 9)
        r.status = 'skip';
        r.detail = [op ': onem esiginde esitlik (kalinti orani 0.1, yuvarlamaya bagli zaman adimi)'];
    end
catch e
    r.status = 'betik hatasi';
    r.detail = e.message;
    if ~isempty(e.stack)
        r.detail = sprintf('%s (%s:%d)', e.message, e.stack(1).name, e.stack(1).line);
    end
end
if isempty(acc)
    acc = r;
else
    acc(end+1) = r;
end
end

% ----------------------------------------------------------------------
function t = ismodelobj(x)
t = any(strcmp(class(x), {'ss', 'tf', 'zpk', 'genss', 'uss', 'tunableGain', ...
    'AnalysisPoint', 'ultidyn'}));
end

function [st, det, inf] = objcmp(out, Rs, reg)
% the MATLAB object of the C result (ctrl_unpack, as ctrl_call returns it):
% the class, size and sample time of MATLAB's object; its frequency
% response (current / nominal value) equal to the C data's (1e-9 relative:
% the conversion keeps the model), with NaN and Inf where MATLAB's object
% has them (MATLAB stores an infinite static gain as NaN: ss(Inf).D)
st = 'pass';
det = '';
inf = '';
try
    X = ctrl_unpack(Rs, reg);
catch e
    st = 'FAIL';
    det = ['donusturulemedi: ' e.message];
    return;
end
if ~strcmp(class(X), class(out))
    st = 'FAIL';
    det = sprintf('sinif %s / ctrl_call %s', class(out), class(X));
    return;
end
if ~isequal(size(X), size(out))
    st = 'FAIL';
    det = sprintf('boyut %s / ctrl_call %s', mat2str(size(out)), mat2str(size(X)));
    return;
end
if X.Ts ~= out.Ts
    st = 'FAIL';
    det = sprintf('Ts %g / ctrl_call %g', out.Ts, X.Ts);
    return;
end
w = [0.013 0.37 1.9 11 230];
if out.Ts > 0
    w = [0.013 0.37 1.9] * min(1, 1 / out.Ts);
end
Hm = freqresp(objval(out), w);
Hx = freqresp(objval(X), w);
if isstruct(Rs) && isfield(Rs, 'M')
    if isfield(Rs, 'value')
        val = Rs.value;
    else
        val = ctrl_mex('getValue', Rs);
    end
else
    val = Rs;
end
if isfield(val, 'delay')
    Hc = ctrl_mex('dfreqresp', val, w);
else
    Hc = ctrl_mex('freqresp', val, w);
end
Hc = reshape(Hc, size(Hx));
if ~isequal(isnan(Hx), isnan(Hm)) || ~isequal(isinf(Hx), isinf(Hm))
    st = 'FAIL';
    det = sprintf('NaN/Inf deseni farkli (MATLAB NaN %d Inf %d / ctrl_call NaN %d Inf %d)', ...
        nnz(isnan(Hm)), nnz(isinf(Hm)), nnz(isnan(Hx)), nnz(isinf(Hx)));
    return;
end
f = isfinite(Hx) & isfinite(Hc);
if any(isfinite(Hx(:)) ~= isfinite(Hc(:)))
    inf = 'ctrl_call: sonlu olmayan kazanc MATLAB bicimiyle (ss(Inf).D = NaN)';
end
if any(f(:))
    e = max(abs(Hx(f) - Hc(f))) / max(1, max(abs(Hc(f))));
    if ~(e <= 1e-9)
        st = 'FAIL';
        det = sprintf('C verisinden donusumde frekans yaniti farki %.2e', e);
    end
end
end

function v = objval(x)
% current value (genss), nominal value (uss), value of a block
switch class(x)
    case 'genss'
        v = getValue(x);
    case 'uss'
        v = x.NominalValue;
    case {'tunableGain', 'AnalysisPoint', 'ultidyn'}
        v = ss(getValue(x));
    otherwise
        v = x;
end
end

function [st, det, inf] = dsicmp(out, R, sys)
% stepinfo(sys) of a continuous model with time delays: MATLAB's values
% are approximate (measured: RiseTime 1.4 %, SettlingTime up to 12 % off
% the exact values of the same response, which C's exact characteristics
% match; those are checked by exactcmp against ip_n4_stepinfo_exact).
% Here: same fields and size, NaN/Inf where MATLAB has them, the other
% values within 15 % (times also within 3 samples of MATLAB's step grid),
% the differences reported as info.
st = 'pass';
det = '';
inf = '';
if ~isstruct(R) || ~isequal(size(out), size(R))
    st = 'FAIL';
    det = 'stepinfo: struct boyutu farkli';
    return;
end
[~, tM] = step(sys);
dt = median(diff(tM));
f = fieldnames(out);
worst = 0;
for k = 1:numel(out)
    for i = 1:numel(f)
        a = double(out(k).(f{i}));
        b = double(R(k).(f{i}));
        if isequal(a, b) || (isnan(a) && isnan(b))
            continue;
        end
        if strcmp(f{i}, 'PeakTime') && (isinf(a) || isinf(b) || out(k).Overshoot == 0)
            continue;                   % monotone approach: the peak is at the horizon
        end
        istime = any(strcmp(f{i}, {'RiseTime', 'SettlingTime', 'TransientTime', 'PeakTime'}));
        d = abs(a - b);
        ok = isfinite(d) && (d <= 0.15 * max(abs(a), 1e-3) || (istime && d <= 3 * dt) || ...
            (any(strcmp(f{i}, {'Overshoot', 'Undershoot'})) && d <= 2));
        if ~ok
            st = 'FAIL';
            det = sprintf('stepinfo(%d).%s: %.6g / C %.6g', k, f{i}, a, b);
            return;
        end
        worst = max(worst, d / max(abs(a), 1e-3));
    end
end
inf = sprintf('gecikmeli model: MATLAB yaklasik (en buyuk bagil fark %.1e)', worst);
end

% ----------------------------------------------------------------------
function [st, det, inf] = dstepcmp(o, C, args, nout)
% step of a continuous model with time delays. Input/output delays: C is
% exact, so the values agree with MATLAB's to 1e-8. Internal delays:
% MATLAB's response is approximate (errors up to about 3e-4 of the peak
% measured; C is checked against closed forms in test_delay.py), 1e-3.
% MATLAB's time vector of internal-delay models has extra samples at the
% delay breakpoints and the automatic horizon with delays is provisional
% in C: when the time vectors differ, C is evaluated at MATLAB's times
% and the case is a skip (values agree) or a FAIL.
st = 'pass';
det = '';
inf = '';
sys = args{1};
v = sys;
if isa(sys, 'genss') || isa(sys, 'uss')
    v = ss(getValue(sys));      % genss/uss: the value's delays
end
internal = isa(v, 'ss') && ~isempty(v.InternalDelay);
tol = 1e-8;
if internal
    tol = 1e-3;
end
tr = double(o{2}(:));
tc = double(C{2}(:));
same = isequal(size(tr), size(tc)) && max(abs(tr - tc)) <= 1e-9 * max(1, max(abs(tr)));
yr = double(o{1});
if same
    yc = double(C{1});
else
    yc = ctrl_eval('step', sys, tr);
end
yc = reshape(yc, size(yr));
e = max(abs(yc(:) - yr(:))) / max(1, max(abs(yr(:))));
if ~(e <= tol)
    st = 'FAIL';
    det = sprintf('step: MATLAB zamanlarinda fark %.2e', e);
    return;
end
if internal
    inf = sprintf('MATLAB yaklasik (ic gecikme): fark %.1e', e);
end
if nout >= 3 && same
    xr = double(o{3});
    xc = double(C{3});
    if isequal(size(xr), size(xc))
        ex = max(abs(xc(:) - xr(:))) / max(1, max(abs(xr(:))));
        if ~(ex <= tol)
            if internal
                inf = strtrim(sprintf('%s; durumlar farkli (%.1e, H realizasyonu)', inf, ex));
            else
                st = 'FAIL';
                det = sprintf('step: durum farki %.2e', ex);
                return;
            end
        end
    else
        inf = strtrim(sprintf('%s; durum boyutu %s / C %s', inf, mat2str(size(xr)), mat2str(size(xc))));
    end
end
if ~same
    st = 'skip';
    det = sprintf(['step: zaman vektoru farkli (MATLAB %d, C %d ornek; gecikmeli ' ...
        'ufuk/kirilma noktalari); MATLAB zamanlarinda deger farki %.1e'], numel(tr), numel(tc), e);
end
end

% ----------------------------------------------------------------------
function [st, det, inf] = allcross(Rs, args)
% getGainCrossover(sys, g, 'all') (ctrl extension, every singular value)
% checked with MATLAB's sigma: its k = 1 entries are C's getGainCrossover
% (repeated frequencies once),
% sigma_k(wc) = g at every entry (1e-8 relative), and every sign change of
% sigma_k - g on a dense grid (20000 points over sigma's automatic range,
% widened by 10 on a continuous model) has its entry; sign changes where
% both samples are within 1e-10 of g (rounding) are ignored
st = 'pass';
det = '';
inf = '';
sys = args{1};
g = args{2};
if ~isa(sys, 'lti') || isa(sys, 'uss') || ~(g > 0)
    return;
end
[wa, ~, ci] = ctrl_eval('getGainCrossover:2', sys, g, 'all');
if isa(sys, 'genss')
    sys = ss(sys);                      % current value, for sigma
end
ka = ci.out{1};
w1 = wa(ka == 1);
Rs = Rs(:);
if numel(Rs) > 1
    % getGainCrossover lists a frequency once per singular value tied with
    % sigma_max; 'all' lists it once for k = 1
    Rs = Rs([true; diff(Rs) > 1e-12 * max(1, abs(Rs(2:end)))]);
end
if numel(w1) ~= numel(Rs) || any(abs(w1 - Rs) > 1e-12 * max(1, abs(Rs)))
    st = 'FAIL';
    det = 'getGainCrossover all: k = 1 girdileri getGainCrossover''dan farkli';
    return;
end
bad = {};
for i = 1:numel(wa)
    sv = sigma(sys, wa(i));
    sv = sort(sv(:), 'descend');
    if ~(abs(sv(ka(i)) - g) <= 1e-8 * g)
        bad{end+1} = sprintf('w=%.6g k=%d artik %.1e', wa(i), ka(i), (sv(ka(i)) - g) / g); %#ok<AGROW>
    end
end
[~, wg] = sigma(sys);
ts = abs(sys.Ts);
if sys.Ts == 0
    w = logspace(log10(wg(1)) - 1, log10(wg(end)) + 1, 20000);
else
    w = logspace(log10(wg(1)), log10(pi / ts), 20000);
    w(end) = pi / ts * (1 - 1e-12);
end
S = sigma(sys, w);
ns = size(S, 1);
for k = 1:ns
    d = S(k, :) - g;
    % sign changes of a rounding-level difference (sigma_k equal to g
    % over a band, e.g. an allpass delay) are not crossings
    big = abs(d) > 1e-10 * g;
    for i = find(d(1:end-1) .* d(2:end) < 0 & (big(1:end-1) | big(2:end)))
        if ~any(ka == k & wa >= w(i) * (1 - 1e-6) & wa <= w(i + 1) * (1 + 1e-6))
            bad{end+1} = sprintf('k=%d kesisim [%.6g, %.6g] eksik', k, w(i), w(i + 1)); %#ok<AGROW>
        end
    end
end
if ~isempty(bad)
    st = 'FAIL';
    det = ['getGainCrossover all: ' strjoin(bad(1:min(3, end)), ', ')];
else
    inf = sprintf('getGainCrossover all: %d kesisim (k>1: %d), sigma ile tutarli', ...
        numel(wa), nnz(ka > 1));
end
end

% ----------------------------------------------------------------------
function [st, det, inf] = exactcmp(Rx, args)
% C's exact stepinfo(sys) against ip_n4_stepinfo_exact: times 1e-7
% relative, values 1e-8 of the channel scale, Overshoot/Undershoot 1e-6
% (percent); Peak/PeakTime only where the reference is sure of the peak
st = 'pass';
det = '';
inf = '';
sti = 0.02;
rti = [0.1 0.9];
for k = 2:2:numel(args) - 1
    if ischar(args{k}) && strncmpi(args{k}, 'SettlingTimeThreshold', max(2, numel(args{k})))
        sti = args{k + 1};
    elseif ischar(args{k}) && strncmpi(args{k}, 'RiseTimeLimits', max(2, numel(args{k})))
        rti = args{k + 1};
    end
end
X = ip_n4_stepinfo_exact(args{1}, sti, rti);
if isempty(X)
    inf = 'kesin stepinfo: referans kapsami disi';
    return;
end
if ~isstruct(Rx) || ~isequal(size(Rx), size(X))
    st = 'FAIL';
    det = 'kesin stepinfo: boyut farkli';
    return;
end
tf = {'RiseTime', 'SettlingTime', 'PeakTime'};
vf = {'SettlingMin', 'SettlingMax', 'Peak'};
pf = {'Overshoot', 'Undershoot'};
bad = {};
worst = 0;
for k = 1:numel(X)
    for f = [tf vf pf]
        nm = f{1};
        if any(strcmp(nm, {'Peak', 'PeakTime'})) && ~X(k).PeakSure
            continue;
        end
        a = double(Rx(k).(nm));
        b = double(X(k).(nm));
        if isequal(a, b)
            continue;
        end
        if any(strcmp(nm, tf))
            e = abs(a - b) / abs(b);
            ok = e <= 1e-7;
        elseif any(strcmp(nm, vf))
            e = abs(a - b) / max(abs(b), X(k).Scale);
            ok = e <= 1e-8;
        else
            e = abs(a - b) / max(1, abs(b));
            ok = abs(a - b) <= 1e-6 + 1e-9 * abs(b);
        end
        if ~(e <= worst)
            worst = e;
        end
        if ~ok
            bad{end+1} = sprintf('%s(%d) ref %.10g / C %.10g', nm, k, b, a); %#ok<AGROW>
        end
    end
end
if ~isempty(bad)
    st = 'FAIL';
    det = ['kesin stepinfo: ' strjoin(bad(1:min(3, end)), ', ')];
else
    inf = sprintf('kesin stepinfo: referansla uyumlu (en buyuk bagil fark %.1e)', worst);
end
end

% ----------------------------------------------------------------------
function tf_ = autogrid(args)
% freqresp(sys), sigma(sys), sigma(sys, {wmin, wmax}), sigma(sys, [], type)
tf_ = numel(args) < 2 || iscell(args{2}) || (isnumeric(args{2}) && isempty(args{2}));
end

function ok = gridsame(wm, wc)
wm = double(wm(:));
wc = double(wc(:));
ok = numel(wm) == numel(wc) && all(abs(wm - wc) <= 1e-9 * abs(wm));
end

function [st, det, inf] = gridcmp(op, o, C, args, reg)
% automatic grid (ctrl_fgrid.c, partly provisional): C's response is
% evaluated on MATLAB's grid and compared there (near a pole the response
% changes a lot within the 1e-9 grid tolerance); the grids are compared
% separately
wm = double(o{2}(:));
wc = double(C{2}(:));
a = {args{1}, wm.'};
if strcmp(op, 'sigma') && numel(args) >= 3
    a{3} = args{3};
end
Hc = ctrl_eval(op, a{:});
[st, det, inf] = ip_n4_compare(op, o{1}, Hc, reg);
if ~strcmp(st, 'pass') && nearpole(op, o{1}, Hc, wm, args{1})
    % the grid has points next to a pole (phase extrema of an undamped
    % mode): the response there is sensitive to the rounding of the pole
    st = 'pass';
    det = '';
    inf = 'kutba cok yakin noktalarda yuvarlama duzeyinde fark';
end
if ~strcmp(st, 'pass')
    det = sprintf('%s: MATLAB izgarasinda yanit farkli (%s)', op, det);
    return;
end
if gridsame(wm, wc)
    return;
end
im = commonw(wm, wc);
st = 'skip';
det = sprintf(['%s: otomatik frekans izgarasi gecici (MATLAB %d, C %d nokta, %d ortak; ' ...
    'MATLAB izgarasinda yanit ayni)'], op, numel(wm), numel(wc), numel(im));
end

function ok = nearpole(op, Hm, Hc, w, sys)
% every point differs by no more than the effect of a pole moved by
% 1e-14 |p|: |dH| <= (1e-8 + 1e-14 |p| / |s - p|) max(1, |H|), s = jw or
% exp(jw Ts), p the nearest pole
ok = false;
try
    p = pole(sys);
    Ts = sys.Ts;
catch
    return;
end
p = p(isfinite(p));
if isempty(p)
    return;
end
Hm = double(Hm);
Hc = double(Hc);
nw = numel(w);
for k = 1:nw
    if strcmp(op, 'sigma')
        hm = Hm(:, k);
        hc = Hc(:, k);
    else
        hm = reshape(Hm(:, :, k), [], 1);
        hc = reshape(Hc(:, :, k), [], 1);
    end
    same = (hm == hc) | (isnan(hm) & isnan(hc));
    if all(same)
        continue;
    end
    if Ts > 0
        sk = exp(1i * w(k) * Ts);
    else
        sk = 1i * w(k);
    end
    [d, j] = min(abs(sk - p));
    tol = 1e-8 + 1e-14 * abs(p(j)) / max(d, realmin);
    if ~(max(abs(hm(~same) - hc(~same))) <= tol * max(1, max(abs(hm(~same)))))
        return;
    end
end
ok = true;
end

function [im, ic] = commonw(wm, wc)
im = [];
ic = [];
for k = 1:numel(wm)
    j = find(abs(wc - wm(k)) <= 1e-9 * wm(k), 1);
    if ~isempty(j)
        im(end+1) = k; %#ok<AGROW>
        ic(end+1) = j; %#ok<AGROW>
    end
end
end

function tf_ = basis_dep(args)
% the result depends on the state basis MATLAB picks for the explicit form
% of a descriptor model, or for the realization of an improper model
tf_ = false;
if isempty(args)
    return;
end
x = args{1};
try
    if isa(x, 'ss')
        tf_ = ~isempty(x.E);
    elseif isa(x, 'tf')
        [num, den] = tfdata(x);
        for k = 1:numel(num)
            if deg(num{k}) > deg(den{k})
                tf_ = true;
            end
        end
    elseif isa(x, 'zpk')
        [z, p] = zpkdata(x);
        for k = 1:numel(z)
            if numel(z{k}) > numel(p{k})
                tf_ = true;
            end
        end
    end
catch
    tf_ = false;
end
end

function d = deg(c)
% polynomial degree of a coefficient row (-1 for a zero row)
i = find(c ~= 0, 1);
if isempty(i)
    d = -1;
else
    d = numel(c) - i;
end
end

% ----------------------------------------------------------------------
function tf_ = restie(sys)
% true if a mode of the continuous model has a step residue of 0.1 times
% the largest stable one in some channel, to rounding (the threshold of the
% automatic time step)
tf_ = false;
try
    if ~isa(sys, 'lti') || sys.Ts ~= 0 || isa(sys, 'genss') || isa(sys, 'uss')
        return;
    end
    [A, B, Cm] = ssdata(ss(sys, 'explicit'));
    if isempty(A)
        return;
    end
    [V, D] = eig(A);
    l = diag(D);
    W = V \ eye(size(A));
    st = real(l) < 0;
    for i = 1:size(Cm, 1)
        for j = 1:size(B, 2)
            r = abs(Cm(i, :) * V).' .* abs(W * B(:, j)) ./ abs(l);
            ref = max(r(st));
            if ~isempty(ref) && ref > 0 && any(abs(r / ref / 0.1 - 1) < 1e-6)
                tf_ = true;
                return;
            end
        end
    end
catch
    tf_ = false;
end
end

% ----------------------------------------------------------------------
function [st, det, inf] = mucmp(op, o, C, args, nout, reg)
% mussv / mussvextract (see the header)
st = 'pass';
det = '';
inf = '';
if numel(C) < nout
    st = 'skip';
    det = sprintf('%s: %d cikis destekleniyor', op, numel(C));
    return;
end
for k = 1:nout
    C{k} = ctrl_unpack(C{k}, reg);
end
if strcmp(op, 'mussvextract')
    names = {{}, {'DLeft', 'DRight', 'GLeft', 'GMiddle', 'GRight'}, {'Dr', 'Dc', 'Grc', 'Gcr'}};
    emax = 0;
    for k = 1:nout
        if k == 1
            [ok, e, msg] = mueq(o{k}, C{k});
        else
            ok = isstruct(C{k}) && isequal(fieldnames(o{k}), fieldnames(C{k}));
            e = 0;
            msg = 'alan adlari';
            if ok
                for f = names{k}
                    [ok1, e1, msg1] = mueq(o{k}.(f{1}), C{k}.(f{1}));
                    if ~ok1
                        ok = false;
                        msg = [f{1} ': ' msg1];
                        break;
                    end
                    e = max(e, e1);
                end
            end
        end
        if ~ok
            st = 'FAIL';
            det = sprintf('cikis %d: %s', k, msg);
            return;
        end
        emax = max(emax, e);
    end
    inf = sprintf('en buyuk fark %.1e', emax);
    return;
end
% mussv
opt = '';
if numel(args) >= 3 && ischar(args{3})
    opt = args{3};
end
[ok, msg] = musame(o{1}, C{1});
if ~ok
    st = 'FAIL';
    det = ['bounds: ' msg];
    return;
end
BM = mudata(o{1}, 2);
BC = mudata(C{1}, 2);
[ru, rl] = deal(zeros(1, size(BM, 2)));
for j = 1:size(BM, 2)
    ru(j) = relside(BC(1, j), BM(1, j));      % > 0: C above MATLAB
    rl(j) = relside(BM(2, j), BC(2, j));      % > 0: C below MATLAB
end
inf = sprintf('ust C/M-1 [%.1e, %.1e], alt M/C-1 en kotu %.1e', min(ru), max(ru), max(rl));
if any(BC(2, :) > BC(1, :) * (1 + 1e-12))
    st = 'FAIL';
    det = 'C alt sinir > ust sinir';
    return;
end
if max(rl) > 1e-3
    st = 'FAIL';
    det = sprintf('C alt siniri MATLAB''dan dusuk (%.1e)', max(rl));
    return;
end
if max(ru) > 1e-3 && isempty(strfind(opt, 'f')) %#ok<STREMP>
    st = 'FAIL';
    det = sprintf('C ust siniri MATLAB''dan yuksek (%.1e)', max(ru));
    return;
end
if ctrl_ismodel(args{1}) && ~isa(args{1}, 'frd')
    [st, det, inf] = mupeakchk(args, BM, BC, inf);
    if ~strcmp(st, 'pass')
        return;
    end
end
if nout < 2
    return;
end
% muinfo: fields, classes, sizes; C's certificate of its lower bound
mi = C{2};
fM = fieldnames(o{2});
if ~isstruct(mi) || ~isequal(fieldnames(mi), fM)
    st = 'FAIL';
    det = 'muinfo alanlari';
    return;
end
for f = {'bnds', 'dvec', 'pvec', 'gvec', 'sens'}
    [ok, msg] = musame(o{2}.(f{1}), mi.(f{1}));
    if ~ok
        st = 'FAIL';
        det = sprintf('muinfo.%s: %s', f{1}, msg);
        return;
    end
end
if ~isequal(double(mi.blk), double(o{2}.blk))
    st = 'FAIL';
    det = 'muinfo.blk';
    return;
end
VD = ctrl_call('mussvextract', mi);
H = args{1};
if isa(H, 'frd')
    H = H.ResponseData;
elseif ~isnumeric(H)
    H = freqresp(H, mi.bnds.Frequency);
end
VD = mudata(VD, 0);
lb = BC(2, :);
worst = 0;
for j = 1:size(H, 3)
    if ~(lb(j) > 0) || ~isfinite(lb(j))
        continue;
    end
    Hj = H(:, :, j);
    Vj = VD(:, :, j);
    sv = svd(eye(size(Hj, 1)) - Hj * Vj);
    e1 = sv(end) / max(1, norm(Hj) * norm(Vj));
    e2 = abs(norm(Vj) * lb(j) - 1);
    worst = max(worst, max(e1, e2));
end
inf = sprintf('%s, sertifika %.1e', inf, worst);
if worst > 1e-7
    st = 'FAIL';
    det = sprintf('C alt sinir sertifikasi tutmuyor (%.1e)', worst);
end
end

function [st, det, inf] = mupeakchk(args, BM, BC, inf)
% ctrl extension mussv(sys, blk, 'peak'): a certified peak over all
% frequencies must bound MATLAB's grid lower bounds and C's grid upper
% bounds; complex structures must be certified (real blocks: no
% certificate, information only)
st = 'pass';
det = '';
blk = double(args{2});
try
    [pb, pw, pc] = ctrl_call('mussv', args{1}, blk, 'peak');
catch e
    if strcmp(e.identifier, 'ctrl:unsupported')
        inf = sprintf('%s; peak desteklenmiyor (%s)', inf, e.message);
        return;
    end
    st = 'FAIL';
    det = ['peak: ' e.message];
    return;
end
lbM = max(BM(2, :));
ubM = max(BM(1, :));
ubC = max(BC(1, :));
inf = sprintf('%s; peak [%.7g %.7g] w %.4g cert %d, M izgara ust/peak %.6f', inf, pb(1), pb(2), ...
    pw, pc, ubM / pb(1));
if pb(2) > pb(1) * (1 + 1e-12)
    st = 'FAIL';
    det = 'peak: alt sinir > ust sinir';
elseif pc && (pb(1) < lbM * (1 - 1e-9) || pb(1) < ubC * (1 - 1e-6))
    st = 'FAIL';
    det = sprintf('peak ust siniri izgara sinirlarinin altinda (%.7g; M alt %.7g, C ust %.7g)', ...
        pb(1), lbM, ubC);
elseif all(blk(:, 1) > 0) && ~pc
    st = 'FAIL';
    det = 'peak: kompleks yapi sertifikalanamadi';
end
end

function [det, inf] = rsvary(ic, im, c, usys)
% robstab VaryFrequency info: C's grid (column vectors as MATLAB's,
% ascending, holding the critical frequency with the stabmarg bounds) and
% C's margins at MATLAB's frequencies (robstab(usys, w)) against MATLAB's
% per-frequency bounds, 1e-3 slack as for the stabmarg
det = '';
inf = '';
wc = ic.Frequency;
wm = im.Frequency;
if ~isa(wc, 'double') || ~isvector(wc) || size(wc, 2) ~= size(wm, 2) || ...
        ~isequal(size(ic.Bounds), [numel(wc), 2]) || ~isequal(size(im.Bounds), [numel(wm), 2])
    det = sprintf('info.Frequency / Bounds boyutu (C %dx%d / %dx%d, M %dx%d / %dx%d)', ...
        size(wc), size(ic.Bounds), size(wm), size(im.Bounds));
    return;
end
if any(diff(wc(:)) <= 0)
    det = 'C info.Frequency artan degil';
    return;
end
if isfinite(c.CriticalFrequency)
    k = find(wc == c.CriticalFrequency);
    if numel(k) ~= 1 || ~isequal(ic.Bounds(k, :), [c.LowerBound, c.UpperBound])
        det = 'C info: kritik frekans / sinirlari izgarada yok';
        return;
    end
end
if any(ic.Bounds(:, 1) > ic.Bounds(:, 2) * (1 + 1e-9))
    det = 'C info.Bounds: alt > ust';
    return;
end
[~, ~, iw] = ctrl_call('robstab', usys, wm);
B = iw.Bounds;
if ~isequal(size(B), size(im.Bounds))
    det = 'C robstab(usys, w) Bounds boyutu';
    return;
end
rl = 0;
ru = 0;
for k = 1:numel(wm)
    rl = max(rl, relside(im.Bounds(k, 1), B(k, 1)));
    ru = max(ru, relside(B(k, 2), im.Bounds(k, 2)));
end
if rl > 1e-3 || ru > 1e-3
    det = sprintf('MATLAB frekanslarinda C sinirlari (alt %.2g, ust %.2g)', rl, ru);
    return;
end
inf = sprintf('VaryFrequency C %d / M %d nokta, M frekanslarinda C alt %.1e ust %.1e', ...
    numel(wc), numel(wm), rl, ru);
end

function r = relside(a, b)
% (a - b) / |b| with Inf/0 handled; > 0 when a exceeds b
if a == b
    r = 0;
elseif ~isfinite(b)
    r = -1;
elseif ~isfinite(a)
    r = Inf;
else
    r = (a - b) / max(abs(b), realmin);
end
end

function D = mudata(x, rows)
% data of a mussv output (double array or frd) as rows-by-N, or the
% k-by-l-by-N array (rows = 0)
if isa(x, 'frd')
    x = x.ResponseData;
end
x = double(x);
if rows > 0
    D = reshape(x, rows, []);
else
    D = x;
end
end

function [ok, msg] = musame(a, b)
% same class, size and (frd) frequencies, sample time and unit
ok = false;
msg = '';
if ~strcmp(class(a), class(b))
    msg = sprintf('sinif %s / %s', class(a), class(b));
    return;
end
if ~isequal(size(a), size(b))
    msg = sprintf('boyut %s / %s', mat2str(size(a)), mat2str(size(b)));
    return;
end
if isa(a, 'frd')
    wa = a.Frequency;
    wb = b.Frequency;
    if numel(wa) ~= numel(wb) || any(abs(wa(:) - wb(:)) > 1e-12 * max(1, abs(wa(:))))
        msg = sprintf('frekanslar farkli (%d / %d nokta)', numel(wa), numel(wb));
        return;
    end
    if a.Ts ~= b.Ts || ~strcmp(a.FrequencyUnit, b.FrequencyUnit)
        msg = 'Ts / FrequencyUnit';
        return;
    end
end
ok = true;
end

function [ok, e, msg] = mueq(a, b)
% mussvextract outputs: same class, size, frequencies and values (1e-10)
e = 0;
[ok, msg] = musame(a, b);
if ~ok
    return;
end
A = mudata(a, 0);
B = mudata(b, 0);
if isempty(A)
    return;
end
e = max(abs(A(:) - B(:))) / max(1, max(abs(A(:))));
if e > 1e-10
    ok = false;
    msg = sprintf('deger farki %.1e', e);
end
end

% ----------------------------------------------------------------------
% diskmargin / robstab

function [st, det, inf] = dmcmp(o, C, args, nout, reg)
% diskmargin (see the header)
st = 'pass';
det = '';
inf = '';
if numel(C) < nout
    st = 'skip';
    det = sprintf('diskmargin: %d cikis destekleniyor', numel(C));
    return;
end
io = numel(args) == 3 || (numel(args) == 2 && ~(isnumeric(args{2}) && isscalar(args{2})));
sg = 0;
if numel(args) == 3
    sg = double(args{3});
elseif numel(args) == 2 && ~io
    sg = double(args{2});
end
notes = {};
for k = 1:nout
    m = o{k};
    c = ctrl_unpack(C{k}, reg);
    if ~isstruct(c) || ~isequal(size(c), size(m)) || ~isequal(fieldnames(c), fieldnames(m))
        st = 'FAIL';
        det = sprintf('cikis %d: struct boyutu / alanlari', k);
        return;
    end
    dex = '';
    if k == 1 && ~io && ~isempty(args) && isa(args{1}, 'lti') && hasdelay(args{1}) && ...
            args{1}.Ts == 0 && size(args{1}, 1) > 1
        dex = 'x';
    end
    for j = 1:numel(m)
        if ~isempty(dex)
            % MIMO loop with time delays, one loop at a time: MATLAB's
            % margin is approximate (up to about 1 % measured); C's is
            % checked against MATLAB's exact freqresp instead
            [ok, msg] = dmexact(args{1}, c(j), j, sg);
            if ~ok
                st = 'FAIL';
                det = sprintf('cikis %d(%d): %s', k, j, msg);
                return;
            end
            if ~relclose(m(j).DiskMargin, c(j).DiskMargin, 2e-2, 0)
                st = 'FAIL';
                det = sprintf('cikis %d(%d): DiskMargin M %.10g / C %.10g (%%2 disinda)', ...
                    k, j, m(j).DiskMargin, c(j).DiskMargin);
                return;
            end
            m(j).UpperBound = c(j).UpperBound;
            m(j).LowerBound = c(j).LowerBound;
            m(j).DiskMargin = c(j).DiskMargin;
            notes{end + 1} = sprintf('%d(%d) gecikmeli MIMO dongu: C kesin, MATLAB yaklasik (M %.7g / C %.7g)', ...
                k, j, o{k}(j).DiskMargin, c(j).DiskMargin); %#ok<AGROW>
        end
        [ok, msg, note] = dmone(m(j), c(j), sg);
        if ~ok
            st = 'FAIL';
            det = sprintf('cikis %d(%d): %s', k, j, msg);
            return;
        end
        if ~isempty(note)
            notes{end + 1} = sprintf('%d(%d) %s', k, j, note); %#ok<AGROW>
        end
    end
end
inf = strjoin(notes, '; ');
end

function [ok, msg] = dmexact(L, c, k, sg)
% C's loop-at-a-time disk margin of loop k against MATLAB's freqresp of L
% (time delays exact): |S_kk - a| = 1/DM at C's Frequency and nowhere
% larger on a dense grid (S = (I + L)^-1, a = (1 - sigma)/2)
ok = true;
msg = '';
if isnan(c.Frequency) || ~isfinite(c.DiskMargin)
    return;
end
a = (1 - sg) / 2;
n = size(L, 1);
f = @(w) arrayfun(@(x) abs(skk(freqresp(L, x), k, n) - a), w);
v0 = f(c.Frequency);
if abs(v0 * c.DiskMargin - 1) > 1e-6
    ok = false;
    msg = sprintf('C DiskMargin %.10g, MATLAB freqresp 1/|S-a| %.10g (w = %g)', c.DiskMargin, 1 / v0, c.Frequency);
    return;
end
T = max([L.InputDelay(:); 0]) + max([L.OutputDelay(:); 0]);
if isa(L, 'ss')
    T = T + sum(L.InternalDelay);
end
wmax = max(1e3, 40 * pi / max(T, eps));
w = unique([logspace(-4, log10(wmax), 20000), 0:pi / (32 * max(T, eps)):wmax]);
H = freqresp(L, w);
v = zeros(size(w));
for i = 1:numel(w)
    v(i) = abs(skk(H(:, :, i), k, n) - a);
end
[vm, im] = max(v);
if vm > v0 * (1 + 1e-6)
    ok = false;
    msg = sprintf('C tepesi %.10g, MATLAB freqresp daha yuksek %.10g (w = %g)', v0, vm, w(im));
end
end

function s = skk(H, k, n)
S = inv(eye(n) + H);
s = S(k, k);
end

function [ok, msg, note] = dmone(m, c, sg)
% one disk margin struct: MATLAB m, C c
ok = false;
msg = '';
note = '';
f = {'GainMargin', 'PhaseMargin', 'DiskMargin', 'LowerBound', 'UpperBound', 'Frequency'};
for i = 1:numel(f)
    if ~isa(c.(f{i}), 'double') || ~isequal(size(c.(f{i})), size(m.(f{i})))
        msg = [f{i} ': sinif / boyut'];
        return;
    end
end
if isnan(m.Frequency) ~= isnan(c.Frequency)
    msg = sprintf('kapali dongu kararliligi farkli (Frequency M %g / C %g)', m.Frequency, c.Frequency);
    return;
end
if c.LowerBound > c.UpperBound * (1 + 1e-9)
    msg = 'C LowerBound > UpperBound';
    return;
end
if c.DiskMargin ~= c.LowerBound
    msg = 'C DiskMargin ~= LowerBound';
    return;
end
[gm, pm] = dmgp(c.DiskMargin, sg);
if ~relclose(gm, c.GainMargin, 1e-7, 0) || ~relclose(pm, c.PhaseMargin, 1e-7, 1e-9)
    msg = 'C GainMargin / PhaseMargin DiskMargin ile tutarsiz';
    return;
end
if relclose(m.LowerBound, m.UpperBound, 1e-8, 0)
    % single loop (MATLAB's margin is exact): the same to 1e-6
    for i = 3:5
        if ~relclose(m.(f{i}), c.(f{i}), 1e-6, 0)
            msg = sprintf('%s: M %.10g / C %.10g', f{i}, m.(f{i}), c.(f{i}));
            return;
        end
    end
    if ~relclose(m.GainMargin, c.GainMargin, 1e-5, 0) || ~relclose(m.PhaseMargin, c.PhaseMargin, 1e-5, 1e-6)
        note = sprintf('GM/PM M %s %s / C %s %s', mat2str(m.GainMargin, 8), ...
            mat2str(m.PhaseMargin, 8), mat2str(c.GainMargin, 8), mat2str(c.PhaseMargin, 8));
    end
else
    % multiloop: mu bounds; C's interval within MATLAB's (1e-3 slack)
    rl = relside(m.LowerBound, c.LowerBound);     % > 0: C below MATLAB
    ru = relside(c.UpperBound, m.UpperBound);     % > 0: C above MATLAB
    if rl > 1e-3
        msg = sprintf('C LowerBound MATLAB''dan dusuk (%.10g / %.10g)', c.LowerBound, m.LowerBound);
        return;
    end
    if ru > 1e-3
        msg = sprintf('C UpperBound MATLAB''dan yuksek (%.10g / %.10g)', c.UpperBound, m.UpperBound);
        return;
    end
    note = sprintf('mu: C [%.7g %.7g] M [%.7g %.7g]', c.LowerBound, c.UpperBound, ...
        m.LowerBound, m.UpperBound);
end
if ~isnan(m.Frequency) && ~relclose(m.Frequency, c.Frequency, 1e-6, 0)
    note = strtrim(sprintf('%s frekans M %.6g / C %.6g', note, m.Frequency, c.Frequency));
end
ok = true;
end

function [gm, pm] = dmgp(alpha, sg)
% GainMargin / PhaseMargin of disk margin alpha with skew sg
% (ctrl_diskm_fill)
a = (1 - sg) / 2;
b = (1 + sg) / 2;
if alpha == 0
    gm = [1 1];
    pm = [-0 0];
    return;
end
if isinf(alpha)
    if b > 0
        g1 = -a / b;
    else
        g1 = -Inf;
    end
    g2 = g1;
    gmax = Inf;
else
    g1 = (1 - a * alpha) / (1 + b * alpha);
    if 1 - b * alpha ~= 0
        g2 = (1 + a * alpha) / (1 - b * alpha);
    else
        g2 = Inf;
    end
    if b * alpha < 1
        gmax = g2;
    else
        gmax = Inf;
    end
end
if g2 == Inf
    c = g1;
elseif g1 == -Inf || g1 + g2 == 0
    c = -1;
else
    c = (1 + g1 * g2) / (g1 + g2);
end
c = min(1, max(-1, c));
gm = [max(g1, 0), gmax];
p = acos(c) * 180 / pi;
pm = [-p, p];
end

function t = relclose(a, b, rtol, atol)
% elementwise |a - b| <= max(rtol * max(|a|, |b|), atol); equal Inf / NaN
t = isequal(size(a), size(b));
if ~t
    return;
end
for i = 1:numel(a)
    if a(i) == b(i) || (isnan(a(i)) && isnan(b(i)))
        continue;
    end
    if ~isfinite(a(i)) || ~isfinite(b(i)) || ...
            abs(a(i) - b(i)) > max(rtol * max(abs(a(i)), abs(b(i))), atol)
        t = false;
        return;
    end
end
end

function [st, det, inf] = rscmp(o, C, args, nout, reg)
% robstab (see the header)
st = 'FAIL';
det = '';
inf = '';
if numel(C) < nout
    st = 'skip';
    det = sprintf('robstab: %d cikis destekleniyor', numel(C));
    return;
end
for k = 1:nout
    C{k} = ctrl_unpack(C{k}, reg);
end
m = o{1};
c = C{1};
f = {'LowerBound', 'UpperBound', 'CriticalFrequency'};
if ~isstruct(c) || ~isequal(size(c), size(m)) || ~isequal(fieldnames(c), fieldnames(m))
    det = 'stabmarg alanlari';
    return;
end
for i = 1:numel(f)
    if ~isa(c.(f{i}), 'double') || ~isscalar(c.(f{i}))
        det = ['stabmarg.' f{i} ': sinif / boyut'];
        return;
    end
end
if isnan(m.CriticalFrequency) ~= isnan(c.CriticalFrequency)
    det = sprintf('nominal kararlilik farkli (CriticalFrequency M %g / C %g)', ...
        m.CriticalFrequency, c.CriticalFrequency);
    return;
end
if c.LowerBound > c.UpperBound * (1 + 1e-9)
    det = 'C LowerBound > UpperBound';
    return;
end
rl = relside(m.LowerBound, c.LowerBound);
ru = relside(c.UpperBound, m.UpperBound);
if rl > 1e-3
    det = sprintf('C LowerBound MATLAB''dan dusuk (%.10g / %.10g)', c.LowerBound, m.LowerBound);
    return;
end
if ru > 1e-3
    det = sprintf('C UpperBound MATLAB''dan yuksek (%.10g / %.10g)', c.UpperBound, m.UpperBound);
    return;
end
inf = sprintf('C [%.7g %.7g] M [%.7g %.7g], frekans C %.6g / M %.6g', c.LowerBound, ...
    c.UpperBound, m.LowerBound, m.UpperBound, c.CriticalFrequency, m.CriticalFrequency);
if nout >= 2
    % wcu: ss blocks of size UpperBound*Bound that make usys unstable at
    % the critical frequency
    w = C{2};
    wm = o{2};
    usys = args{1};
    if ~isstruct(w) || ~isequal(fieldnames(w), fieldnames(wm))
        det = 'wcu alanlari';
        return;
    end
    names = fieldnames(wm);
    for i = 1:numel(names)
        x = w.(names{i});
        y = wm.(names{i});
        if ~isa(x, 'ss') || ~isequal(size(x), size(y)) || x.Ts ~= y.Ts
            det = sprintf('wcu.%s: sinif / boyut / Ts', names{i});
            return;
        end
        if isfinite(c.UpperBound)
            tgt = c.UpperBound * usys.Blocks.(names{i}).Bound;
            nx = norm(x, 'inf');
            if abs(nx - tgt) > 1e-6 * max(tgt, realmin) || (order(x) > 0 && ~isstable(x))
                det = sprintf('wcu.%s: Hinf %.10g (beklenen UpperBound*Bound %.10g), kararli %d', ...
                    names{i}, nx, tgt, isstable(x));
                return;
            end
        end
    end
    wc = c.CriticalFrequency;
    if isfinite(wc) && isfinite(c.UpperBound) && hasdelay(usys) && usys.Ts == 0
        % time delays (pole() ignores them): a characteristic root at jwc
        % makes the response grow like 1/|w - wc| there
        Hd = replaceBlock(usys, w);
        dw = max(wc, 1) * [1e-4, 1e-6];
        g1 = norm(freqresp(Hd, wc + dw(1)));
        g2 = norm(freqresp(Hd, wc + dw(2)));
        if ~(g2 > 30 * g1)
            det = sprintf('wcu ile kritik noktada karakteristik kok yok (|H| %.3g -> %.3g)', g1, g2);
            return;
        end
        inf = sprintf('%s, wcu: |H| %.3g -> %.3g (jw kok)', inf, g1, g2);
    elseif isfinite(wc) && isfinite(c.UpperBound)
        p = pole(replaceBlock(usys, w));
        if usys.Ts == 0
            z0 = 1i * wc;
        else
            z0 = exp(1i * wc * abs(usys.Ts));
        end
        d = min(abs(p - z0));
        if isempty(d) || d > 1e-6 * max(1, abs(z0))
            det = sprintf('wcu ile kapali dongunun kritik noktada kutbu yok (uzaklik %.1e)', d);
            return;
        end
        inf = sprintf('%s, wcu kutup uzakligi %.1e', inf, d);
    end
end
if nout >= 3
    im = o{3};
    ic = C{3};
    if ~isstruct(ic) || ~isequal(fieldnames(ic), fieldnames(im))
        det = 'info alanlari';
        return;
    end
    if ~isequal(ic.Model, im.Model)
        det = 'info.Model';
        return;
    end
    if isscalar(im.Frequency) || isscalar(ic.Frequency)
        if ~isequaln(ic.Frequency, c.CriticalFrequency) || ...
                ~isequal(ic.Bounds, [c.LowerBound, c.UpperBound])
            det = 'info.Frequency / Bounds';
            return;
        end
    else
        % VaryFrequency: margins on a grid; MATLAB picks its own points
        [det, vinf] = rsvary(ic, im, c, args{1});
        if ~isempty(det)
            return;
        end
        inf = sprintf('%s, %s', inf, vinf);
    end
    if ~isstruct(ic.WorstPerturbation) || ~isequal(fieldnames(ic.WorstPerturbation), names) || ...
            ~isstruct(ic.Sensitivity) || ~isequal(fieldnames(ic.Sensitivity), fieldnames(im.Sensitivity))
        det = 'info.WorstPerturbation / Sensitivity alanlari';
        return;
    end
end
st = 'pass';
end
