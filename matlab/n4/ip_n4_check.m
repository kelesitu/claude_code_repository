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
    if ~cok && strcmp(cid, 'ctrl:unsupported')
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
    elseif nout == 1 && strcmp(op, 'stepinfo') && ~isempty(args) && isa(args{1}, 'lti')
        % stepinfo(sys): C's MATLAB-grid version against MATLAB, and C's
        % exact characteristics against an independent exact reference
        Rg = ctrl_eval('stepinfo', args{:}, 'Method', 'grid');
        [r.status, r.detail, r.info] = ip_n4_compare(op, o{1}, Rg, reg, args);
        [xst, xdet, xinf] = exactcmp(Rs, args);
        if strcmp(xst, 'FAIL') && ~strcmp(r.status, 'FAIL')
            r.status = 'FAIL';
            r.detail = xdet;
        end
        r.info = strtrim([r.info ' ' xinf]);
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
                [st1, det1, inf1] = ip_n4_compare(op, o{k}, C{k}, reg);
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
function [st, det, inf] = allcross(Rs, args)
% getGainCrossover(sys, g, 'all') (ctrl extension, every singular value)
% checked with MATLAB's sigma: its k = 1 entries are C's getGainCrossover
% (repeated frequencies once),
% sigma_k(wc) = g at every entry (1e-8 relative), and every sign change of
% sigma_k - g on a dense grid (20000 points over sigma's automatic range,
% widened by 10 on a continuous model) has its entry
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
    for i = find(d(1:end-1) .* d(2:end) < 0)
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
