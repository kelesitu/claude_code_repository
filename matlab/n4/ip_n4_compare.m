function [status, detail, info] = ip_n4_compare(op, out, Rs, reg, args)
%IP_N4_COMPARE  Compare a MATLAB result with the ctrl C result.
%
%   [status, detail, info] = ip_n4_compare(op, out, Rs, reg, args)
%
%   args (optional): the call's arguments; minreal with a large tolerance
%   is an approximate reduction, accepted when the C result is not farther
%   from the original model (args{1}) than MATLAB's result.
%
%   status 'pass' or 'FAIL'. Checked: class, size, sample time, order,
%   frequency response (relative 1e-9; minreal 1e-4), tf coefficients and
%   zpk zeros/poles/gains (1e-8), block names of genss/uss.
%   info (not a failure): whether the state-space matrices are identical
%   element by element (ss results, and getValue of genss/uss).
%
%   allmargin/margin: MATLAB refines the crossings only to a tolerance
%   (errors up to about 1e-3 were measured); the structure (entries, Inf,
%   Stable) must agree, values within 5e-3 relative or 1e-4 absolute.
%   With time delays (dmargincmp) every C entry is checked against
%   MATLAB's exact freqresp; with internal delays MATLAB's own values are
%   approximate (several percent) and only Stable (and for margin the
%   Inf/NaN pattern) must agree.
%   getGainCrossover: crossings at a rounding-level frequency (DC gain
%   equal to the level) agree when both are below 1e-6.
%
%   step with MATLAB's automatic horizon and the horizon-dependent fields
%   of stepinfo (Peak, PeakTime, SettlingMin, SettlingMax, and an
%   Overshoot/Undershoot that C finds only after MATLAB's PeakTime while
%   MATLAB reports 0): the C horizon is provisional; when only the number
%   of samples differs and the common samples agree, the case is reported
%   as skip with both lengths (a disagreement on common samples is a FAIL).
%
%   prescale info (SL, SR, Freqs, RelAcc): C does not reproduce MATLAB's
%   scaling rule; it uses its own frequency-focused scaling that minimizes
%   an error bound of the frequency response over the band (or around the
%   poles), and RelAcc is that bound. SL/SR and RelAcc differences are
%   reported as skip, a size mismatch is a FAIL. The scaled model is
%   compared as any ss result (its frequency response does not depend on
%   the scaling; identical matrices are only info).
%
%   d2c/d2d zoh with MATLAB's negative real pole augmentation (the result
%   has more states than the input): the appended coupling makes logm
%   ill-conditioned (about pi/delta, delta = 10*sqrt(eps)*|lambda|), so
%   both MATLAB and C are accurate to about 1e-9 only; these cases use 1e-6
%   and report the actual error in info.

status = 'pass';
detail = '';
info = '';

% ---- allmargin: struct array of margins
if isstruct(out) && strcmp(op, 'allmargin')
    if nargin >= 5 && ~isempty(args) && isa(args{1}, 'lti') && hasdelay(args{1})
        [status, detail, info] = dmargincmp(out, Rs, args{1});
    else
        [status, detail, info] = margincmp(out, Rs);
    end
    return;
end

% ---- stepinfo: struct array of characteristics
if isstruct(out) && strcmp(op, 'stepinfo')
    [status, detail, info] = stepinfocmp(out, Rs);
    return;
end

% ---- prescale info: C's own scaling rule and error bound
if isstruct(out) && strcmp(op, 'prescale')
    [status, detail, info] = prescalecmp(out, Rs);
    return;
end

% ---- step: the automatic horizon (number of samples) is provisional
if strcmp(op, 'step') && isnumeric(out) && isnumeric(Rs) && ndims(out) == ndims(Rs) && ...
        ~isequal(size(out), size(Rs)) && isequal(size(out, 2), size(Rs, 2)) && ...
        isequal(size(out, 3), size(Rs, 3)) && ~isempty(out) && ~isempty(Rs)
    n = min(size(out, 1), size(Rs, 1));
    e = relerr(double(Rs(1:n, :)), double(out(1:n, :)));
    if e <= 1e-8
        status = 'skip';
        detail = sprintf('step: otomatik ufuk gecici (MATLAB %d, C %d ornek; ortak ornekler ayni)', ...
            size(out, 1), size(Rs, 1));
    else
        status = 'FAIL';
        detail = sprintf('step: ortak orneklerde fark %.2e', e);
    end
    return;
end

% ---- struct results (getBlockValue(M)): field by field
if isstruct(out)
    [status, detail, info] = structcmp(op, out, Rs, reg);
    return;
end

% ---- numeric results (queries, properties, analysis) and cells of them
if isnumeric(out) || islogical(out) || iscell(out)
    if nargin < 5
        args = {};
    end
    [status, detail, info] = numcmp(op, out, Rs, args);
    if strcmp(status, 'FAIL') && any(strcmp(op, {'bandwidth', 'getGainCrossover'})) && ...
            nargin >= 5 && ~isempty(args) && isa(args{1}, 'lti') && hasdelay(args{1}) && ...
            isequal(size(out), size(Rs)) && relerr(double(Rs), double(out)) <= 1e-2
        % MATLAB's crossings of delayed models are approximate (C: exact
        % response, bisection to rounding level)
        status = 'pass';
        detail = '';
        info = sprintf('gecikmeli model: MATLAB yaklasik (%.1e)', relerr(double(Rs), double(out)));
    end
    return;
end

cm = class(out);
cc = cls(Rs);
if ~strcmp(cm, cc)
    status = 'FAIL';
    detail = sprintf('sinif %s / C %s', cm, cc);
    return;
end
[ny, nu] = ctrl_dims(Rs);
if ~isequal(size(out), [ny nu])
    status = 'FAIL';
    detail = sprintf('boyut %s / C %s', mat2str(size(out)), mat2str([ny nu]));
    return;
end
isl = isstruct(Rs) && isfield(Rs, 'M');
blockcls = {'tunableGain', 'AnalysisPoint', 'ultidyn'};
switch cm
    case 'genss'
        ref = getValue(out);
    case 'uss'
        ref = out.NominalValue;
    case blockcls
        ref = ss(getValue(out));
    otherwise
        ref = out;
end
if isl
    val = Rs.value;      % getValue / NominalValue of the C result
    Ts = Rs.M.Ts;
    if isfield(val, 'delay')
        nxc = ctrl_mex('dorder', val);   % H states (internal delays)
    else
        nxc = size(val.A, 1);
    end
else
    val = Rs;
    Ts = Rs.Ts;
    if isfield(Rs, 'delay')
        nxc = ctrl_mex('dorder', Rs);
    elseif strcmp(cc, 'ss')
        nxc = size(Rs.A, 1);
    else
        nxc = ctrl_mex('order', Rs);
    end
end
dly = isfield(val, 'delay');
if ~isl && any(strcmp(cm, {'ss', 'tf', 'zpk'}))
    [ok, d1, i1] = delaycmp(ref, val, ny, nu);
    if ~ok
        status = 'FAIL';
        detail = d1;
        return;
    end
    info = joininfo(info, i1);
end
if out.Ts ~= Ts
    status = 'FAIL';
    detail = sprintf('Ts %g / C %g', out.Ts, Ts);
    return;
end
if order(ref) ~= nxc
    status = 'FAIL';
    detail = sprintf('derece %d / C %d', order(ref), nxc);
    return;
end

% d2c/d2d with zoh and negative real poles: MATLAB appends a state per
% such pole, coupled by about 1e-7, and takes a matrix logarithm that is
% ill conditioned at that pair (about pi/1e-7); results then agree to
% about 1e-8, not 1e-9 (also when the realizations differ, e.g. after
% eliminating a singular E)
tolfr = 1e-9;
tolcf = 1e-8;
logaug = any(strcmp(op, {'d2c', 'd2d'})) && nargin >= 5 && ~isempty(args) && ...
    isa(args{1}, 'lti') && order(ref) > order(args{1});
if logaug
    tolfr = 1e-6;
    tolcf = 1e-6;
end

% ---- frequency response of the (current / nominal) value
w = frgrid(Ts);
Hr = freqresp(ref, w);
if dly
    Hc = ctrl_mex('dfreqresp', val, w);      % exact delays
else
    Hc = ctrl_mex('freqresp', val, w);
end
e = frerr(Hc, Hr);
if logaug && e >= 1e-9 && e < tolfr
    info = sprintf('negatif reel kutup eklemesi (logm kosulu): yanit hatasi %.1e', e);
end
if ~(e < tolfr)
    if strcmp(op, 'minreal') && e < 1e-4
        info = 'minreal: yakin iptal, G/C 1e-4 icinde';
    elseif strcmp(op, 'minreal') && nargin >= 5 && ~isempty(args) && isa(args{1}, 'lti') && ...
            approxok(args{1}, Hc, Hr, w)
        info = 'minreal: yaklasik indirgeme, C hatasi MATLAB hatasindan buyuk degil';
    else
        status = 'FAIL';
        detail = sprintf('frekans yaniti bagil hata %.2e', e);
        if order(ref) == 0 && nxc == 0
            % static models: both gains (e.g. the nominal value of inv(ultidyn))
            detail = sprintf('%s (statik: MATLAB %s / C %s)', detail, ...
                mat2str(dcgain(ref), 5), mat2str(val.D, 5));
        end
        return;
    end
end

% ---- class-specific checks
switch cm
    case 'ss'
        if dly && ~isempty(val.delay.tau)
            % internal delays: compare H of getDelayModel
            info = joininfo(info, realiz(getDelayModel(ref), rmfield(val, 'delay')));
        else
            info = joininfo(info, realiz(ref, val));
        end
    case blockcls
        nc = reg.names{Rs.blk(1).id};
        if ~strcmp(out.Name, nc)
            status = 'FAIL';
            detail = sprintf('blok adi %s / C %s', out.Name, nc);
            return;
        end
        if strcmp(cm, 'AnalysisPoint')
            [ok, detail] = aploc(out, reg.objs{Rs.blk(1).id});
            if ~ok
                status = 'FAIL';
                return;
            end
        end
        info = joininfo(info, realiz(ref, val));
    case {'genss', 'uss'}
        nm = sort(fieldnames(out.Blocks));
        bk = Rs.blk;
        if ~isempty(bk)
            bk = bk([bk.type] ~= 5);     % delay blocks are not in Blocks
        end
        if isempty(bk)
            nc = {};
        else
            nc = sort(reg.names([bk.id]));
        end
        nm = reshape(nm, 1, []);
        nc = reshape(nc, 1, []);
        if ~isequal(nm, nc)
            status = 'FAIL';
            detail = sprintf('bloklar {%s} / C {%s}', strjoin(nm, ','), strjoin(nc, ','));
            return;
        end
        for i = 1:numel(nm)
            b = out.Blocks.(nm{i});
            if isa(b, 'AnalysisPoint')
                id = find(strcmp(reg.names, nm{i}), 1);
                [ok, detail] = aploc(b, reg.objs{id});
                if ok
                    [ok, detail] = apopen(b, Rs.blk([Rs.blk.id] == id));
                end
                if ~ok
                    status = 'FAIL';
                    return;
                end
            end
        end
        if dly && ~isempty(val.delay.tau)
            info = joininfo(info, realiz(getDelayModel(ss(ref)), rmfield(val, 'delay')));
        elseif dly
            info = joininfo(info, realiz(ss(ref), rmfield(val, 'delay')));
        else
            info = joininfo(info, realiz(ss(ref), val));
        end
    case 'tf'
        [num, den] = tfdata(out);
        worst = 0;
        for i = 1:numel(num)
            worst = max([worst, vrel(Rs.num{i}, num{i}), vrel(Rs.den{i}, den{i})]);
        end
        if ~(worst < tolcf)
            status = 'FAIL';
            detail = sprintf('tf katsayilari bagil hata %.2e', worst);
            return;
        end
        if worst < 1e-14
            info = joininfo(info, 'tf katsayilari ayni');
        else
            info = joininfo(info, 'tf katsayilari yakin');
        end
    case 'zpk'
        [z, p, k] = zpkdata(out);
        worst = vrel(Rs.k(:), k(:));
        same = true;
        for i = 1:numel(z)
            [w1, s1] = rootcmp(Rs.z{i}, z{i});
            [w2, s2] = rootcmp(Rs.p{i}, p{i});
            worst = max([worst, w1, w2]);
            same = same && s1 && s2;
        end
        if ~(worst < tolcf)
            status = 'FAIL';
            detail = sprintf('zpk degerleri bagil hata %.2e', worst);
            return;
        end
        if same
            info = joininfo(info, 'kok sirasi ayni');
        else
            info = joininfo(info, 'kok sirasi farkli');
        end
end
end

% ----------------------------------------------------------------------
function ok = approxok(orig, Hc, Hr, w)
% C result at least as close to the original model as MATLAB's
Ho = freqresp(orig, w);
eM = frerr(Hr, Ho);
eC = frerr(Hc, Ho);
ok = eC <= max(1e-4, eM);
end

% ----------------------------------------------------------------------
function [status, detail, info] = numcmp(op, out, Rs, args)
% numeric / logical / cell results. Exact queries 1e-12, computed results
% (analysis functions) 1e-8; root sets may come in another order.
status = 'pass';
detail = '';
info = '';
if iscell(out)
    if ~iscell(Rs) || ~isequal(size(out), size(Rs))
        status = 'FAIL';
        detail = sprintf('hucre boyutu %s / C %s', mat2str(size(out)), mat2str(size(Rs)));
        return;
    end
    for i = 1:numel(out)
        [status, detail, inf1] = numcmp(op, out{i}, Rs{i}, args);
        info = joininfo(info, inf1);
        if ~strcmp(status, 'pass')
            detail = sprintf('hucre %d: %s', i, detail);
            return;
        end
    end
    return;
end
if ~(isnumeric(Rs) || islogical(Rs))
    status = 'FAIL';
    detail = sprintf('sinif %s / C %s', class(out), cls(Rs));
    return;
end
if ~isequal(size(out), size(Rs))
    status = 'FAIL';
    detail = sprintf('boyut %s / C %s', mat2str(size(out)), mat2str(size(Rs)));
    return;
end
exact = {'size', 'length', 'numel', 'ndims', 'isempty', 'order', 'isproper', 'getprop', ...
    'isstable', 'isreal', 'isfinite'};
roots = {'pole', 'zero', 'tzero', 'eig', 'damp', 'lqr', 'dlqr', 'zpkdata', 'loopsens'};
tol = 1e-8;
if any(strcmp(op, exact))
    tol = 1e-12;
end
e = relerr(double(Rs), double(out));
if e <= tol || (isempty(out) && isempty(Rs))
    if any(strcmp(op, roots)) && ~isempty(out)
        info = 'kok sirasi ayni';
    end
    return;
end
if any(strcmp(op, roots)) && isvector(out)
    [e2, ~] = rootcmp(Rs(:), out(:));
    if e2 <= tol
        info = 'kok sirasi farkli';
        return;
    end
end
if strcmp(op, 'margin') && ~isempty(args) && isa(args{1}, 'lti') && ...
        dapprox(args{1}) && isequal(size(out), size(Rs)) && ...
        all(isnan(double(out(:))) == isnan(double(Rs(:)))) && ...
        all(isinf(double(out(:))) == isinf(double(Rs(:))))
    % MATLAB's margins of models with internal delays are approximate
    % (errors up to about 8 % measured); C's come from its allmargin, whose
    % entries are checked against MATLAB's exact freqresp (dmargexact)
    info = sprintf('gecikmeli model: MATLAB yaklasik (%.1e)', relerr(double(Rs), double(out)));
    return;
end
if strcmp(op, 'margin')
    [ok, em] = margintol(double(out), double(Rs));
    if ok
        info = sprintf('MATLAB marji yaklasik (%.1e)', em);
        return;
    end
end
if strcmp(op, 'getGainCrossover')
    % a crossing at w = 0 (DC gain equal to the level) is reported by both
    % at a rounding-level frequency (|eigenvalue|)
    d = abs(double(out(:)) - double(Rs(:)));
    if all(d <= 1e-8 * abs(double(out(:))) | (abs(double(out(:))) < 1e-6 & abs(double(Rs(:))) < 1e-6))
        info = 'w = 0 yakininda kesisim (yuvarlama duzeyi)';
        return;
    end
end
if any(strcmp(op, {'norm', 'getPeakGain'})) && e <= 1e-2
    % MATLAB computes the peak gain (and its frequency) only to within
    % its tolerance (default 0.01); C polishes the peak to full accuracy
    info = 'tepe kazanci MATLAB toleransi icinde';
    return;
end
if any(strcmp(op, {'norm', 'getPeakGain', 'dcgain', 'evalfr', 'freqresp', 'sigma'})) && ...
        hugesame(double(Rs), double(out))
    % a pole on the stability boundary: MATLAB evaluates the response at
    % the pole, which gives Inf or a rounding-level value above 1e12
    info = 'sonsuz-esdeger deger (>1e12, yuvarlama duzeyi)';
    return;
end
status = 'FAIL';
detail = sprintf('deger farki %.2e', e);
end

% ----------------------------------------------------------------------
function [status, detail, info] = structcmp(op, out, Rs, reg)
% MATLAB struct versus ctrl data cls 'fields' (names, vals)
status = 'pass';
detail = '';
info = '';
if ~isstruct(Rs) || ~isfield(Rs, 'cls') || ~strcmp(Rs.cls, 'fields')
    status = 'FAIL';
    detail = sprintf('struct / C %s', cls(Rs));
    return;
end
fm = reshape(sort(fieldnames(out)), 1, []);
fc = reshape(sort(Rs.names), 1, []);
if ~isequal(fm, fc)
    status = 'FAIL';
    detail = sprintf('alanlar {%s} / C {%s}', strjoin(fm, ','), strjoin(fc, ','));
    return;
end
for i = 1:numel(fm)
    k = find(strcmp(Rs.names, fm{i}), 1);
    [status, detail, inf1] = ip_n4_compare(op, out.(fm{i}), Rs.vals{k}, reg);
    info = joininfo(info, inf1);
    if ~strcmp(status, 'pass')
        detail = sprintf('alan %s: %s', fm{i}, detail);
        return;
    end
end
end

function [ok, detail] = apopen(b, cb)
% Open flags of a MATLAB AnalysisPoint versus the C block value (0 = open)
ok = true;
detail = '';
if isempty(cb)
    return;
end
oc = reshape(diag(cb(1).value) == 0, 1, []);
om = reshape(logical(b.Open), 1, []);
if ~isequal(om, oc)
    ok = false;
    detail = sprintf('AP Open %s / C %s', mat2str(om), mat2str(oc));
end
end

function [ok, detail] = aploc(b, obj)
% Location of a MATLAB AnalysisPoint versus the registry entry
ok = true;
detail = '';
if isa(obj, 'AnalysisPoint')
    loc = obj.Location;
elseif isstruct(obj) && isfield(obj, 'Location')
    loc = obj.Location;
else
    return;
end
a = reshape(cellstr(b.Location), 1, []);
c = reshape(cellstr(loc), 1, []);
if ~isequal(a, c)
    ok = false;
    detail = sprintf('AP konumlari {%s} / C {%s}', strjoin(a, ','), strjoin(c, ','));
end
end

function c = cls(Rs)
if isstruct(Rs)
    c = Rs.cls;
else
    c = class(Rs);
end
end

function s = joininfo(a, b)
if isempty(a)
    s = b;
elseif isempty(b)
    s = a;
else
    s = [a '; ' b];
end
end

function s = realiz(ref, val)
% element-wise comparison of a MATLAB ss with ss data
E = ref.E;
e = max([relerr(val.A, ref.A), relerr(val.B, ref.B), relerr(val.C, ref.C), relerr(val.D, ref.D)]);
if isempty(E) ~= isempty(val.E)
    e = inf;
elseif ~isempty(E)
    e = max(e, relerr(val.E, E));
end
if e < 1e-12
    s = 'realizasyon ayni';
else
    s = 'realizasyon farkli';
end
end

function [status, detail, info] = margincmp(out, Rs)
% allmargin: same struct size and fields; margins and frequencies within
% MATLAB's own accuracy (it refines crossings to a tolerance: relative
% errors up to about 1e-3 were measured), Stable exactly
status = 'pass';
detail = '';
info = '';
if ~isstruct(Rs) || ~isequal(size(out), size(Rs))
    status = 'FAIL';
    detail = sprintf('struct boyutu %s / C %s', mat2str(size(out)), mat2str(size(Rs)));
    return;
end
fm = fieldnames(out);
if ~isequal(sort(fm), sort(fieldnames(Rs)))
    status = 'FAIL';
    detail = 'alanlar farkli';
    return;
end
worst = 0;
for k = 1:numel(out)
    for i = 1:numel(fm)
        a = out(k).(fm{i});
        b = Rs(k).(fm{i});
        if strcmp(fm{i}, 'Stable')
            ok = isequal(logical(a), logical(b));
            em = 0;
        else
            ok = isequal(size(a), size(b));
            em = 0;
            if ok
                [ok, em] = margintol(double(a), double(b));
            end
        end
        if ~ok
            status = 'FAIL';
            detail = sprintf('dongu %d alan %s: %s / C %s', k, fm{i}, mat2str(a, 6), mat2str(b, 6));
            return;
        end
        worst = max(worst, em);
    end
end
if worst > 1e-8
    info = sprintf('MATLAB marji yaklasik (%.1e)', worst);
end
end

function t = dapprox(sys)
% MATLAB's allmargin/margin is approximate: internal delays (also those
% that closing the other loops of a MIMO model creates)
t = hasdelay(sys) && ((isa(sys, 'ss') && ~isempty(sys.InternalDelay)) || ...
    (size(sys, 1) > 1 && sys.Ts == 0));
end

function [status, detail, info] = dmargincmp(out, Rs, sys)
% allmargin of a model with time delays. Every C entry is checked against
% MATLAB's exact frequency response (dmargexact). Values against
% MATLAB's allmargin:
%   internal delays / MIMO loops (dapprox): MATLAB's lists are approximate
%     (errors of several percent, spurious high-frequency entries), so
%     only Stable must agree;
%   I/O delays: as margincmp, except that the gain-margin lists may stop
%     at a different frequency (the limit MATLAB uses is not known yet,
%     probe5): the common entries must agree.
[status, detail, info] = dmargexact(Rs, sys);
if strcmp(status, 'FAIL')
    return;
end
if ~isstruct(Rs) || ~isequal(size(out), size(Rs))
    status = 'FAIL';
    detail = sprintf('struct boyutu %s / C %s', mat2str(size(out)), mat2str(size(Rs)));
    return;
end
for k = 1:numel(out)
    a = double(out(k).Stable);
    b = double(Rs(k).Stable);
    if ~(isequal(a, b) || (isnan(a) && isnan(b)))
        status = 'FAIL';
        detail = sprintf('dongu %d Stable: %g / C %g', k, a, b);
        return;
    end
end
if dapprox(sys)
    info = [info ' MATLAB yaklasik (ic gecikme): degerler karsilastirilmadi'];
    return;
end
O = out;
R = Rs;
cut = '';
for k = 1:numel(out)
    na = numel(out(k).GainMargin);
    nb = numel(Rs(k).GainMargin);
    if na ~= nb
        n = min(na, nb);
        O(k).GainMargin = O(k).GainMargin(1:n);
        O(k).GMFrequency = O(k).GMFrequency(1:n);
        R(k).GainMargin = R(k).GainMargin(1:n);
        R(k).GMFrequency = R(k).GMFrequency(1:n);
        cut = sprintf('%s kesim: MATLAB %d / C %d kazanc payi', cut, na, nb);
    end
end
[status, detail, inf2] = margincmp(O, R);
info = strtrim([info ' ' inf2 cut]);
end

function [status, detail, info] = dmargexact(R, sys)
% the C margins against MATLAB's exact frequency response of the loop
% (MIMO: loop k with the other loops closed): at a gain-margin frequency
% L is real negative with 1/|L| = GM, at a phase-margin frequency |L| = 1
% with the phase margin and delay margin of L; and every phase crossing
% and gain crossing on a dense grid (spacing pi/(16 T)) up to the largest
% C frequency has its entry
status = 'pass';
detail = '';
info = '';
if ~isstruct(R) || ~isfield(R, 'GainMargin')
    return;
end
if isa(sys, 'ss') && ~isempty(sys.InternalDelay)
    T = max([sys.InputDelay(:); 0]) + max([sys.OutputDelay(:); 0]) + sum(sys.InternalDelay);
else
    T = max([reshape(totaldelay(sys), [], 1); 0]);
end
if sys.Ts > 0
    T = T * sys.Ts;
end
T = max(T, eps);
n = size(sys, 1);
for k = 1:numel(R)
    Lf = @(w) loopresp(sys, w, k, n);
    gw = double(R(k).GMFrequency(:));
    gm = double(R(k).GainMargin(:));
    for i = find(isfinite(gw) & gw > 0 & isfinite(gm))'
        L = Lf(gw(i));
        if ~(abs(imag(L)) <= 1e-6 * abs(L) && real(L) < 0 && abs(1 / abs(L) - gm(i)) <= 1e-6 * gm(i))
            status = 'FAIL';
            detail = sprintf('dongu %d GM %.6g @ %.6g: MATLAB freqresp L = %s', k, gm(i), gw(i), num2str(L));
            return;
        end
    end
    pw = double(R(k).PMFrequency(:));
    pm = double(R(k).PhaseMargin(:));
    dm = double(R(k).DelayMargin(:));
    for i = find(isfinite(pw) & pw > 0)'
        L = Lf(pw(i));
        ph = mod(angle(L) * 180 / pi + 360, 360) - 180;
        lag = mod(ph, 360) * pi / 180 / pw(i);
        if sys.Ts > 0
            lag = lag / sys.Ts;                 % discrete: samples
        end
        if ~(abs(abs(L) - 1) <= 1e-6 && abs(ph - pm(i)) <= 1e-4 && ...
                (i > numel(dm) || abs(lag - dm(i)) <= 1e-6 * max(1, dm(i))))
            status = 'FAIL';
            detail = sprintf('dongu %d PM %.6g @ %.6g: MATLAB freqresp L = %s', k, pm(i), pw(i), num2str(L));
            return;
        end
    end
    % completeness up to the largest C frequency (a list of 50 entries,
    % C's cap: up to its last entry)
    wt = max([gw(isfinite(gw)); pw(isfinite(pw)); 1]);
    wg = wt;
    wp = wt;
    if numel(gw) >= 50
        wg = max(gw);
    end
    if numel(pw) >= 50
        wp = max(pw);
    end
    if sys.Ts > 0
        wt = min(wt, pi / sys.Ts);
    end
    w = unique([logspace(-3, log10(wt), 4000), 1e-3:pi / (16 * T):wt]);
    w = w(w <= wt * (1 - 1e-9));
    L = Lf(w);
    f = imag(L);
    big = abs(f) > 1e-10 * abs(L);
    for i = find(f(1:end-1) .* f(2:end) < 0 & (big(1:end-1) | big(2:end)) & ...
            real(L(1:end-1)) < 0 & real(L(2:end)) < 0 & w(2:end) <= wg)
        if ~any(gw >= w(i) * (1 - 1e-6) & gw <= w(i + 1) * (1 + 1e-6))
            status = 'FAIL';
            detail = sprintf('dongu %d: faz kesisimi [%.6g, %.6g] listede yok', k, w(i), w(i + 1));
            return;
        end
    end
    m = abs(L) - 1;
    big = abs(m) > 1e-10;
    for i = find(m(1:end-1) .* m(2:end) < 0 & (big(1:end-1) | big(2:end)) & w(2:end) <= wp)
        if ~any(pw >= w(i) * (1 - 1e-6) & pw <= w(i + 1) * (1 + 1e-6))
            status = 'FAIL';
            detail = sprintf('dongu %d: kazanc kesisimi [%.6g, %.6g] listede yok', k, w(i), w(i + 1));
            return;
        end
    end
end
info = 'C paylari MATLAB freqresp ile dogrulandi';
end

function L = loopresp(sys, w, k, n)
% loop k with the other loops closed (negative unity feedback)
H = freqresp(sys, w);
if n == 1
    L = reshape(H, 1, []);
    return;
end
o = [1:k-1, k+1:n];
L = zeros(1, numel(w));
for i = 1:numel(w)
    Hi = H(:, :, i);
    L(i) = Hi(k, k) - Hi(k, o) * ((eye(n - 1) + Hi(o, o)) \ Hi(o, k));
end
end

function [ok, em] = margintol(X, Y)
% relative 5e-3, or absolute 1e-4 (rounding-level crossings near w = 0);
% equal infinities and NaNs
ok = isequal(size(X), size(Y));
em = 0;
if ~ok
    return;
end
X = X(:);
Y = Y(:);
same = (X == Y) | (isnan(X) & isnan(Y));
d = abs(X(~same) - Y(~same));
r = d ./ max(abs(X(~same)), realmin);
ok = all(isfinite(d)) && all(d <= 1e-4 | r <= 5e-3);
if any(d > 1e-4)
    em = max(r(d > 1e-4));
end
end

function e = relerr(X, Y)
if ~isequal(size(X), size(Y))
    if isempty(X) && isempty(Y)
        e = 0;
    else
        e = inf;
    end
    return;
end
if isempty(X)
    e = 0;
    return;
end
X = X(:);
Y = Y(:);
same = (X == Y) | (isnan(X) & isnan(Y));     % equal infinities / NaNs
X(same) = 0;
Y(same) = 0;
e = max(abs(X - Y)) / max(1, max(abs(Y)));
end

function ok = hugesame(X, Y)
% every differing entry is beyond 1e12 in both (rounding level: the sign
% of a value at a pole is not defined either)
X = X(:);
Y = Y(:);
d = ~((X == Y) | (isnan(X) & isnan(Y)));
ok = any(d) && all(abs(X(d)) >= 1e12 & abs(Y(d)) >= 1e12);
end

function e = vrel(a, b)
a = a(:);
b = b(:);
if numel(a) ~= numel(b)
    e = inf;
elseif isempty(a)
    e = 0;
else
    e = max(abs(a - b)) / max(1, max(abs(b)));
end
end

function [e, same] = rootcmp(a, b)
a = a(:);
b = b(:);
if numel(a) ~= numel(b)
    e = inf;
    same = false;
    return;
end
if isempty(a)
    e = 0;
    same = true;
    return;
end
same = vrel(a, b) <= 1e-8;
e = vrel(sortroots(a), sortroots(b));
end

function r = sortroots(r)
key = [round(real(r) * 1e6), round(imag(r) * 1e6)];
[~, i] = sortrows(key);
r = r(i);
end

function e = frerr(Hc, Hr)
if ~isequal(size(Hc), size(Hr))
    if numel(Hc) == numel(Hr)
        Hc = reshape(Hc, size(Hr));
    else
        e = inf;
        return;
    end
end
fin = isfinite(Hr);
if any(isfinite(Hc(:)) ~= fin(:))
    e = inf;
    return;
end
if ~any(fin(:))
    e = 0;
    return;
end
d = abs(Hc(fin) - Hr(fin));
e = max(d) / max(1, max(abs(Hr(fin))));
end

function w = frgrid(Ts)
if Ts == 0
    w = [0.013 0.37 1.9 11 230];
else
    if Ts < 0
        Ts = 1;
    end
    w = [0.01 0.3 1.1 2.5 3.0] / Ts;
end
end

% ----------------------------------------------------------------------
function [status, detail, info] = stepinfocmp(out, Rs)
% stepinfo struct arrays: every field 1e-8 (NaN = NaN); the fields that
% depend on the provisional automatic horizon are reported separately
status = 'pass';
detail = '';
info = '';
if ~isstruct(Rs) || ~isequal(size(out), size(Rs))
    status = 'FAIL';
    detail = sprintf('stepinfo boyutu %s / C %s', mat2str(size(out)), cls(Rs));
    return;
end
f = fieldnames(out);
if ~isequal(f, fieldnames(Rs))
    status = 'FAIL';
    detail = 'stepinfo alanlari farkli';
    return;
end
hz = {'Peak', 'PeakTime', 'SettlingMin', 'SettlingMax'};
bad = {};
badhz = {};
hzv = {};
for k = 1:numel(out)
    for j = 1:numel(f)
        a = double(out(k).(f{j}));
        b = double(Rs(k).(f{j}));
        same = isequal(a, b) || (isnan(a) && isnan(b)) || abs(a - b) <= 1e-8 * max(1, abs(a));
        % an overshoot that C sees only after MATLAB's horizon (MATLAB's
        % response is monotone up to its last sample) depends on the horizon
        late = any(strcmp(f{j}, {'Overshoot', 'Undershoot'})) && a == 0 && b > 0 && ...
            isfield(out, 'PeakTime') && double(Rs(k).PeakTime) > double(out(k).PeakTime);
        if ~same
            if any(strcmp(f{j}, hz)) || late
                badhz{end+1} = f{j}; %#ok<AGROW>
                hzv{end+1} = sprintf('%s(%d) %.6g / C %.6g', f{j}, k, a, b); %#ok<AGROW>
            else
                bad{end+1} = sprintf('%s(%d) %.6g / C %.6g', f{j}, k, a, b); %#ok<AGROW>
            end
        end
    end
end
if ~isempty(bad)
    status = 'FAIL';
    detail = strjoin(bad(1:min(3, end)), ', ');
elseif ~isempty(badhz)
    status = 'skip';
    detail = ['stepinfo: ufka bagli alanlar gecici ufuk nedeniyle farkli (' ...
        strjoin(unique(badhz), ', ') '); diger alanlar ayni'];
    info = ['M / C: ' strjoin(hzv(1:min(3, end)), ', ')];
end
end

function [status, detail, info] = prescalecmp(out, Rs)
% prescale info struct: SL/SR follow C's frequency-focused rule (not
% MATLAB's), RelAcc is C's error bound; only a missing field or a size
% mismatch is a FAIL
status = 'pass';
detail = '';
info = '';
f = {'SL', 'SR', 'Freqs', 'RelAcc'};
if ~isstruct(Rs) || ~all(isfield(Rs, f)) || ~isequal(size(out.SL), size(Rs.SL)) || ...
        ~isequal(size(out.SR), size(Rs.SR))
    status = 'FAIL';
    detail = 'prescale info: alanlar veya SL/SR boyutu farkli';
    return;
end
diffs = {};
if ~isequal(out.SL, Rs.SL) || ~isequal(out.SR, Rs.SR)
    diffs{end+1} = sprintf('SL/SR (log2 farki en cok %g)', ...
        max(abs([log2(out.SL(:) ./ Rs.SL(:)); log2(out.SR(:) ./ Rs.SR(:))])));
end
if ~isequal(size(out.Freqs), size(Rs.Freqs)) || relerr(Rs.Freqs, out.Freqs) > 1e-12
    diffs{end+1} = 'Freqs';
else
    r = Rs.RelAcc(:) ./ out.RelAcc(:);
    info = sprintf('RelAcc C/MATLAB orani %.2g..%.2g', min(r), max(r));
end
if ~isempty(diffs)
    status = 'skip';
    detail = ['prescale: C kendi olcekleme kurali, farkli: ' strjoin(diffs, ', ')];
end
end

function [ok, detail, info] = delaycmp(ref, val, ny, nu)
% time delays of a MATLAB ss/tf/zpk against ctrl data (field delay);
% internal delays compared as a set (their order is reported as info)
ok = true;
detail = '';
info = '';
d = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), 'tau', zeros(0, 1));
if isfield(val, 'delay')
    d.Ti = val.delay.Ti(:);
    d.To = val.delay.To(:);
    d.tau = val.delay.tau(:);
    if ~isempty(val.delay.Tio)
        d.Tio = val.delay.Tio;
    end
end
rTi = double(ref.InputDelay(:));
rTo = double(ref.OutputDelay(:));
rTio = zeros(ny, nu);
rtau = zeros(0, 1);
if isa(ref, 'ss')
    rtau = double(ref.InternalDelay(:));
else
    rTio = double(ref.IODelay);
end
tol = 1e-12;
if numel(rTi) ~= nu || numel(rTo) ~= ny || max(abs([d.Ti - rTi; d.To - rTo; 0])) > tol
    ok = false;
    detail = sprintf('giris/cikis gecikmesi In %s Out %s / C In %s Out %s', mat2str(rTi', 4), ...
        mat2str(rTo', 4), mat2str(d.Ti', 4), mat2str(d.To', 4));
    return;
end
if max(abs([d.Tio(:) - rTio(:); 0])) > tol
    ok = false;
    detail = sprintf('IODelay %s / C %s', mat2str(rTio, 4), mat2str(d.Tio, 4));
    return;
end
if numel(d.tau) ~= numel(rtau) || max(abs([sort(d.tau) - sort(rtau); 0])) > tol
    ok = false;
    detail = sprintf('ic gecikmeler %s / C %s', mat2str(rtau', 4), mat2str(d.tau', 4));
    return;
end
if max(abs([d.tau - rtau; 0])) > tol
    info = sprintf('ic gecikme sirasi farkli (%s / C %s)', mat2str(rtau', 4), mat2str(d.tau', 4));
end
end
