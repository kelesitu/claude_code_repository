function S = ip_hiz_dogruluk(varargin)
%IP_HIZ_DOGRULUK  Speed and accuracy of the converted C code against MATLAB
%   on the Language Fundamentals (kg_*) and Mathematics (km_*) test sets.
%
%   S = ip_hiz_dogruluk()
%   S = ip_hiz_dogruluk('Coder', false)          only MATLAB vs our C
%   S = ip_hiz_dogruluk('Set', {'km'}, 'Sure', 0.5)
%
%   Every test function is built as a MEX file with ipc_build (our
%   converter + the mrt runtime, the C code that will run the user's
%   functions) and, when MATLAB Coder is available, also with codegen
%   ('mex', integrity and responsiveness checks off) for reference. Each
%   is called on the input sets of kg_girdiler / km_girdiler.
%
%   Accuracy: every output field is compared with MATLAB's result:
%     ESIT    bit for bit (class, size, complexity, NaN/Inf, sign of 0)
%     ULP4    at most 4 ulp apart (floating point rounding)
%     YAKIN   relative difference at most 1e-10 per element, or at most
%             1e-12 of the field's largest element (rounding noise on
%             elements that are zero in exact arithmetic)
%     FARKLI  anything else (other class / size / NaN or Inf pattern,
%             larger difference, different error or warning)
%   One more field per case, 'rng': the global random stream must be in
%   the same state after the MEX call as after MATLAB's (both start from
%   the same non-default state).
%   For the full random-number check (all generators, RandStream, legacy
%   seeds) see ip_ref_run('rasgele').
%   Speed: the cases of a function are called in a loop until each side
%   has run for at least 'Sure' seconds; the time per call (microseconds,
%   including the MEX boundary) and MATLAB time / MEX time are reported.
%
%   Options (name/value):
%     'Set'    {'kg', 'km'} (default both)
%     'Haric'  tests left out (default {'bessel', 'seyrek',
%              'seyrek_coz'}: not in the C library yet; 'hata': every
%              case is an error, nothing to time)
%     'Coder'  build and measure Coder MEX files too (default: true when a
%              MATLAB Coder license is available)
%     'Sure'   seconds per measurement (default 0.3)
%     'Derle'  false: use the MEX files built before (default true)
%
%   Report: matlab/faz1/out/hiz_dogruluk_rapor.txt (send this file back)
%   and hiz_dogruluk.mat. They name only our test functions, cases and
%   output fields.
%
%   See also ipc_build, kg_mex_test.

o = struct('Set', {{'kg', 'km'}}, 'Haric', {{'bessel', 'seyrek', 'seyrek_coz', 'hata'}}, ...
           'Coder', [], 'Sure', 0.3, 'Derle', true);
for i = 1:2:numel(varargin)
    k = find(strcmpi(varargin{i}, fieldnames(o)), 1);
    if isempty(k)
        error('ip_hiz_dogruluk:option', 'Unknown option: %s', varargin{i});
    end
    f = fieldnames(o);
    o.(f{k}) = varargin{i + 1};
end
if ischar(o.Set), o.Set = {o.Set}; end
if isempty(o.Coder)
    o.Coder = license('test', 'MATLAB_Coder') && exist('codegen', 'file') > 0;
end

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(here);
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
outdir = fullfile(root, 'build_mex', 'hiz_dogruluk');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

% ---- the test functions: set, name, input cases, Coder input types ------
L = struct('ad', {}, 'dosya', {}, 'vakalar', {}, 'tip', {});
if any(strcmp(o.Set, 'kg'))
    d = fullfile(root, 'matlab', 'code_generation', 'temel');
    addpath(d);
    G = kg_girdiler();
    T = struct();
    if o.Coder
        T = kg_tipler();       % needs MATLAB Coder (coder.typeof)
    end
    for n = fieldnames(G)'
        if any(strcmp(n{1}, o.Haric)), continue; end
        L(end + 1) = struct('ad', ['kg_' n{1}], 'dosya', fullfile(d, ['kg_' n{1} '.m']), ...
            'vakalar', {G.(n{1})}, 'tip', {alan(T, n{1})}); %#ok<AGROW>
    end
end
if any(strcmp(o.Set, 'km'))
    d = fullfile(root, 'matlab', 'code_generation', 'matematik');
    addpath(d);
    G = km_girdiler();
    T = struct();
    if o.Coder
        T = km_tipler();       % needs MATLAB Coder (coder.typeof)
    end
    for n = fieldnames(G)'
        if any(strcmp(n{1}, o.Haric)), continue; end
        L(end + 1) = struct('ad', ['km_' n{1}], 'dosya', fullfile(d, ['km_' n{1} '.m']), ...
            'vakalar', {G.(n{1})}, 'tip', {alan(T, n{1})}); %#ok<AGROW>
    end
end

% ---- build ---------------------------------------------------------------
tb = NaN;
tcg = NaN;
cgHata = {};
if o.Derle
    t0 = tic;
    B = ipc_build({L.dosya}, 'Out', outdir, 'Ctrl', false);
    tb = toc(t0);
    if ~isempty(B.missing)
        fprintf('Not in the C library: %s\n', strjoin(B.missing, ', '));
    end
    if o.Coder
        cfg = coder.config('mex');
        cfg = ayarla(cfg, 'IntegrityChecks', false);
        cfg = ayarla(cfg, 'ResponsivenessChecks', false);
        cfg = ayarla(cfg, 'ExtrinsicCalls', false);
        cfg = ayarla(cfg, 'SaturateOnIntegerOverflow', true);
        cfg = ayarla(cfg, 'DynamicMemoryAllocation', 'AllVariableSizeArrays');
        cfg = ayarla(cfg, 'EnableOpenMP', false);
        cfg = ayarla(cfg, 'GenerateReport', false);
        t0 = tic;
        for i = 1:numel(L)
            fprintf('codegen mex %s ... ', L(i).ad);
            try
                codegen('-config', cfg, L(i).ad, '-args', L(i).tip, ...
                        '-d', fullfile(outdir, 'coder', L(i).ad), '-o', fullfile(outdir, [L(i).ad '_cg']));
                fprintf('ok\n');
            catch err
                fprintf('FAILED\n');
                cgHata{end + 1} = sprintf('%s: %s', L(i).ad, err.identifier); %#ok<AGROW>
            end
        end
        tcg = toc(t0);
    end
end
addpath(outdir);
rehash;

% ---- accuracy (warnings of both sides are shown and compared) ---------------
S = struct('ad', {}, 'nalan', {}, 'say', {}, 'maxRel', {}, 'maxUlp', {}, 'cg', {}, ...
           'fark', {}, 'tM', {}, 'tC', {}, 'tG', {}, 'prof', {}, 'fprof', {}, 'fprofP', {});
for i = 1:numel(L)
    f = L(i).ad;
    hasCg = exist([f '_cg'], 'file') == 3;
    r = struct('ad', f, 'nalan', 0, 'say', zeros(1, 4), 'maxRel', 0, 'maxUlp', 0, ...
               'cg', [], 'fark', {{}}, 'tM', NaN, 'tC', NaN, 'tG', NaN, 'prof', [], ...
               'fprof', [], 'fprofP', []);
    if hasCg
        r.cg = struct('say', zeros(1, 4), 'maxRel', 0, 'maxUlp', 0);
    end
    for k = 1:numel(L(i).vakalar)
        args = L(i).vakalar{k};
        % both start from the same global stream state (a seed that is not
        % the default) and must leave it in the same state: the MEX files
        % continue MATLAB's global stream (rng)
        rng(1000 + k, 'twister');
        s0 = rng;
        [om, em, wm] = run1(f, args);
        sM = rng;
        rng(s0);
        [oc, ec, wc] = run1([f '_c'], args);
        sC = rng;
        [r.say, r.maxRel, r.maxUlp, r.fark, n] = kiyasla(om, em, wm, oc, ec, wc, ...
            r.say, r.maxRel, r.maxUlp, r.fark, sprintf('case %d', k));
        r.nalan = r.nalan + 1;
        if isequal(sM.Type, sC.Type) && isequal(sM.Seed, sC.Seed) && isequal(sM.State, sC.State)
            r.say(1) = r.say(1) + 1;
        else
            r.say(4) = r.say(4) + 1;
            r.fark{end + 1} = sprintf('case %d rng: FARKLI global stream after the call (%s vs %s)', ...
                k, sM.Type, sC.Type);
        end
        r.nalan = r.nalan + n;
        if hasCg
            rng(s0);
            [og, eg, wg] = run1([f '_cg'], args);
            % Coder does not raise MATLAB's errors and warnings: values only
            if isempty(em.identifier) && isempty(em.message)
                [r.cg.say, r.cg.maxRel, r.cg.maxUlp] = kiyasla(om, em, {'', ''}, og, eg, {'', ''}, ...
                    r.cg.say, r.cg.maxRel, r.cg.maxUlp, {}, '');
            end
        end
    end
    S(end + 1) = r; %#ok<AGROW>
end

% ---- speed ------------------------------------------------------------------
ws = warning('off', 'all');
for i = 1:numel(S)
    f = S(i).ad;
    V = L(i).vakalar;
    S(i).tM = olc(f, V, o.Sure);
    try, feval([f '_c'], '__ipc_prof__'); catch, end      % reset the statistics
    S(i).tC = olc([f '_c'], V, o.Sure);
    try, S(i).prof = feval([f '_c'], '__ipc_prof__'); catch, end
    if ~isempty(S(i).cg)
        S(i).tG = olc([f '_cg'], V, o.Sure);
    end
    % a separate run with the time per MATLAB function inside the C
    % (timing every builtin call costs a little, so not in tC)
    try
        feval([f '_c'], '__ipc_prof__');
        feval([f '_c'], '__ipc_fprof__', true);
        olc([f '_c'], V, o.Sure / 2);
        S(i).fprof = feval([f '_c'], '__ipc_fprof__');
        feval([f '_c'], '__ipc_fprof__', false);
        S(i).fprofP = feval([f '_c'], '__ipc_prof__');
    catch
    end
end
warning(ws);
bench = [];
try, bench = feval([S(1).ad '_c'], '__ipc_bench__'); catch, end

% ---- report -----------------------------------------------------------------
rdir = fullfile(here, 'out');
if ~exist(rdir, 'dir')
    mkdir(rdir);
end
fn = fullfile(rdir, 'hiz_dogruluk_rapor.txt');
fid = fopen(fn, 'w');
p = @(varargin) fprintf(fid, varargin{:});
p('ip_hiz_dogruluk  %s  MATLAB %s  %s\n', datestr(now, 31), version, computer);
try
    cc = mex.getCompilerConfigurations('C', 'Selected');
    p('compiler: %s %s\n', cc.Name, cc.Version);
catch
end
try
    p('cores: %d, maxNumCompThreads %d\n', feature('numcores'), maxNumCompThreads);
catch
end
p('build: ipc %.1f s, Coder %.1f s; Coder failed: %s\n', tb, tcg, strjoin(cgHata, '; '));
p('time per call in microseconds (MEX boundary included); hiz = MATLAB / MEX\n\n');
p('%-14s %6s %6s %5s %5s %6s %9s %9s %10s %10s %7s %10s %7s | %-24s\n', 'function', 'fields', ...
  'ESIT', 'ULP4', 'YAKIN', 'FARKLI', 'maxRel', 'maxUlp', 't MATLAB', 't C', 'hiz', 't Coder', ...
  'hiz', 'Coder ESIT/ULP4/YAKIN/FARK');
tot = zeros(1, 4);
totg = zeros(1, 4);
for i = 1:numel(S)
    r = S(i);
    tot = tot + r.say;
    cgs = '-';
    if ~isempty(r.cg)
        totg = totg + r.cg.say;
        cgs = sprintf('%d/%d/%d/%d', r.cg.say);
    end
    p('%-14s %6d %6d %5d %5d %6d %9.2g %9.3g %10.1f %10.1f %7.2f %10.1f %7.2f | %-24s\n', r.ad, ...
      r.nalan, r.say, r.maxRel, r.maxUlp, 1e6 * r.tM, 1e6 * r.tC, r.tM / r.tC, 1e6 * r.tG, ...
      r.tM / r.tG, cgs);
end
tM = sum([S.tM]);
tC = sum([S.tC]);
p('\ntotal fields: ESIT %d, ULP4 %d, YAKIN %d, FARKLI %d (of %d)\n', tot, sum(tot));
p('sum of times per call: MATLAB %.1f us, C %.1f us (hiz %.2f)\n', 1e6 * tM, 1e6 * tC, tM / tC);
if any(totg)
    hg = ~isnan([S.tG]);
    p('Coder fields: ESIT %d, ULP4 %d, YAKIN %d, FARKLI %d; on the functions Coder built: ', totg);
    p('MATLAB %.1f us, C %.1f us, Coder %.1f us\n', 1e6 * sum([S(hg).tM]), 1e6 * sum([S(hg).tC]), ...
      1e6 * sum([S(hg).tG]));
end
p('\nOur C per call in microseconds, by part (in: MATLAB -> C values, code: the converted code,\n');
p('rng: MATLAB''s random stream, out: C -> MATLAB values, mex: the rest of the call as MATLAB times it),\n');
p('values: C values created per call, err: calls ending in an error per call\n');
p('%-14s %9s %9s %9s %9s %9s %9s %9s %6s\n', 'function', 't C', 'in', 'code', 'rng', 'out', 'mex', ...
  'values', 'err');
for i = 1:numel(S)
    P = S(i).prof;
    if isempty(P) || ~isstruct(P) || P.calls == 0, continue; end
    n = P.calls;
    p('%-14s %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.0f %6.2f\n', S(i).ad, 1e6 * S(i).tC, P.in_us / n, ...
      P.run_us / n, P.rng_us / n, P.out_us / n, 1e6 * S(i).tC - P.total_us / n, P.values / n, P.errors / n);
end
for i = 1:numel(S)
    P = S(i).prof;
    if isempty(P) || ~isstruct(P) || ~isfield(P, 'rng_mode') || P.rng_pull_fast + P.rng_pull_slow + ...
            P.rng_push_fast + P.rng_push_slow == 0
        continue;
    end
    p('%-14s random stream: read fast %d / rng %d, write fast %d / rng %d, mode %d, reason %d\n', ...
      S(i).ad, P.rng_pull_fast, P.rng_pull_slow, P.rng_push_fast, P.rng_push_slow, P.rng_mode, P.rng_why);
end
if isstruct(bench)
    p('machine: malloc+free %.1f ns, mrt scalar %.1f ns, mrt 10x10 %.1f ns, clock %.1f ns\n', ...
      bench.malloc_free_ns, bench.mrt_scalar_ns, bench.mrt_new_100_ns, bench.clock_ns);
end
p('\nTime per MATLAB function inside our C (a separate timed run): the slowest functions\n');
p('with %% of the code time and microseconds per MEX call, then the code converted inline\n');
for i = 1:numel(S)
    F = S(i).fprof;
    P = S(i).fprofP;
    if ~isstruct(P) || ~isstruct(F) || P.calls == 0 || P.run_us <= 0, continue; end
    n = P.calls;
    q = {};
    for j = 1:min(6, numel(F))
        q{end + 1} = sprintf('%s %.0f%% %.2f', F(j).ad, 100 * F(j).sure_us / P.run_us, ...
            F(j).sure_us / n); %#ok<AGROW>
    end
    rest = max(0, P.run_us - sum([F.sure_us]));
    q{end + 1} = sprintf('inline %.0f%% %.2f', 100 * rest / P.run_us, rest / n); %#ok<AGROW>
    p('%-14s %s\n', S(i).ad, strjoin(q, ' | '));
end
p('\nDifferences of our C (field: kind, details):\n');
for i = 1:numel(S)
    for j = 1:numel(S(i).fark)
        p('%s %s\n', S(i).ad, S(i).fark{j});
    end
end
fclose(fid);
save(fullfile(rdir, 'hiz_dogruluk.mat'), 'S');
fprintf('ip_hiz_dogruluk: ESIT %d, ULP4 %d, YAKIN %d, FARKLI %d; MATLAB %.1f us, C %.1f us\n', ...
    tot, 1e6 * tM, 1e6 * tC);
fprintf('report: %s\n', fn);
end

% ===========================================================================
function [say, mr, mu, fark, n] = kiyasla(om, em, wm, oc, ec, wc, say, mr, mu, fark, vaka)
% compare one call of the MEX (oc, ec, wc) with MATLAB's (om, em, wm)
n = 0;
if ~strcmp(em.identifier, ec.identifier) || ~strcmp(em.message, ec.message)
    n = 1;
    say(4) = say(4) + 1;
    fark{end + 1} = sprintf('%s: FARKLI error MATLAB [%s] C [%s]', vaka, em.identifier, ec.identifier);
    return;
end
if ~isempty(em.identifier) || ~isempty(em.message)
    n = 1;
    say(1) = say(1) + 1;     % same error
    return;
end
if isstruct(om) && isscalar(om)
    fm = fieldnames(om);
    if ~isstruct(oc) || ~isscalar(oc) || ~isequal(sort(fm), sort(fieldnames(oc)))
        n = 1;
        say(4) = say(4) + 1;
        fark{end + 1} = sprintf('%s: FARKLI output fields', vaka);
        return;
    end
    ad = fm;
    a = cellfun(@(x) om.(x), fm, 'UniformOutput', false);
    b = cellfun(@(x) oc.(x), fm, 'UniformOutput', false);
else
    ad = {'out'};
    a = {om};
    b = {oc};
end
for j = 1:numel(ad)
    n = n + 1;
    [c, rel, ulp, w] = sinif(a{j}, b{j});
    say(c) = say(c) + 1;
    if isfinite(rel), mr = max(mr, rel); end
    if isfinite(ulp), mu = max(mu, ulp); end
    if c > 1
        kat = {'ESIT', 'ULP4', 'YAKIN', 'FARKLI'};
        fark{end + 1} = sprintf('%s %s: %s %s', vaka, ad{j}, kat{c}, w); %#ok<AGROW>
    end
end
if ~isequal(wm, wc)
    n = n + 1;
    say(4) = say(4) + 1;
    fark{end + 1} = sprintf('%s: FARKLI warning MATLAB [%s] C [%s]', vaka, wm{1}, wc{1});
end
end

function [c, rel, ulp, w] = sinif(a, b)
% c: 1 ESIT, 2 ULP4, 3 YAKIN, 4 FARKLI; rel, ulp: largest differences
rel = 0;
ulp = 0;
w = '';
c = 4;
if ~strcmp(class(a), class(b))
    w = sprintf('class %s vs %s', class(a), class(b));
    return;
end
if ~isequal(size(a), size(b))
    w = sprintf('size %s vs %s', mat2str(size(a)), mat2str(size(b)));
    return;
end
if iscell(a) || isstruct(a)
    c = 1;
    if iscell(a)
        A = a(:);
        B = b(:);
    else
        f = fieldnames(a);
        if ~isequal(f, fieldnames(b))
            c = 4;
            w = 'field names';
            return;
        end
        A = struct2cell(a(:));
        B = struct2cell(b(:));
        A = A(:);
        B = B(:);
    end
    for k = 1:numel(A)
        [ck, rk, uk, wk] = sinif(A{k}, B{k});
        rel = max(rel, rk);
        ulp = max(ulp, uk);
        if ck > c
            c = ck;
            w = sprintf('{%d} %s', k, wk);
        end
    end
    return;
end
if isa(a, 'function_handle')
    if strcmp(func2str(a), func2str(b)), c = 1; else, w = 'handle'; end
    return;
end
if ~(isnumeric(a) || islogical(a) || ischar(a))
    if isequal(a, b), c = 1; else, w = sprintf('values (%s)', class(a)); end
    return;
end
if isnumeric(a) && isreal(a) ~= isreal(b)
    w = 'complexity';
    return;
end
x = a(:);
y = b(:);
if ~isfloat(x)
    nb = nnz(x ~= y);
    if nb == 0, c = 1; else, w = sprintf('%d of %d elements', nb, numel(x)); end
    return;
end
if ~isreal(x) || ~isreal(y)
    x = [real(x); imag(x)];
    y = [real(y); imag(y)];
end
x = double(x);
y = double(y);
if isa(a, 'single'), e = @(v) double(eps(single(v))); else, e = @eps; end
nx = isnan(x);
if ~isequal(nx, isnan(y))
    w = 'NaN positions';
    return;
end
ix = isinf(x);
if ~isequal(ix, isinf(y)) || ~isequal(x(ix), y(ix))
    w = 'Inf positions';
    return;
end
m = ~nx & ~ix;
x = x(m);
y = y(m);
z = x == 0 & y == 0;
if any(x ~= y) || any(z & (1 ./ x) ~= (1 ./ y))
    d = abs(x - y);
    s = max(abs(x), abs(y));
    ulp = max(d ./ e(s));
    rel = max(d ./ max(s, realmin));
    nrm = max(d) / max(max(s), realmin);     % relative to the largest element
    if any(z & (1 ./ x) ~= (1 ./ y)) && ulp == 0
        ulp = 1;           % -0 vs +0
    end
    if ulp <= 4
        c = 2;
    elseif rel <= 1e-10 || nrm <= 1e-12
        c = 3;
    else
        c = 4;
    end
    [~, k] = max(d ./ e(s));
    w = sprintf('maxRel %.3g, normRel %.3g, maxUlp %.3g (element %d of %d)', rel, nrm, ulp, k, numel(x));
else
    c = 1;
end
end

function [o, e, w] = run1(f, args)
o = [];
e = struct('identifier', '', 'message', '');
lastwarn('', '');
try
    o = feval(f, args{:});
catch err
    e = struct('identifier', err.identifier, 'message', err.message);
end
[w1, w2] = lastwarn();
w = {w2, w1};
end

function t = olc(f, V, sure)
% seconds per call over the cases V, repeated for at least sure seconds
for k = 1:numel(V)
    try, feval(f, V{k}{:}); catch, end       % warm up (loads the MEX)
end
r = 0;
n = 0;
t0 = tic;
while true
    for k = 1:numel(V)
        try, feval(f, V{k}{:}); catch, end
    end
    r = r + 1;
    n = n + numel(V);
    el = toc(t0);
    if el >= sure && r >= 3
        break;
    end
end
t = el / n;
end

function v = alan(T, ad)
v = {};
if isfield(T, ad)
    v = T.(ad);
end
end

function cfg = ayarla(cfg, ad, deger)
% set a configuration property only if this MATLAB release has it
if isprop(cfg, ad)
    cfg.(ad) = deger;
end
end

function T = kg_tipler()
% Coder input types of the kg tests (as in kg_uret)
dmat = coder.typeof(0, [Inf Inf], [1 1]);
drow = coder.typeof(0, [1 Inf], [0 1]);
crow = coder.typeof('a', [1 Inf], [0 1]);
i32r = coder.typeof(int32(0), [1 Inf], [0 1]);
u8r  = coder.typeof(uint8(0), [1 Inf], [0 1]);
T = struct( ...
    'matris', {{dmat, drow, 0}}, ...
    'veri',   {{drow, i32r, u8r, crow}}, ...
    'islec',  {{dmat, dmat, drow, drow}}, ...
    'dongu',  {{0, drow, crow}}, ...
    'metin',  {{crow, drow}}, ...
    'eksik',  {{drow, dmat}}, ...
    'program', {{drow, crow}});
end

function T = km_tipler()
% Coder input types of the km tests (as in km_uret)
dmat = coder.typeof(0, [Inf Inf], [1 1]);
drow = coder.typeof(0, [1 Inf], [0 1]);
dcol = coder.typeof(0, [Inf 1], [1 0]);
zrow = coder.typeof(complex(0), [1 Inf], [0 1]);
T = struct( ...
    'aritmetik',  {{dmat, drow, 0}}, ...
    'trig',       {{drow, zrow}}, ...
    'ozel',       {{drow, drow}}, ...
    'bessel',     {{drow, 0}}, ...
    'polinom',    {{drow, drow, drow, drow}}, ...
    'lineer',     {{dmat, dcol, dmat}}, ...
    'kucukcoz',   {{dmat, dcol}}, ...
    'ayristir',   {{dmat, dmat}}, ...
    'ozdeger',    {{dmat}}, ...
    'rasgele',    {{0, 0}}, ...
    'ara1',       {{drow, drow, drow}}, ...
    'ara2',       {{dmat, drow, drow}}, ...
    'optim',      {{0, 0, 0}}, ...
    'integral',   {{0, 0, drow, drow}}, ...
    'ode',        {{0, 0, zeros(2, 1)}}, ...
    'fourier',    {{drow, dmat, drow, drow}}, ...
    'seyrek',     {{drow, drow, drow, 0, 0, dcol}}, ...
    'seyrek_coz', {{drow, drow, drow, 0, dcol}}, ...
    'ek',         {{dmat, drow, drow}});
end
