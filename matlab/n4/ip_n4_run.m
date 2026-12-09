function rep = ip_n4_run(varargin)
%IP_N4_RUN  Faz0 Nesne / N4: verify the ctrl C library (ctrl_mex) inside
%   MATLAB.
%
%   ip_n4_run()                      everything
%   ip_n4_run('Parallel', true)      categories on parfor workers
%   ip_n4_run('arith', 'gen')        selected categories only
%   ip_n4_run('Stress', false)       skip the parfor bitwise test
%   ip_n4_run('Timing', false)       skip the timing table
%   ip_n4_run('Build', true)         rebuild ctrl_mex first (it is built
%                                    automatically when missing)
%
%   1. Every N2 reference case (same random systems, fixed seeds) is run
%      by MATLAB and by ctrl_mex, and the two results are compared: class,
%      size, sample time, order, frequency response, tf coefficients, zpk
%      values, block names. Element-wise equality of state-space matrices
%      is counted as information.
%   2. A fixed set of ctrl_mex calls runs many times on parfor workers;
%      every result is compared bit for bit with a serial run.
%   3. Timing of the same calls: MATLAB function versus ctrl_mex.
%
%   Writes matlab/n4/out/n4_rapor.txt (summary, please send it) and
%   matlab/n4/out/n4_sonuc.mat (all records). Only random systems are
%   used; nothing from your own models or code is read or stored.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(here, fullfile(root, 'matlab', 'ref'), fullfile(root, 'matlab', 'ctrl'));
outdir = fullfile(here, 'out');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

allcats = {'construct', 'convert', 'arith', 'intercon', 'gen', 'minreal', ...
    'sizes', 'names', 'descriptor', 'realize', 'extra', ...
    'query', 'freq', 'time', 'disc', 'loop', 'probe', 'probe2', 'probe3', 'probe4', 'probe5', 'probe6', 'probe7', ...
    'robust', 'classes', 'delay'};
opts = struct('Parallel', false, 'Stress', true, 'Timing', true, 'Build', false, ...
    'StressRep', 20);
optnames = fieldnames(opts);
cats = {};
i = 1;
while i <= numel(varargin)
    a = varargin{i};
    k = find(strcmpi(a, optnames), 1);
    if ~isempty(k)
        v = varargin{i + 1};
        if islogical(opts.(optnames{k}))
            v = logical(v);
        end
        opts.(optnames{k}) = v;
        i = i + 2;
    elseif any(strcmp(a, allcats))
        cats{end+1} = a; %#ok<AGROW>
        i = i + 1;
    else
        error('ip:n4:arg', 'Unknown category or option: %s', a);
    end
end
if isempty(cats)
    cats = allcats;
end

if opts.Build || exist('ctrl_mex', 'file') ~= 3
    ctrl_build();
end
meta = environment();
fprintf('N4: ctrl_mex = %s\n', meta.mexfile);

% ---- 1. N2 cases ------------------------------------------------------
C = cell(1, numel(cats));
t0 = tic;
if opts.Parallel && numel(cats) > 1
    p = gcp();
    fprintf('N4: %d kategori %d isci uzerinde\n', numel(cats), p.NumWorkers);
    parfor i = 1:numel(cats)
        C{i} = run_cat(cats{i});
    end
else
    for i = 1:numel(cats)
        C{i} = run_cat(cats{i});
    end
end
fprintf('N4: dogrulama bitti (%.0f s)\n', toc(t0));

% ---- 2. parfor bitwise test ------------------------------------------
S = [];
if opts.Stress
    fprintf('N4: parfor testi...\n');
    try
        S = ip_n4_stress(opts.StressRep, true);
    catch e
        S = struct('failed', e.message);
    end
end

% ---- 3. timing -------------------------------------------------------
T = [];
if opts.Timing
    fprintf('N4: zamanlama...\n');
    try
        T = ip_n4_timing(0.3);
    catch e
        T = struct('failed', e.message);
    end
end

rep = struct('meta', meta, 'cats', {C}, 'stress', S, 'timing', T);
lines = report(rep);
save(fullfile(outdir, 'n4_sonuc.mat'), 'rep', '-v7');
fid = fopen(fullfile(outdir, 'n4_rapor.txt'), 'w');
if fid > 0
    fprintf(fid, '%s\r\n', lines{:});
    fclose(fid);
end
fprintf('%s\n', lines{:});
fprintf('N4: rapor %s\n', fullfile(outdir, 'n4_rapor.txt'));
end

% ----------------------------------------------------------------------
function out = run_cat(cat)
ws = warning('off', 'all');
ip_n4_check('reset');
ip_ref_hook('set', @ip_n4_check);
ip_ref_progress('start', cat, false);
t0 = tic;
msg = '';
try
    feval(['ip_ref_cases_' cat]);
catch e
    msg = e.message;
end
recs = ip_n4_check('get');
ip_ref_hook('clear');
warning(ws);
if isempty(recs)
    recs = struct('id', {}, 'op', {}, 'status', {}, 'detail', {}, 'info', {}, 'tm', {}, 'tc', {});
end
out = struct('cat', cat, 'recs', recs, 'sec', toc(t0), 'msg', msg);
fprintf('%s: %d durum, %.0f s\n', cat, numel(recs), out.sec);
end

function m = environment()
m = struct();
m.date = datestr(now, 'yyyy-mm-dd HH:MM');
m.version = version;
m.arch = computer('arch');
m.control = tbver('control');
m.robust = tbver('robust');
m.mexfile = which('ctrl_mex');
d = dir(m.mexfile);
if ~isempty(d)
    m.mexdate = d(1).date;
else
    m.mexdate = '';
end
m.compiler = '';
try
    cc = mex.getCompilerConfigurations('C', 'Selected');
    if ~isempty(cc)
        m.compiler = sprintf('%s %s', cc.Name, cc.Version);
    end
catch
end
m.cores = NaN;
try
    m.cores = feature('numcores');
catch
end
m.threads = maxNumCompThreads;
end

function v = tbver(name)
v = '';
try
    t = ver(name);
    if ~isempty(t)
        v = t(1).Version;
    end
catch
end
end

% ----------------------------------------------------------------------
function L = report(rep)
m = rep.meta;
L = {sprintf('ip_n4 raporu - %s', m.date), ...
    sprintf('MATLAB %s (%s), Control %s, Robust %s', m.version, m.arch, m.control, m.robust), ...
    sprintf('Derleyici: %s', m.compiler), ...
    sprintf('ctrl_mex: %s (%s)', m.mexfile, m.mexdate), ...
    sprintf('Cekirdek: %g, maxNumCompThreads: %g', m.cores, m.threads), ''};

L{end+1} = '== 1. Dogrulama: N2 durumlari, MATLAB sonucu ile ctrl_mex sonucu';
L{end+1} = sprintf('%-10s %6s %6s %6s %8s %6s %6s | %9s %9s', 'kategori', 'toplam', ...
    'gecti', 'FAIL', 'hata-uy.', 'atla', 'betik', 'MATLAB s', 'C s');
allr = [];
for i = 1:numel(rep.cats)
    c = rep.cats{i};
    r = c.recs;
    L{end+1} = sprintf('%-10s %6d %6d %6d %8d %6d %6d | %9.2f %9.2f', c.cat, numel(r), ...
        cnt(r, 'pass'), cnt(r, 'FAIL'), cnt(r, 'error agrees'), cnt(r, 'skip'), ...
        cnt(r, 'betik hatasi'), sumf(r, 'tm'), sumf(r, 'tc')); %#ok<AGROW>
    if ~isempty(c.msg)
        L{end+1} = sprintf('   %s: uretec hatasi: %s', c.cat, c.msg); %#ok<AGROW>
    end
    if isempty(allr)
        allr = r;
    else
        allr = [allr, r]; %#ok<AGROW>
    end
end
if isempty(allr)
    return;
end
L{end+1} = sprintf('%-10s %6d %6d %6d %8d %6d %6d | %9.2f %9.2f', 'toplam', numel(allr), ...
    cnt(allr, 'pass'), cnt(allr, 'FAIL'), cnt(allr, 'error agrees'), cnt(allr, 'skip'), ...
    cnt(allr, 'betik hatasi'), sumf(allr, 'tm'), sumf(allr, 'tc'));
L{end+1} = '   (C s: ctrl_mex + MATLAB tarafinda nesne paketleme; hiz icin bolum 3)';

L{end+1} = '-- bilgi (hata degil):';
info = {};
for k = 1:numel(allr)
    if ~isempty(allr(k).info)
        info = [info, strtrim(strsplit(allr(k).info, ';'))]; %#ok<AGROW>
    end
end
L = [L, tally(info, '   ')];

L{end+1} = '-- FAIL:';
for k = find(strcmp({allr.status}, 'FAIL'))
    L{end+1} = sprintf('   %s : %s', allr(k).id, allr(k).detail); %#ok<AGROW>
end
L{end+1} = '-- betik hatalari:';
for k = find(strcmp({allr.status}, 'betik hatasi'))
    L{end+1} = sprintf('   %s : %s', allr(k).id, allr(k).detail); %#ok<AGROW>
end
L{end+1} = '-- atlanan durumlarin nedenleri:';
sk = allr(strcmp({allr.status}, 'skip'));
L = [L, tally({sk.detail}, '   ')];

% ---- stress
L{end+1} = '';
L{end+1} = '== 2. parfor testi';
S = rep.stress;
if isempty(S)
    L{end+1} = '   calistirilmadi';
elseif isfield(S, 'failed')
    L{end+1} = ['   betik hatasi: ' S.failed];
else
    L{end+1} = sprintf('   %d cagri: seri sonucla bit duzeyinde ayni %d, ayni iterasyonda tekrar ayni %d, en buyuk bagil fark %.2e, hata %d', ...
        S.n, S.same, S.repeat, S.maxdiff, numel(S.errors));
    for j = 1:numel(S.perjob)
        L{end+1} = sprintf('   %-20s ayni %4d  en buyuk fark %.2e', S.perjob(j).name, ...
            S.perjob(j).same, S.perjob(j).maxdiff); %#ok<AGROW>
    end
    for j = 1:min(5, numel(S.errors))
        L{end+1} = ['   hata: ' S.errors{j}]; %#ok<AGROW>
    end
end

% ---- timing
L{end+1} = '';
L{end+1} = '== 3. Zamanlama (mikrosaniye / cagri; ctrl: paketlenmis girdilerle)';
T = rep.timing;
if isempty(T)
    L{end+1} = '   calistirilmadi';
elseif isfield(T, 'failed')
    L{end+1} = ['   betik hatasi: ' T.failed];
else
    L{end+1} = sprintf('   %-20s %12s %12s %8s', 'islem', 'MATLAB', 'ctrl_mex', 'kat');
    for j = 1:numel(T)
        L{end+1} = sprintf('   %-20s %12.1f %12.1f %8.1f', T(j).name, T(j).us_matlab, ...
            T(j).us_ctrl, T(j).speedup); %#ok<AGROW>
    end
end
end

function n = cnt(r, s)
if isempty(r)
    n = 0;
else
    n = sum(strcmp({r.status}, s));
end
end

function t = sumf(r, f)
if isempty(r)
    t = 0;
else
    v = [r.(f)];
    t = sum(v(isfinite(v)));
end
end

function L = tally(items, pre)
L = {};
if isempty(items)
    L{1} = [pre '(yok)'];
    return;
end
[u, ~, j] = unique(items);
n = accumarray(j(:), 1);
[n, o] = sort(n, 'descend');
for k = 1:numel(u)
    L{end+1} = sprintf('%s%5d  %s', pre, n(k), u{o(k)}); %#ok<AGROW>
end
end
