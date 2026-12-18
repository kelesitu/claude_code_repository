function summary = ip_ref_run(varargin)
%IP_REF_RUN  Faz0 Nesne / N2: generate MATLAB reference data.
%
%   ip_ref_run()                        % all categories, one after another
%   ip_ref_run('Parallel', true)        % categories on parfor workers
%   ip_ref_run('construct', 'arith')    % selected categories only
%   ip_ref_run('Resume', false)         % redo categories already saved
%   ip_ref_run('Verbose', true)         % print every case name (finds a
%                                       % case that hangs)
%
%   For each category, writes matlab/ref/out/ref_<category>.mat (-v7),
%   plus a summary matlab/ref/out/ref_ozet.txt. Categories whose file
%   already exists are skipped (Resume, default true), so an interrupted
%   run (Ctrl+C) continues where it stopped.
%
%   Only randomly generated systems are used (fixed seeds); nothing from
%   your own models or code is read or stored.
%
%   Categories: construct, convert, arith, intercon, gen, minreal, sizes,
%   names, descriptor, realize, extra (Faz0 Nesne); query, freq, time,
%   disc, loop (Faz0b toolbox functions); probe, probe2, probe3, probe4
%   (round-6 to round-9 rule probes), probe5 (round 16: allmargin with
%   time delays), probe6 (round 17: c2d / d2c / d2d with fractional
%   delays), probe7 (round 18: tustin ties of MIMO tf delays); robust (round 12: loopsens, mussv,
%   mussvextract, diskmargin, robstab); classes (round 13: which object
%   classes each function accepts; meant for ip_n4_run('classes')); delay
%   (round 14: models with time delays through every function); temel
%   (Faz1: MATLAB core functions and value semantics, docs/faz1_temel_liste.md);
%   rasgele (Faz1: rng/rand/randn/randi/randperm/RandStream streams);
%   temel2 (Faz1: follow-up edge cases of 'temel'); donustur (Faz1 step 4:
%   the converter's test functions tests/m/conv/cv_*.m); rasgele2 (Faz1:
%   randperm(n, k) paths and word use for many n and k); rasgele3 (Faz1:
%   long randn runs on the legacy 'v5normal' generator); temel3 (Faz1:
%   degree functions, complex log/log1p/expm1/power on dense grids, and
%   complex products and quotients of Inf, NaN and signed zeros); temel4
%   (Faz1: built-in or .m for every function of the C library, error
%   identifiers of too many inputs/outputs, real times complex products).
%
%   Please send back the whole matlab/ref/out folder (for example by
%   committing it to the dev branch). If the summary lists script errors
%   ("betik hatasi"), those are bugs in these scripts; please send the
%   summary text.

here = fileparts(mfilename('fullpath'));
addpath(here);
addpath(fullfile(fileparts(fileparts(here)), 'matlab', 'faz1'));
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
outdir = fullfile(here, 'out');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

allcats = {'construct', 'convert', 'arith', 'intercon', 'gen', 'minreal', ...
    'sizes', 'names', 'descriptor', 'realize', 'extra', ...
    'query', 'freq', 'time', 'disc', 'loop', 'probe', 'probe2', 'probe3', 'probe4', 'probe5', 'probe6', 'probe7', ...
    'robust', 'classes', 'delay', 'temel', 'rasgele', 'temel2', 'donustur', 'rasgele2', 'rasgele3', 'temel3', 'temel4'};
opts = struct('Parallel', false, 'Resume', true, 'Verbose', false);
optnames = fieldnames(opts);
cats = {};
i = 1;
while i <= numel(varargin)
    a = varargin{i};
    k = find(strcmpi(a, optnames), 1);
    if ~isempty(k)
        opts.(optnames{k}) = logical(varargin{i + 1});
        i = i + 2;
    elseif any(strcmp(a, allcats))
        cats{end+1} = a; %#ok<AGROW>
        i = i + 1;
    else
        error('ip:ref:arg', 'Unknown category or option: %s', a);
    end
end
if isempty(cats)
    cats = allcats;
end

meta = struct();
meta.generator = 'ip_ref v2';
meta.date = datestr(now, 'yyyy-mm-dd HH:MM');
meta.release = version('-release');
meta.version = version;
meta.arch = computer('arch');
meta.control = tbver('control');
meta.robust = tbver('robust');

todo = {};
for i = 1:numel(cats)
    f = fullfile(outdir, ['ref_' cats{i} '.mat']);
    if opts.Resume && exist(f, 'file')
        fprintf('%s: dosya zaten var, atlandi (yeniden uretmek icin ''Resume'', false)\n', cats{i});
    else
        todo{end+1} = cats{i}; %#ok<AGROW>
    end
end

S = cell(1, numel(todo));
if opts.Parallel && numel(todo) > 1
    p = gcp();
    fprintf('%d kategori %d isci uzerinde calisiyor; her kategori bitince ozeti yazilir.\n', ...
        numel(todo), p.NumWorkers);
    verbose = opts.Verbose;
    parfor i = 1:numel(todo)
        S{i} = run_one(todo{i}, outdir, meta, verbose);
    end
    for i = 1:numel(S)
        fprintf('%s\n', S{i}.lines{:});
    end
else
    for i = 1:numel(todo)
        S{i} = run_one(todo{i}, outdir, meta, opts.Verbose);
    end
end

% summary of everything in outdir (also categories from earlier runs)
lines = {sprintf('ip_ref ozeti - MATLAB %s, Control %s, Robust %s', ...
    meta.version, meta.control, meta.robust)};
summary = struct('cat', {}, 'lines', {});
for i = 1:numel(S)
    summary(end+1) = S{i}; %#ok<AGROW>
end
for i = 1:numel(allcats)
    f = fullfile(outdir, ['ref_' allcats{i} '.mat']);
    if exist(f, 'file')
        d = load(f, 'cases');
        L = describe(allcats{i}, d.cases);
        lines = [lines, L]; %#ok<AGROW>
    end
end
fid = fopen(fullfile(outdir, 'ref_ozet.txt'), 'w');
if fid > 0
    fprintf(fid, '%s\r\n', lines{:});
    fclose(fid);
end
fprintf('Referans dosyalari: %s\n', outdir);
end

% ----------------------------------------------------------------------
function s = run_one(cat, outdir, meta, verbose)
ws = warning('off', 'all');
t0 = tic;
ip_ref_progress('start', cat, verbose);
try
    cases = feval(['ip_ref_cases_' cat]);
catch err
    cases = ip_ref_fail([cat '/generator'], err);
end
save(fullfile(outdir, ['ref_' cat '.mat']), 'cases', 'meta', '-v7');
warning(ws);
s = struct('cat', cat, 'lines', {describe(cat, cases)});
s.lines{1} = sprintf('%s | %.0f s', s.lines{1}, toc(t0));
onworker = false;
try
    onworker = ~isempty(getCurrentTask());
catch
end
if ~onworker   % on a worker the client prints the lines
    fprintf('%s\n', s.lines{:});
end
end

function L = describe(cat, cases)
ok = [cases.ok];
h = [cases.harness];
L = {sprintf('%-10s toplam %4d | basarili %4d | MATLAB hatasi %3d | betik hatasi %3d', ...
    cat, numel(cases), sum(ok), sum(~ok & ~h), sum(h))};
for k = find(h)
    L{end+1} = sprintf('   betik hatasi: %s : %s', cases(k).id, cases(k).harnessmsg); %#ok<AGROW>
end
if isfield(cases, 'sec')
    sec = [cases.sec];
    [sec, idx] = sort(sec, 'descend');
    for k = 1:min(3, numel(sec))
        if sec(k) > 2
            L{end+1} = sprintf('   en yavas: %.1f s  %s', sec(k), cases(idx(k)).id); %#ok<AGROW>
        end
    end
end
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
