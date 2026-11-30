function summary = ip_ref_run(varargin)
%IP_REF_RUN  Faz0 Nesne / N2: generate MATLAB reference data.
%
%   ip_ref_run()                       % all categories
%   ip_ref_run('construct', 'arith')   % selected categories
%
%   For each category, writes matlab/ref/out/ref_<category>.mat (-v7),
%   plus a summary matlab/ref/out/ref_ozet.txt.
%
%   Only randomly generated systems are used (fixed seeds); nothing from
%   your own models or code is read or stored.
%
%   Categories: construct, convert, arith, intercon, gen, minreal, sizes,
%   names.
%
%   Please send back the whole matlab/ref/out folder (for example by
%   committing it to the dev branch). If the summary lists "harness"
%   errors, those are bugs in these scripts; please send the summary text.

here = fileparts(mfilename('fullpath'));
addpath(here);
outdir = fullfile(here, 'out');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

allcats = {'construct', 'convert', 'arith', 'intercon', 'gen', 'minreal', ...
    'sizes', 'names'};
if nargin == 0
    cats = allcats;
else
    cats = varargin;
end

meta = struct();
meta.generator = 'ip_ref v1';
meta.date = datestr(now, 'yyyy-mm-dd HH:MM');
meta.release = version('-release');
meta.version = version;
meta.arch = computer('arch');
meta.control = tbver('control');
meta.robust = tbver('robust');

ws = warning('off', 'all');
cleanup = onCleanup(@() warning(ws));

lines = {};
lines{end+1} = sprintf('ip_ref ozeti - MATLAB %s, Control %s, Robust %s', ...
    meta.version, meta.control, meta.robust);
summary = struct('cat', {}, 'total', {}, 'ok', {}, 'matlab_err', {}, ...
    'harness_err', {}, 'seconds', {});
for i = 1:numel(cats)
    cat = cats{i};
    t0 = tic;
    try
        cases = feval(['ip_ref_cases_' cat]);
    catch err
        cases = ip_ref_fail([cat '/generator'], err);
    end
    file = fullfile(outdir, ['ref_' cat '.mat']);
    save(file, 'cases', 'meta', '-v7');
    s = struct();
    s.cat = cat;
    s.total = numel(cases);
    s.ok = sum([cases.ok]);
    s.harness_err = sum([cases.harness]);
    s.matlab_err = s.total - s.ok - sum([cases.harness] & ~[cases.ok]);
    s.seconds = toc(t0);
    summary(end+1) = s; %#ok<AGROW>
    lines{end+1} = sprintf('%-10s toplam %4d | basarili %4d | MATLAB hatasi %3d | betik hatasi %3d | %.1f s', ...
        cat, s.total, s.ok, s.matlab_err, s.harness_err, s.seconds); %#ok<AGROW>
    fprintf('%s\n', lines{end});
    for k = find([cases.harness])
        lines{end+1} = sprintf('   betik hatasi: %s : %s', cases(k).id, cases(k).harnessmsg); %#ok<AGROW>
        fprintf('%s\n', lines{end});
    end
end

fid = fopen(fullfile(outdir, 'ref_ozet.txt'), 'w');
if fid > 0
    fprintf(fid, '%s\r\n', lines{:});
    fclose(fid);
end
fprintf('Referans dosyalari: %s\n', outdir);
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
