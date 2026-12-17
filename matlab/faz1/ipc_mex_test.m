function S = ipc_mex_test(varargin)
%IPC_MEX_TEST  Build the converter's test functions as MEX files and
%   compare them with MATLAB.
%
%   S = ipc_mex_test()
%   S = ipc_mex_test('Debug', true)     (options are passed to ipc_build)
%
%   Converts tests/m/conv/cv_*.m with ipc_build (MEX files in
%   build_mex/ipc_test), runs every case of ip_ref_donustur_list in MATLAB
%   and through the MEX files, and compares outputs (class, size,
%   complexity, values bit for bit), error identifiers and messages, and
%   warnings. It also measures how long both take.
%
%   The report goes to matlab/faz1/out/ipc_mex_rapor.txt (send this file
%   back). It names only the test cases, which are ours; nothing of your
%   own code is read.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
conv = fullfile(root, 'tests', 'm', 'conv');
addpath(conv);
addpath(fullfile(root, 'matlab', 'ref'));
outdir = fullfile(root, 'build_mex', 'ipc_test');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
d = dir(fullfile(conv, 'cv_*.m'));
files = cellfun(@(n) fullfile(conv, n), {d.name}, 'UniformOutput', false);
t0 = tic;
B = ipc_build(files, 'Out', outdir, varargin{:});
tbuild = toc(t0);
addpath(outdir);

C = ip_ref_donustur_list();
n = size(C, 1);
S = struct('id', C(:, 1), 'same', false, 'what', '', 'tm', 0, 'tc', 0);
for k = 1:n
    f = C{k, 2};
    args = C{k, 3};
    nout = C{k, 4};
    [om, em, wm, S(k).tm] = run1(f, args, nout);
    [oc, ec, wc, S(k).tc] = run1([f '_c'], args, nout);
    what = '';
    if ~strcmp(em.identifier, ec.identifier)
        what = sprintf('error id: MATLAB [%s], C [%s]', em.identifier, ec.identifier);
    elseif ~strcmp(em.message, ec.message)
        what = sprintf('error message: MATLAB [%s], C [%s]', em.message, ec.message);
    elseif isempty(em.identifier) && isempty(em.message)
        for j = 1:numel(om)
            w = differ(om{j}, oc{j});
            if ~isempty(w)
                what = sprintf('output %d: %s', j, w);
                break;
            end
        end
    end
    if isempty(what) && ~isequal(wm, wc)
        what = sprintf('warning: MATLAB [%s|%s], C [%s|%s]', wm{1}, wm{2}, wc{1}, wc{2});
    end
    S(k).same = isempty(what);
    S(k).what = what;
end

% timing of the whole list, a few rounds (warnings off)
ws = warning('off', 'all');
reps = 20;
tm = tic;
for r = 1:reps
    for k = 1:n
        run1(C{k, 2}, C{k, 3}, C{k, 4});
    end
end
tm = toc(tm) / reps;
tc = tic;
for r = 1:reps
    for k = 1:n
        run1([C{k, 2} '_c'], C{k, 3}, C{k, 4});
    end
end
tc = toc(tc) / reps;
warning(ws);

rep = fullfile(here, 'out');
if ~exist(rep, 'dir')
    mkdir(rep);
end
fn = fullfile(rep, 'ipc_mex_rapor.txt');
fid = fopen(fn, 'w');
p = @(varargin) fprintf(fid, varargin{:});
p('ipc_mex_test  %s  MATLAB %s  %s\n', datestr(now, 31), version, computer);
cc = mex.getCompilerConfigurations('C', 'Selected');
p('compiler: %s %s\n', cc.Name, cc.Version);
p('build: %.1f s, %d MEX files, rng %d, missing: %s\n', tbuild, numel(B.mex), B.rng, strjoin(B.missing, ' '));
p('cases: %d same, %d different\n', sum([S.same]), sum(~[S.same]));
p('one pass over the list: MATLAB %.2f ms, MEX %.2f ms\n', 1e3 * tm, 1e3 * tc);
for k = find(~[S.same])
    p('FARK %s: %s\n', S(k).id, S(k).what);
end
fclose(fid);
fprintf('ipc_mex_test: %d same, %d different (report %s)\n', sum([S.same]), sum(~[S.same]), fn);
for k = find(~[S.same])
    fprintf('  FARK %s: %s\n', S(k).id, S(k).what);
end
end

function [o, e, w, t] = run1(f, args, nout)
o = cell(1, nout);
e = struct('identifier', '', 'message', '');
lastwarn('', '');
t = tic;
try
    if nout == 0
        feval(f, args{:});
    else
        [o{:}] = feval(f, args{:});
    end
catch err
    e = struct('identifier', err.identifier, 'message', err.message);
    o = {};
end
t = toc(t);
[w1, w2] = lastwarn();
w = {w1, w2};
end

function w = differ(a, b)
% '' when a and b are the same value (class, size, complexity, bits)
w = '';
if ~strcmp(class(a), class(b))
    w = sprintf('class %s vs %s', class(a), class(b));
elseif ~isequal(size(a), size(b))
    w = sprintf('size %s vs %s', mat2str(size(a)), mat2str(size(b)));
elseif isnumeric(a) && ~isreal(a) ~= ~isreal(b)
    w = 'complexity';
elseif isnumeric(a) || islogical(a) || ischar(a)
    x = double(a(:));
    y = double(b(:));
    bad = ~(x == y | (isnan(x) & isnan(y)));
    if isnumeric(a)
        bad = bad | (x == 0 & y == 0 & sign(1 ./ x) ~= sign(1 ./ y));
    end
    if any(bad)
        k = find(bad, 1);
        w = sprintf('element %d: %s vs %s', k, num2str(x(k), 17), num2str(y(k), 17));
    end
elseif iscell(a)
    for k = 1:numel(a)
        w = differ(a{k}, b{k});
        if ~isempty(w)
            w = sprintf('{%d} %s', k, w);
            return;
        end
    end
elseif isstruct(a)
    fa = fieldnames(a);
    fb = fieldnames(b);
    if ~isequal(fa, fb)
        w = 'field names';
        return;
    end
    for k = 1:numel(a)
        for j = 1:numel(fa)
            w = differ(a(k).(fa{j}), b(k).(fa{j}));
            if ~isempty(w)
                w = sprintf('(%d).%s %s', k, fa{j}, w);
                return;
            end
        end
    end
elseif isa(a, 'function_handle')
    if ~strcmp(func2str(a), func2str(b))
        w = sprintf('handle %s vs %s', func2str(a), func2str(b));
    end
end
end
