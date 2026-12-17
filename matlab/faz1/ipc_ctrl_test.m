function S = ipc_ctrl_test(varargin)
%IPC_CTRL_TEST  Build the Control test functions as MEX files and compare
%   them with MATLAB.
%
%   S = ipc_ctrl_test()
%   S = ipc_ctrl_test('Debug', true)     (options are passed to ipc_build)
%
%   Converts tests/m/conv_ctrl/cc_*.m (objective and constraint functions
%   written for the test, with Control System and Robust Control Toolbox
%   functions) with ipc_build (MEX files in build_mex/ipc_ctrl_test), runs
%   the cases below in MATLAB and through the MEX files, and compares the
%   outputs: numbers with a relative tolerance (the C library computes
%   them with its own algorithms), models by class, size, sample time,
%   names, delays, blocks and frequency response; error identifiers and
%   messages. It also measures the time of one call of each.
%
%   The first run converts the Control layer to C and compiles it (a few
%   minutes); later runs reuse it.
%
%   The report goes to matlab/faz1/out/ipc_ctrl_rapor.txt (send this file
%   back). It names only the test cases, which are ours.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
conv = fullfile(root, 'tests', 'm', 'conv_ctrl');
addpath(here);
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
addpath(conv);
outdir = fullfile(root, 'build_mex', 'ipc_ctrl_test');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
d = dir(fullfile(conv, 'cc_*.m'));
files = cellfun(@(n) fullfile(conv, n), {d.name}, 'UniformOutput', false);
t0 = tic;
B = ipc_build(files, 'Out', outdir, varargin{:});
tbuild = toc(t0);
addpath(outdir);

C = cases();
n = size(C, 1);
S = struct('id', C(:, 1), 'grade', '', 'rd', 0, 'what', '', 'tm', 0, 'tc', 0);
for k = 1:n
    f = C{k, 2};
    args = C{k, 3};
    nout = C{k, 4};
    [om, em] = run1(f, args, nout);
    [oc, ec] = run1([f '_c'], args, nout);
    rd = 0;
    what = '';
    if ~strcmp(em.identifier, ec.identifier)
        what = sprintf('error id: MATLAB [%s], C [%s]', em.identifier, ec.identifier);
        if isempty(ec.identifier) && ~isempty(ec.message)
            what = sprintf('%s: %s', what, ec.message);
        end
    elseif ~strcmp(em.message, ec.message)
        what = sprintf('error message: MATLAB [%s], C [%s]', em.message, ec.message);
    elseif isempty(em.identifier) && isempty(em.message)
        for j = 1:numel(om)
            [w, r] = differ(om{j}, oc{j});
            rd = max(rd, r);
            if ~isempty(w)
                what = sprintf('output %d: %s', j, w);
                break;
            end
        end
    end
    if ~isempty(what) || rd > 1e-6
        S(k).grade = 'FARK';
    elseif rd > 1e-12
        S(k).grade = 'YAKIN';
    else
        S(k).grade = 'AYNI';
    end
    S(k).rd = rd;
    S(k).what = what;
    S(k).tm = time1(f, args, nout);
    S(k).tc = time1([f '_c'], args, nout);
end

rep = fullfile(here, 'out');
if ~exist(rep, 'dir')
    mkdir(rep);
end
fn = fullfile(rep, 'ipc_ctrl_rapor.txt');
fid = fopen(fn, 'w');
p = @(varargin) fprintf(fid, varargin{:});
p('ipc_ctrl_test  %s  MATLAB %s  %s\n', datestr(now, 31), version, computer);
cc = mex.getCompilerConfigurations('C', 'Selected');
p('compiler: %s %s\n', cc.Name, cc.Version);
p('build: %.1f s, %d MEX files, ctrl %d, missing: %s\n', tbuild, numel(B.mex), B.ctrl, ...
    strjoin(B.missing, ' '));
p('cases: %d AYNI, %d YAKIN (rel <= 1e-6), %d FARK\n', sum(strcmp({S.grade}, 'AYNI')), ...
    sum(strcmp({S.grade}, 'YAKIN')), sum(strcmp({S.grade}, 'FARK')));
p('%-18s %-6s %10s %10s %10s  %s\n', 'case', 'grade', 'max rel', 'MATLAB ms', 'MEX ms', 'note');
for k = 1:n
    p('%-18s %-6s %10.2e %10.3f %10.3f  %s\n', S(k).id, S(k).grade, S(k).rd, 1e3 * S(k).tm, ...
        1e3 * S(k).tc, S(k).what);
end
fclose(fid);
fprintf('ipc_ctrl_test: %d AYNI, %d YAKIN, %d FARK (report %s)\n', sum(strcmp({S.grade}, 'AYNI')), ...
    sum(strcmp({S.grade}, 'YAKIN')), sum(strcmp({S.grade}, 'FARK')), fn);
for k = find(strcmp({S.grade}, 'FARK'))
    fprintf('  FARK %s: %s (max rel %.2e)\n', S(k).id, S(k).what, S(k).rd);
end
end

function C = cases()
% {id, function, arguments, nargout}
G1 = tf(1, [1 2 1]);
G1.InputName = 'u';
K1 = tunableGain('K', 1, 1);
K1.Gain.Value = 3;
G2 = ss(tf(4, [1 3 2]));
G2.InputName = 'u';
G2.OutputName = 'y';
G2.StateName = {'x1'; 'x2'};
G2.InputDelay = 0.2;
K2 = tunableGain('K', 1, 1);
K2.Gain.Value = 0.5;
K2.Gain.Minimum = 0;
C = {
    'pi_amac_1',       'cc_pi_amac',       {[0.8 0.6]},   2
    'pi_amac_2',       'cc_pi_amac',       {[2 1.5]},     2
    'pi_amac_hata',    'cc_pi_amac',       {1},           2
    'pi_kisit_1',      'cc_pi_kisit',      {[1.5 0.8]},   2
    'pi_kisit_2',      'cc_pi_kisit',      {[0.4 0.1]},   2
    'genss_amac_1',    'cc_genss_amac',    {[1.5 0.8]},   3
    'genss_amac_2',    'cc_genss_amac',    {[4 2]},       3
    'robust_kisit_1',  'cc_robust_kisit',  {[1.5 0.8]},   2
    'robust_kisit_2',  'cc_robust_kisit',  {[0.5 0.3]},   2
    'ss_amac_1',       'cc_ss_amac',       {[2 1 0.5]},   3
    'ss_amac_2',       'cc_ss_amac',       {[10 0.1 2]},  3
    'gecikme_amac_1',  'cc_gecikme_amac',  {[0.3 0.7]},   2
    'gecikme_amac_2',  'cc_gecikme_amac',  {[1 0.2]},     2
    'model_gc_1',      'cc_model_gc',      {G1, K1},      4
    'model_gc_2',      'cc_model_gc',      {G2, K2},      4
    };
end

function [o, e] = run1(f, args, nout)
o = cell(1, nout);
e = struct('identifier', '', 'message', '');
try
    [o{:}] = feval(f, args{:});
catch err
    e = struct('identifier', err.identifier, 'message', err.message);
    o = {};
end
end

function t = time1(f, args, nout)
% median time of one call (at least 5 calls, about 0.3 s at most)
o = cell(1, nout);
tt = zeros(1, 0);
t0 = tic;
while numel(tt) < 5 || (toc(t0) < 0.3 && numel(tt) < 200)
    t1 = tic;
    try
        [o{:}] = feval(f, args{:}); %#ok<NASGU>
    catch
    end
    tt(end + 1) = toc(t1); %#ok<AGROW>
end
t = median(tt);
end

function [w, rd] = differ(a, b)
% w: '' when a and b agree (rd: largest relative difference of numbers)
w = '';
rd = 0;
if ~strcmp(class(a), class(b))
    w = sprintf('class %s vs %s', class(a), class(b));
elseif isa(a, 'InputOutputModel')
    [w, rd] = differ_model(a, b);
elseif ~isequal(size(a), size(b))
    w = sprintf('size %s vs %s', mat2str(size(a)), mat2str(size(b)));
elseif isnumeric(a) || islogical(a)
    rd = numdiff(double(a), double(b));
    if rd > 1e-6 && isvector(a)
        % the same values in another order (roots, poles)
        r2 = numdiff(sortc(double(a)), sortc(double(b)));
        if r2 < rd
            rd = r2;
        end
    end
elseif ischar(a)
    if ~strcmp(a, b)
        w = sprintf('text "%s" vs "%s"', a, b);
    end
elseif iscell(a)
    for k = 1:numel(a)
        [w, r] = differ(a{k}, b{k});
        rd = max(rd, r);
        if ~isempty(w)
            w = sprintf('{%d} %s', k, w);
            return;
        end
    end
elseif isstruct(a)
    fa = fieldnames(a);
    fb = fieldnames(b);
    if ~isequal(fa, fb)
        w = sprintf('field names %s vs %s', strjoin(fa', ','), strjoin(fb', ','));
        return;
    end
    for k = 1:numel(a)
        for j = 1:numel(fa)
            [w, r] = differ(a(k).(fa{j}), b(k).(fa{j}));
            rd = max(rd, r);
            if ~isempty(w)
                w = sprintf('(%d).%s %s', k, fa{j}, w);
                return;
            end
        end
    end
end
end

function [w, rd] = differ_model(a, b)
w = '';
rd = 0;
if ~isequal(size(a), size(b))
    w = sprintf('size %s vs %s', mat2str(size(a)), mat2str(size(b)));
    return;
end
if a.Ts ~= b.Ts
    w = sprintf('Ts %g vs %g', a.Ts, b.Ts);
    return;
end
props = {'InputName', 'OutputName'};
for i = 1:numel(props)
    if ~isequal(a.(props{i}), b.(props{i}))
        w = sprintf('%s differs', props{i});
        return;
    end
end
if isa(a, 'StateSpaceModel') || isa(a, 'tf') || isa(a, 'zpk')
    dl = {'InputDelay', 'OutputDelay'};
    for i = 1:numel(dl)
        r = numdiff(a.(dl{i}), b.(dl{i}));
        rd = max(rd, r);
        if r > 1e-6
            w = sprintf('%s differs', dl{i});
            return;
        end
    end
    if isa(a, 'ss')
        if numel(a.InternalDelay) ~= numel(b.InternalDelay)
            w = sprintf('%d vs %d internal delays', numel(a.InternalDelay), numel(b.InternalDelay));
            return;
        end
        if order(a) ~= order(b)
            w = sprintf('order %d vs %d', order(a), order(b));
            return;
        end
        if ~isequal(a.StateName, b.StateName)
            w = 'StateName differs';
            return;
        end
    end
end
if isa(a, 'genss') || isa(a, 'uss')
    if ~isequal(sort(fieldnames(a.Blocks)), sort(fieldnames(b.Blocks)))
        w = 'Blocks differ';
        return;
    end
end
if isa(a, 'tunableGain')
    f = {'Value', 'Minimum', 'Maximum', 'Free'};
    for i = 1:numel(f)
        r = numdiff(double(a.Gain.(f{i})), double(b.Gain.(f{i})));
        rd = max(rd, r);
        if r > 1e-6
            w = sprintf('Gain.%s differs', f{i});
            return;
        end
    end
end
wf = [0.1 0.5 1 2 10];
if a.Ts > 0
    wf = wf(wf < pi / a.Ts);
end
ha = freqresp(a, wf);
hb = freqresp(b, wf);
rd = max(rd, numdiff(ha, hb));
end

function rd = numdiff(x, y)
% largest |x - y| / max(1, |x|) (Inf and NaN in the same places agree)
x = x(:);
y = y(:);
if numel(x) ~= numel(y)
    rd = Inf;
    return;
end
same = (x == y) | (isnan(x) & isnan(y));
d = abs(x - y) ./ max(1, abs(x));
d(isnan(d)) = Inf;
d(same) = 0;
if isempty(d)
    rd = 0;
else
    rd = max(d);
end
end

function x = sortc(x)
x = x(:);
[~, k] = sortrows([real(x), imag(x)]);
x = x(k);
end
