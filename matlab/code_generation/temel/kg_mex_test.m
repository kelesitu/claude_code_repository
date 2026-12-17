function S = kg_mex_test(varargin)
%KG_MEX_TEST  Build kg_matris, kg_veri, kg_islec and kg_dongu as MEX files
%   with ipc_build and compare them with MATLAB on the kg_girdiler cases.
%
%   S = kg_mex_test()
%   S = kg_mex_test('Debug', true)     (options are passed to ipc_build)
%
%   The MEX files go to build_mex/kg_test (the Control layer is not
%   needed and is left out). For every case each output field is compared:
%   class, size, complexity and values bit for bit (integers exactly,
%   single in single precision, NaN equal to NaN, the sign of zero
%   counts). Errors and warnings are compared too, and the time of both
%   is measured.
%
%   The report goes to matlab/code_generation/temel/out/kg_mex_rapor.txt
%   (send this file back). It names only our test functions, cases and
%   output fields.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(fileparts(here)));
addpath(here);
addpath(fullfile(root, 'matlab', 'faz1'));
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
outdir = fullfile(root, 'build_mex', 'kg_test');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
names = {'matris', 'veri', 'islec', 'dongu'};
files = cellfun(@(n) fullfile(here, ['kg_' n '.m']), names, 'UniformOutput', false);
t0 = tic;
B = ipc_build(files, 'Out', outdir, 'Ctrl', false, varargin{:});
tbuild = toc(t0);
addpath(outdir);

G = kg_girdiler();
S = struct('id', {}, 'nfield', {}, 'nsame', {}, 'what', {}, 'tm', {}, 'tc', {});
calls = {};
for i = 1:numel(names)
    f = ['kg_' names{i}];
    cases = G.(names{i});
    for k = 1:numel(cases)
        args = cases{k};
        calls(end + 1, :) = {f, args}; %#ok<AGROW>
        [om, em, wm, tm] = run1(f, args);
        [oc, ec, wc, tc] = run1([f '_c'], args);
        what = {};
        nf = 0;
        ns = 0;
        if ~strcmp(em.identifier, ec.identifier) || ~strcmp(em.message, ec.message)
            what{end + 1} = sprintf('error: MATLAB [%s] %s | C [%s] %s', ...
                em.identifier, em.message, ec.identifier, ec.message); %#ok<AGROW>
        elseif isempty(em.message)
            if isstruct(om) && isstruct(oc) && isscalar(om) && isscalar(oc)
                fm = fieldnames(om);
                for j = 1:numel(fm)
                    nf = nf + 1;
                    if ~isfield(oc, fm{j})
                        what{end + 1} = sprintf('%s: missing in C output', fm{j}); %#ok<AGROW>
                        continue;
                    end
                    w = differ(om.(fm{j}), oc.(fm{j}));
                    if isempty(w)
                        ns = ns + 1;
                    else
                        what{end + 1} = sprintf('%s: %s', fm{j}, w); %#ok<AGROW>
                    end
                end
                extra = setdiff(fieldnames(oc), fm);
                for j = 1:numel(extra)
                    what{end + 1} = sprintf('%s: extra field in C output', extra{j}); %#ok<AGROW>
                end
            else
                nf = 1;
                w = differ(om, oc);
                if isempty(w)
                    ns = 1;
                else
                    what{end + 1} = w; %#ok<AGROW>
                end
            end
        end
        if ~isequal(wm, wc)
            what{end + 1} = sprintf('warning: MATLAB [%s|%s], C [%s|%s]', wm{1}, wm{2}, wc{1}, wc{2}); %#ok<AGROW>
        end
        S(end + 1) = struct('id', sprintf('%s case %d', f, k), 'nfield', nf, ...
            'nsame', ns, 'what', {what}, 'tm', tm, 'tc', tc); %#ok<AGROW>
    end
end

% timing of the whole list, a few rounds (warnings off)
ws = warning('off', 'all');
reps = 20;
tm = tic;
for r = 1:reps
    for k = 1:size(calls, 1)
        run1(calls{k, 1}, calls{k, 2});
    end
end
tm = toc(tm) / reps;
tc = tic;
for r = 1:reps
    for k = 1:size(calls, 1)
        run1([calls{k, 1} '_c'], calls{k, 2});
    end
end
tc = toc(tc) / reps;
warning(ws);

rep = fullfile(here, 'out');
if ~exist(rep, 'dir')
    mkdir(rep);
end
fn = fullfile(rep, 'kg_mex_rapor.txt');
fid = fopen(fn, 'w');
p = @(varargin) fprintf(fid, varargin{:});
p('kg_mex_test  %s  MATLAB %s  %s\n', datestr(now, 31), version, computer);
cc = mex.getCompilerConfigurations('C', 'Selected');
p('compiler: %s %s\n', cc.Name, cc.Version);
p('build: %.1f s, %d MEX files, missing: %s\n', tbuild, numel(B.mex), strjoin(B.missing, ' '));
nd = sum(cellfun(@numel, {S.what}));
p('fields: %d same of %d; differences: %d\n', sum([S.nsame]), sum([S.nfield]), nd);
p('one pass over all cases: MATLAB %.2f ms, MEX %.2f ms\n', 1e3 * tm, 1e3 * tc);
for k = 1:numel(S)
    for j = 1:numel(S(k).what)
        p('FARK %s: %s\n', S(k).id, S(k).what{j});
    end
end
fclose(fid);
fprintf('kg_mex_test: %d of %d fields same, %d differences (report %s)\n', ...
    sum([S.nsame]), sum([S.nfield]), nd, fn);
end

function [o, e, w, t] = run1(f, args)
o = [];
e = struct('identifier', '', 'message', '');
lastwarn('', '');
t = tic;
try
    o = feval(f, args{:});
catch err
    e = struct('identifier', err.identifier, 'message', err.message);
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
    x = a(:);
    y = b(:);
    if isinteger(x) || islogical(x) || ischar(x)
        bad = x ~= y;                       % exact, also for int64
    else
        bad = ~(x == y | (isnan(x) & isnan(y)));
        z = real(x) == 0 & real(y) == 0;
        bad = bad | (z & sign(1 ./ real(x)) ~= sign(1 ./ real(y)));
    end
    if any(bad)
        k = find(bad, 1);
        w = sprintf('%d of %d elements differ, first at %d: %s vs %s', nnz(bad), numel(x), k, ...
            num2str(x(k), 17), num2str(y(k), 17));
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
