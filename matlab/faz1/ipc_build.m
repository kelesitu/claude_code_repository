function R = ipc_build(files, varargin)
%IPC_BUILD  Convert MATLAB functions to C and build a MEX file for each.
%
%   R = ipc_build({'amac.m', 'kisit.m'})
%
%   converts the files with ipc_c and builds one MEX file per file: for
%   amac.m it is amac_c.<mexext>, called exactly like amac (same inputs,
%   outputs, nargout behaviour, errors and warnings). Calls between the
%   files and to their local functions stay inside the C code.
%
%   Options (name/value):
%     'Out'      folder of the MEX files (default: the folder of the first
%                file); the generated C goes to its subfolder ipc_kaynak
%     'Suffix'   appended to the MEX names (default '_c')
%     'Debug'    true: compile with -g instead of -O (default false)
%     'Verbose'  true: mex -v (default false)
%     'Ctrl'     false: build without the Control layer (models then give
%                the error ctrl:noglue; saves converting and compiling it
%                the first time). Default true.
%
%   R.mex      full paths of the MEX files
%   R.entries  converted function names (one MEX file each)
%   R.calls    MATLAB functions the code calls (from the C library)
%   R.missing  functions the C library does not have (an error if a call
%              to one of them runs)
%   R.rng      true when the code uses random numbers: the MEX files then
%              continue MATLAB's global random stream (rng)
%   R.ctrl     true when the code calls Control functions
%
%   Control models (ss, tf, zpk, frd, genss, uss, tunableGain,
%   AnalysisPoint, ultidyn, realp) are inputs and outputs of the MEX files
%   as in MATLAB; matlab/faz1 (ipc_obj) must be on the path when they are
%   called with or return models.
%
%   The mrt library, the ctrl library (ctrl/src) and the Control layer
%   converted to C (matlab/ctrl by ipc_ctrlglue, build_mex/glue) are
%   compiled once into build_mex/<lib>_<mexext> (again only when their
%   sources change; the Control layer takes a few minutes the first
%   time). Requirements: a selected C compiler (mex -setup C; Visual C++
%   2017 on Windows), MATLAB R2019b or newer.
%
%   See also ipc_c.

opts = struct('Out', '', 'Suffix', '_c', 'Debug', false, 'Verbose', false, 'Ctrl', true);
for i = 1:2:numel(varargin)
    k = find(strcmpi(varargin{i}, fieldnames(opts)), 1);
    if isempty(k)
        error('ipc:build:option', 'Unknown option: %s', varargin{i});
    end
    f = fieldnames(opts);
    opts.(f{k}) = varargin{i + 1};
end
if ischar(files)
    files = {files};
end
for i = 1:numel(files)
    p = which(files{i});
    if isempty(p) && exist(files{i}, 'file')
        p = files{i};
    end
    if isempty(p)
        error('ipc:build:file', 'File not found: %s', files{i});
    end
    files{i} = p;
end
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
if isempty(opts.Out)
    opts.Out = fileparts(files{1});
end
gendir = fullfile(opts.Out, 'ipc_kaynak');
if ~exist(gendir, 'dir')
    mkdir(gendir);
end

cc = mex.getCompilerConfigurations('C', 'Selected');
if isempty(cc)
    error('ipc:build:nocompiler', ...
        'No C compiler is selected. Run "mex -setup C" and choose Visual C++ 2017.');
end
if opts.Debug
    opt = {'-g'};
    tag = 'debug';
else
    opt = {'-O'};
    tag = 'opt';
end
if ispc
    objext = '.obj';
else
    objext = '.o';
end
inc = {['-I' fullfile(root, 'mrt', 'include')], ['-I' fullfile(root, 'mrt', 'src')], ...
    ['-I' fullfile(root, 'ctrl', 'include')]};
api = {'-R2018a'};
if opts.Verbose
    api{end + 1} = '-v';
end

% ---- convert
[~, first] = fileparts(files{1});
genc = fullfile(gendir, ['ipc_' first '.c']);
C = ipc_c(files, 'Out', genc);
rngfuns = {'rand', 'randn', 'randi', 'randperm', 'rng'};
ctrlfuns = ctrl_functions(fullfile(root, 'mrt', 'src', 'mrt_ctrlfns.h'));
R = struct('mex', {{}}, 'entries', {C.entries}, 'calls', {C.calls}, 'missing', {C.missing}, ...
    'rng', any(ismember(rngfuns, C.calls)), 'ctrl', any(ismember(ctrlfuns, C.calls)));

% ---- mrt objects (compiled when missing or older than a source/header;
% mrt_ctrlmex.c includes the ctrl gateway mex/ctrl/ctrl_mex.c)
bdir = fullfile(root, 'build_mex');
src = dir(fullfile(root, 'mrt', 'src', '*.c'));
hdr = [dir(fullfile(root, 'mrt', 'src', '*.h')); dir(fullfile(root, 'mrt', 'include', 'mrt', '*.h')); ...
    dir(fullfile(root, 'ctrl', 'include', 'ctrl', '*.h')); dir(fullfile(root, 'mex', 'ctrl', 'ctrl_mex.c'))];
objs = compile_set(src, max([hdr.datenum]), fullfile(bdir, ['mrt_' mexext], tag), 'mrt', ...
    [api, opt, inc], objext, cc);

% ---- ctrl library
src = dir(fullfile(root, 'ctrl', 'src', '*.c'));
hdr = [dir(fullfile(root, 'ctrl', 'include', 'ctrl', '*.h')); dir(fullfile(root, 'ctrl', 'src', '*.h'))];
objs = [objs, compile_set(src, max([hdr.datenum]), fullfile(bdir, ['ctrl_' mexext], tag), 'ctrl', ...
    [api, opt, inc], objext, cc)];

% ---- Control layer converted to C (generated again when matlab/ctrl, the
% converter or the builtin lists change), or its stub
if opts.Ctrl
    gdir = fullfile(bdir, 'glue');
    if ~exist(gdir, 'dir')
        mkdir(gdir);
    end
    glue = fullfile(gdir, 'mrt_ctrlglue.c');
    conv = {'ipc_c.m', 'ipc_ctrlglue.m', 'ipc_kelime.m', 'ipc_lex.m', 'ipc_lex_vars.m', ...
        'ipc_parse.m', 'ipc_scope.m', 'ipc_unparse.m'};
    deps = [dir(fullfile(root, 'matlab', 'ctrl', '*.m')); dir(fullfile(root, 'matlab', 'ctrl', 'mrt', '*.m')); ...
        dir(fullfile(root, 'mrt', 'src', 'mrt_builtins.h')); dir(fullfile(root, 'mrt', 'src', 'mrt_ctrlfns.h'))];
    for i = 1:numel(conv)
        deps = [deps; dir(fullfile(here, conv{i}))]; %#ok<AGROW>
    end
    g = dir(glue);
    if isempty(g) || g.datenum < max([deps.datenum])
        fprintf('ipc_build: converting the Control layer (matlab/ctrl) to C\n');
        ipc_ctrlglue(glue);
    end
    gsrc = dir(glue);
else
    gsrc = dir(fullfile(root, 'mrt', 'glue', 'mrt_ctrlglue_stub.c'));
end
hdr = [dir(fullfile(root, 'mrt', 'src', '*.h')); dir(fullfile(root, 'mrt', 'include', 'mrt', '*.h'))];
objs = [objs, compile_set(gsrc, max([hdr.datenum]), fullfile(bdir, ['glue_' mexext], tag), ...
    'Control layer', [api, opt, inc], objext, cc)];

% ---- generated module
fprintf('ipc_build: compiling the converted code\n');
mex('-c', api{:}, opt{:}, inc{:}, genc, '-outdir', gendir);
genobj = fullfile(gendir, ['ipc_' first objext]);

% ---- one MEX file per main function
gate = fullfile(root, 'mex', 'ipc', 'ipc_mex.c');
defs = {};
if R.rng
    defs{end + 1} = '-DIPC_RNG';
end
if R.ctrl
    defs{end + 1} = '-DIPC_CTRL';
end
for i = 1:numel(C.entries)
    name = [C.entries{i} opts.Suffix];
    clear(name);   % Windows keeps a loaded MEX file locked
    mex(api{:}, opt{:}, inc{:}, ['-DIPC_ENTRY=ipc_' C.entries{i}], defs{:}, gate, genobj, objs{:}, ...
        '-lmwlapack', '-lmwblas', '-outdir', opts.Out, '-output', name);
    R.mex{end + 1} = fullfile(opts.Out, [name '.' mexext]);
    fprintf('ipc_build: %s\n', R.mex{end});
end
if ~isempty(R.missing)
    fprintf('ipc_build: not in the C library (an error if called): %s\n', strjoin(R.missing, ', '));
end
end

function objs = compile_set(src, hnew, objdir, label, flags, objext, cc)
% object files of the sources src in objdir; those missing or older than
% their source or hnew (newest header) are compiled
if ~exist(objdir, 'dir')
    mkdir(objdir);
end
todo = {};
objs = cell(1, numel(src));
for i = 1:numel(src)
    [~, b] = fileparts(src(i).name);
    objs{i} = fullfile(objdir, [b objext]);
    o = dir(objs{i});
    if isempty(o) || o.datenum < max(src(i).datenum, hnew)
        todo{end + 1} = fullfile(src(i).folder, src(i).name); %#ok<AGROW>
    end
end
if ~isempty(todo)
    fprintf('ipc_build: compiling %d %s source(s) (%s)\n', numel(todo), label, cc.Name);
    mex('-c', flags{:}, todo{:}, '-outdir', objdir);
end
end

function names = ctrl_functions(hfile)
% the Control functions of the C library (MRT_CTRLFN(name) in mrt_ctrlfns.h)
% that mrt has no numeric builtin of (bandwidth(A) is the matrix function)
txt = fileread(hfile);
names = regexp(txt, 'MRT_CTRLFN\((\w+)\)', 'tokens');
names = cellfun(@(t) t{1}, names, 'UniformOutput', false);
bi = regexp(fileread(fullfile(fileparts(hfile), 'mrt_builtins.h')), 'MRT_BUILTIN\((\w+),', 'tokens');
names = setdiff(names, cellfun(@(t) t{1}, bi, 'UniformOutput', false));
end
