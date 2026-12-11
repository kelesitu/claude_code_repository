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
%
%   R.mex      full paths of the MEX files
%   R.entries  converted function names (one MEX file each)
%   R.calls    MATLAB functions the code calls (from the C library)
%   R.missing  functions the C library does not have (an error if a call
%              to one of them runs)
%   R.rng      true when the code uses random numbers: the MEX files then
%              continue MATLAB's global random stream (rng)
%
%   The mrt library is compiled once into build_mex/mrt_<mexext> (again
%   only when its sources change). Requirements: a selected C compiler
%   (mex -setup C; Visual C++ 2017 on Windows), MATLAB R2019b or newer.
%
%   See also ipc_c.

opts = struct('Out', '', 'Suffix', '_c', 'Debug', false, 'Verbose', false);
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
inc = {['-I' fullfile(root, 'mrt', 'include')], ['-I' fullfile(root, 'mrt', 'src')]};
api = {'-R2018a'};
if opts.Verbose
    api{end + 1} = '-v';
end

% ---- convert
[~, first] = fileparts(files{1});
genc = fullfile(gendir, ['ipc_' first '.c']);
C = ipc_c(files, 'Out', genc);
rngfuns = {'rand', 'randn', 'randi', 'randperm', 'rng'};
R = struct('mex', {{}}, 'entries', {C.entries}, 'calls', {C.calls}, 'missing', {C.missing}, ...
    'rng', any(ismember(rngfuns, C.calls)));

% ---- mrt objects (compiled when missing or older than a source/header)
objdir = fullfile(root, 'build_mex', ['mrt_' mexext], tag);
if ~exist(objdir, 'dir')
    mkdir(objdir);
end
src = dir(fullfile(root, 'mrt', 'src', '*.c'));
hdr = [dir(fullfile(root, 'mrt', 'src', '*.h')); dir(fullfile(root, 'mrt', 'include', 'mrt', '*.h'))];
hnew = max([hdr.datenum]);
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
    fprintf('ipc_build: compiling %d mrt sources (%s)\n', numel(todo), cc.Name);
    mex('-c', api{:}, opt{:}, inc{:}, todo{:}, '-outdir', objdir);
end

% ---- generated module
fprintf('ipc_build: compiling the converted code\n');
mex('-c', api{:}, opt{:}, inc{:}, genc, '-outdir', gendir);
genobj = fullfile(gendir, ['ipc_' first objext]);

% ---- one MEX file per main function
gate = fullfile(root, 'mex', 'ipc', 'ipc_mex.c');
defs = {};
if R.rng
    defs = {'-DIPC_RNG'};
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
