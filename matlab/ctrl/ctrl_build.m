function mexfile = ctrl_build(varargin)
%CTRL_BUILD  Build ctrl_mex, the MEX gateway to the ctrl C library.
%
%   ctrl_build()          optimized build
%   ctrl_build('debug')   build with debug information (-g)
%
%   Compiles mex/ctrl/ctrl_mex.c and every ctrl/src/*.c with the -R2018a
%   API and MATLAB's own LAPACK/BLAS (-lmwlapack -lmwblas, 64-bit
%   integers). The MEX file is written next to this script (matlab/ctrl).
%
%   Requirements: a selected C compiler (mex -setup C). Target setup is
%   Microsoft Visual C++ 2017 with MATLAB R2019b or newer.

debug = any(strcmpi(varargin, 'debug'));
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
srcdir = fullfile(root, 'ctrl', 'src');
d = dir(fullfile(srcdir, '*.c'));
if isempty(d)
    error('ctrl:build', 'No C sources found in %s', srcdir);
end
src = [{fullfile(root, 'mex', 'ctrl', 'ctrl_mex.c')}, ...
    cellfun(@(n) fullfile(srcdir, n), {d.name}, 'UniformOutput', false)];
inc = ['-I' fullfile(root, 'ctrl', 'include')];

cc = mex.getCompilerConfigurations('C', 'Selected');
if isempty(cc)
    error('ctrl:build:nocompiler', ...
        'No C compiler is selected. Run "mex -setup C" and choose Visual C++ 2017.');
end
if debug
    opt = {'-g'};
else
    opt = {'-O'};
end

clear('ctrl_mex');   % unload an older build (Windows keeps loaded MEX files locked)
fprintf('ctrl_build: compiler %s (%s), %d C files\n', cc.Name, cc.Version, numel(src));
mex('-R2018a', opt{:}, inc, src{:}, '-lmwlapack', '-lmwblas', ...
    '-outdir', here, '-output', 'ctrl_mex');
mexfile = fullfile(here, ['ctrl_mex.' mexext]);
fprintf('ctrl_build: built %s\n', mexfile);
end
