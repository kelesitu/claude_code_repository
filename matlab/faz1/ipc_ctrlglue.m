function R = ipc_ctrlglue(out)
%IPC_CTRLGLUE  Convert the Control layer (matlab/ctrl) to C for the mrt
%   runtime: the "Control glue" module mrt_ctrlglue.c.
%
%   R = ipc_ctrlglue(out) converts matlab/ctrl/*.m, with the C-only
%   variants of matlab/ctrl/mrt/*.m in place of the files of the same
%   name, and writes the C text to out (default: the module is only
%   returned). R is the result of ipc_c.
%
%   Models are mrt objects in C (class name, ctrl_mex data, other
%   properties); the runtime calls mrtc_ctrl_method for every builtin
%   called with a model argument and for the Control functions of
%   mrt_ctrlfns.h, mrtc_ctrl_oget / mrtc_ctrl_oset for x.prop and
%   x.prop = v. The module is generated when mrt is built (CMake with
%   Octave, ipc_build with MATLAB); it is not kept in the repository.

if nargin < 1
    out = '';
end
here = fileparts(mfilename('fullpath'));
cdir = fullfile(here, '..', 'ctrl');
mdir = fullfile(cdir, 'mrt');
own = dir(fullfile(mdir, '*.m'));
own = sort({own.name});
orig = dir(fullfile(cdir, '*.m'));
orig = sort({orig.name});
orig = orig(~ismember(orig, [own, {'ctrl_build.m'}]));
files = [fullfile(cdir, orig), fullfile(mdir, own)];
R = ipc_c(files, 'Out', out, 'Prefix', 'mrtc_');
end
