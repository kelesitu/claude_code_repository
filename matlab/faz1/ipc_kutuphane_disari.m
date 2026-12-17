function ipc_kutuphane_disari()
%IPC_KUTUPHANE_DISARI Keep the converter's library folder off the MATLAB path.
%   matlab/faz1/kutuphane holds .m sources that ipc_c reads by file path
%   and converts to C; it never needs to be on the MATLAB path. Many of
%   its files carry the names of MATLAB functions (acot, filter, fzero,
%   ode45, odeset, ...). On the path, or as the current folder, they
%   replace MATLAB's own functions, so MATLAB timings, MATLAB reference
%   values and Coder builds would come from these files instead.
%
%   This removes the folder from the path with a warning, and stops with
%   an error when it is the current folder. The test and reference scripts
%   call it before any MATLAB run.

kut = fullfile(fileparts(mfilename('fullpath')), 'kutuphane');
if ispc
    ayni = @strcmpi;
else
    ayni = @strcmp;
end
if ayni(pwd, kut)
    error('ipc:kutuphaneKlasor', ...
        ['The current folder is matlab/faz1/kutuphane. Its files shadow ' ...
         'MATLAB functions; change to another folder first.']);
end
if any(ayni(strsplit(path, pathsep), kut))
    rmpath(kut);
    warning('ipc:kutuphaneYol', ...
        ['matlab/faz1/kutuphane was on the MATLAB path and has been removed: ' ...
         'its files shadow MATLAB functions. ipc_c reads them without the path.']);
end
