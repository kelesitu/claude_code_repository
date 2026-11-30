function mexfile = ip_n0_build()
%IP_N0_BUILD  Faz0 Nesne / N0: build the toolchain test MEX.
%
%   mexfile = ip_n0_build()
%
%   Builds mex/n0/n0_toolchain_mex.c with the -R2018a API, OpenMP and
%   MATLAB's own LAPACK/BLAS (-lmwlapack -lmwblas). The MEX file is
%   written next to this script (matlab/n0).
%
%   Requirements: a selected C compiler (mex -setup C). Target setup is
%   Microsoft Visual C++ 2017 with MATLAB R2019b or newer.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
src  = fullfile(root, 'mex', 'n0', 'n0_toolchain_mex.c');
inc  = ['-I' fullfile(root, 'ctrl', 'include')];

cc = mex.getCompilerConfigurations('C', 'Selected');
if isempty(cc)
    error('ip:n0:nocompiler', ...
        'No C compiler is selected. Run "mex -setup C" and choose Visual C++ 2017.');
end

if ispc && strncmpi(cc.ShortName, 'MSVC', 4)
    flags = {'COMPFLAGS=$COMPFLAGS /openmp'};
else
    flags = {'CFLAGS=$CFLAGS -fopenmp', 'LDFLAGS=$LDFLAGS -fopenmp'};
end

fprintf('N0: compiler: %s (%s)\n', cc.Name, cc.Version);
mex('-R2018a', flags{:}, inc, src, '-lmwlapack', '-lmwblas', '-outdir', here);
mexfile = fullfile(here, ['n0_toolchain_mex.' mexext]);
fprintf('N0: built %s\n', mexfile);
end
