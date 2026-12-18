function cases = ip_ref_cases_temel4()
%IP_REF_CASES_TEMEL4  Faz1 (Asama 0): which functions MATLAB builds in and
%   which are .m files, the error identifiers of calls with too many
%   inputs or outputs, and matrix products of real and complex operands
%   with Inf, NaN and signed zeros.
%
%   'var'  exist() of every function name in the C library's own tables
%          (mrt/src/mrt_builtins.h and mrt/src/mrt_ctrlfns.h): 5 built in,
%          2 a file. With 'arg' this tells which error identifier the C
%          library must give for each function.
%   'arg'  calls with one output or input too many: directly, through a
%          handle and through an anonymous function, on built-in and .m
%          functions (MATLAB:maxlhs / MATLAB:TooManyOutputs, ...).
%   'carp' real row/matrix times complex vector/matrix and the reverse,
%          with Inf, NaN and signed zeros in one part (zgemm on the real
%          side made complex, or the two parts separately).
%
%   Only function names of MATLAB and fixed values are used.
L = {};
L = ip_ref_section(L, 'temel4/var', @() sec_var());
L = ip_ref_section(L, 'temel4/arg', @() sec_arg());
L = ip_ref_section(L, 'temel4/carp', @() sec_carp());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = ev(L, id, fn, args, nout)
if nargin < 5
    nout = 1;
end
L{end + 1} = ip_ref_eval(['temel4/' id], fn, args, nout);
end

% ------------------------------------------------------------------------
function names = table_names()
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
names = {};
src = {fullfile(root, 'mrt', 'src', 'mrt_builtins.h'), '^MRT_BUILTIN\((\w+)\s*,'; ...
    fullfile(root, 'mrt', 'src', 'mrt_ctrlfns.h'), '^MRT_CTRLFN\((\w+)\)'};
for i = 1:size(src, 1)
    if ~exist(src{i, 1}, 'file')
        continue;
    end
    t = fileread(src{i, 1});
    m = regexp(t, src{i, 2}, 'tokens', 'lineanchors');
    for k = 1:numel(m)
        names{end + 1} = m{k}{1}; %#ok<AGROW>
    end
end
names = unique(names);
end

% ------------------------------------------------------------------------
function L = sec_var()
L = {};
n = table_names();
for k = 1:numel(n)
    L = ev(L, ['exist/' n{k}], 'exist', {n{k}});
end
end

% ------------------------------------------------------------------------
function L = sec_arg()
L = {};
% name, arguments of a valid call, outputs it has at most
f = {'sin', {1}, 1; 'abs', {-1}, 1; 'sum', {[1 2]}, 1; 'max', {[1 2]}, 2; ...
    'zeros', {2}, 1; 'numel', {[1 2]}, 1; 'strcmp', {'a', 'a'}, 1; ...
    'sqrt', {4}, 1; 'mod', {5, 3}, 1; 'find', {[0 1]}, 3; ...
    'deg2rad', {1}, 1; 'nthroot', {8, 3}, 1; 'fliplr', {[1 2]}, 1; ...
    'trapz', {[1 2]}, 1; 'mean', {[1 2]}, 1; 'num2str', {1}, 1; ...
    'polyfit', {[1 2 3], [1 2 3], 1}, 2; 'linspace', {0, 1, 3}, 1; ...
    'optimset', {'TolX', 1e-6}, 1; 'interp1', {[1 2], [3 4], 1.5}, 1; ...
    'isrow', {[1 2]}, 1; 'flip', {[1 2]}, 1};
for i = 1:size(f, 1)
    nm = f{i, 1};
    a = f{i, 2};
    no = f{i, 3};
    L = ev(L, ['nout/' nm], nm, a, no + 1);
    L = ev(L, ['nout_h/' nm], 'feval', [{str2func(nm)}, a], no + 1);
    L = ev(L, ['nout_anon/' nm], 'feval', [{anon(nm, numel(a))}, a], no + 1);
end
% one input too many (functions with a fixed number of inputs)
g = {'sin', {1, 2}; 'abs', {1, 2}; 'sqrt', {1, 2}; 'mod', {1, 2, 3}; ...
    'numel', {1, 2, 3}; 'isrow', {1, 2}; 'deg2rad', {1, 2}; ...
    'nthroot', {1, 2, 3}; 'fliplr', {1, 2}; 'trapz', {1, 2, 3, 4}; ...
    'num2str', {1, 2, 3}; 'polyfit', {1, 2, 3, 4}; 'linspace', {1, 2, 3, 4}; ...
    'flip', {1, 2, 3}; 'strcmp', {'a', 'a', 'a'}};
for i = 1:size(g, 1)
    nm = g{i, 1};
    L = ev(L, ['nin/' nm], nm, g{i, 2});
    L = ev(L, ['nin_h/' nm], 'feval', [{str2func(nm)}, g{i, 2}]);
end
% anonymous functions themselves
L = ev(L, 'anon/nout_expr', 'feval', {@(x) x + 1, 1}, 2);
L = ev(L, 'anon/nin', 'feval', {@(x) x + 1, 1, 2});
L = ev(L, 'anon/nin0', 'feval', {@() 1, 1});
L = ev(L, 'anon/nout_deal', 'feval', {@(x) deal(x, x), 1}, 3);
end

function h = anon(nm, nin)
switch nin
    case 1
        h = eval(['@(a) ' nm '(a)']);
    case 2
        h = eval(['@(a, b) ' nm '(a, b)']);
    otherwise
        h = eval(['@(a, b, c) ' nm '(a, b, c)']);
end
end

% ------------------------------------------------------------------------
function L = sec_carp()
L = {};
% complex values with Inf, NaN and signed zeros in one part
z = [complex(NaN, 1); complex(Inf, -1); complex(0, Inf); complex(-Inf, 0); ...
    complex(1, -0); complex(-2, 0); complex(0, -0); complex(3, NaN)];
y = [complex(2, -0); complex(-1, 0); complex(-0, 3); complex(4, -5)];   % finite, signed zeros
r = [1 -2 3 0.5 -0 2 1 -1];       % real row, same length as z
q = [2 -1 0 3];                   % real row, same length as y
R2 = [r; -r];
Z2 = [z, flipud(z), z * 0 + complex(1, 2)];
Y2 = [y, flipud(y)];
Q2 = [q; 1 0 -1 2];
C = {'rz', r, z; 'rZ', r, Z2; 'Rz', R2, z; 'RZ', R2, Z2; ...
    'zr', z.', r.'; 'Zr', Z2.', r.'; 'zR', z.', R2.'; 'ZR', Z2.', R2.'; ...
    'qy', q, y; 'qY', q, Y2; 'Qy', Q2, y; 'QY', Q2, Y2; ...
    'yq', y.', q.'; 'Yq', Y2.', q.'; 'YQ', Y2.', Q2.'; ...
    'zz', z.', z; 'Zz', Z2.', z; 'zZ', z.', Z2};
for i = 1:size(C, 1)
    L = ev(L, ['mtimes/' C{i, 1}], 'mtimes', C(i, 2:3));
end
% scalar times matrix and the dot product
L = ev(L, 'mtimes/sz', 'mtimes', {-0, z});
L = ev(L, 'mtimes/zs', 'mtimes', {z, 2});
L = ev(L, 'dot/rz', 'dot', {r.', z});
L = ev(L, 'trapz/vek', 'trapz', {[0 1 3 4 7 8 10 11], z});
L = ev(L, 'trapz/mat', 'trapz', {[0 1 3 4 7 8 10 11], Z2});
L = ev(L, 'trapz/sat', 'trapz', {[0 1 3 4 7 8 10 11], z.'});
end
