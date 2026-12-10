function cases = ip_ref_cases_temel()
%IP_REF_CASES_TEMEL  Faz1: MATLAB core functions and value semantics
%   (docs/faz1_temel_liste.md). Every form in the list is run on empty,
%   scalar, row/column, matrix, 3-D, NaN/Inf/-0, complex (also complex with
%   zero imaginary part), logical and char inputs. Indexing, assignment,
%   deletion and concatenation are measured through subsref/subsasgn/
%   horzcat/vertcat. Warnings are recorded (warnid) as well as errors.
%
%   Only fixed values and random matrices from a fixed seed are used.
rng(4101, 'twister');
L = {};
L = ip_ref_section(L, 'temel/olustur', @() sec_olustur());
L = ip_ref_section(L, 'temel/birli', @() sec_birli());
L = ip_ref_section(L, 'temel/ikili', @() sec_ikili());
L = ip_ref_section(L, 'temel/indis', @() sec_indis());
L = ip_ref_section(L, 'temel/birlestir', @() sec_birlestir());
L = ip_ref_section(L, 'temel/duzen', @() sec_duzen());
L = ip_ref_section(L, 'temel/indirge', @() sec_indirge());
L = ip_ref_section(L, 'temel/sirala', @() sec_sirala());
L = ip_ref_section(L, 'temel/lineer', @() sec_lineer());
L = ip_ref_section(L, 'temel/polinom', @() sec_polinom());
L = ip_ref_section(L, 'temel/tur', @() sec_tur());
L = ip_ref_section(L, 'temel/metin', @() sec_metin());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = ev(L, id, fn, args, nout)
if nargin < 5
    nout = 1;
end
L{end + 1} = ip_ref_eval(['temel/' id], fn, args, nout);
end

function [ad, v] = girdiler()
% the standard input set
s = rng;
rng(4102, 'twister');
m = round(randn(3, 4) * 1e4) / 1e4;
nd = round(randn(2, 3, 2) * 1e4) / 1e4;
cm = complex(round(randn(3, 4) * 1e3) / 1e3, round(randn(3, 4) * 1e3) / 1e3);
rng(s);
ad = {'e00', 'e10', 'e03', 's', 'sn', 'z', 'nz', 'row', 'col', 'mat', 'nd', ...
    'spec', 'c', 'cm', 'cz', 'cspec', 'lg', 'ch'};
v = {zeros(0, 0), zeros(1, 0), zeros(0, 3), 2.5, -1.7, 0, -0, ...
    [-2.5 -1 -0.5 0 0.5 1 1.5 2.5], [0.3; -1.2; 2.7], m, nd, ...
    [NaN Inf -Inf 0 -0 1e-310 1e308 -1e308 pi], 1 - 2i, cm, complex([1 -2 3], 0), ...
    [complex(NaN, 1), complex(Inf, -1), complex(0, Inf), complex(NaN, 0), complex(-0, -0)], ...
    [true false true], 'aZ'};
end

% ------------------------------------------------------------------------
function L = sec_olustur()
L = {};
for f = {'zeros', 'ones', 'NaN', 'Inf', 'true', 'false'}
    fn = f{1};
    A = {{}, {2}, {2, 3}, {[2 3]}, {2, 3, 2}, {-1, 3}, {0}, {1, 0}, {2, 'like', 1i}, ...
        {2, 1, 'like', true}, {2.5}};
    for k = 1:numel(A)
        L = ev(L, sprintf('olustur/%s/%d', fn, k), fn, A{k});
    end
end
A = {{}, {2}, {2, 3}, {[2 3]}, {3, 2}, {0}, {2, 'like', 1i}};
for k = 1:numel(A)
    L = ev(L, sprintf('olustur/eye/%d', k), 'eye', A{k});
end
A = {{}, {1}, {1e10}, {[1 1e-300 0 Inf NaN -2]}, {'double'}};
for k = 1:numel(A)
    L = ev(L, sprintf('olustur/eps/%d', k), 'eps', A{k});
end
for f = {'pi', 'realmax', 'realmin'}
    L = ev(L, ['olustur/' f{1}], f{1}, {});
end
A = {{0, 1, 5}, {0, 1, 1}, {0, 1, 0}, {1, 0, 3}, {0, 1}, {-0, 1, 2}, {1i, 2, 3}, ...
    {0, 1, 2.7}, {2, 2, 3}, {-1, 1, 7}, {0, 1e-17, 3}};
for k = 1:numel(A)
    L = ev(L, sprintf('olustur/linspace/%d', k), 'linspace', A{k});
end
A = {{0, 2, 3}, {0, pi, 4}, {1, 0, 3}, {0, 1}, {-2, 3, 6}, {1, 1, 1}, {0, 2, 0}};
for k = 1:numel(A)
    L = ev(L, sprintf('olustur/logspace/%d', k), 'logspace', A{k});
end
A = {{1, 5}, {1, 0.1, 1.5}, {0, 0.1, 1}, {5, 1}, {5, -1, 1}, {1, 0}, {1.5, 4}, ...
    {0, 1/3, 1}, {-1, 0.2, 1}, {0, 0, 1}, {1, -0.5, -1}, {0.1, 0.1, 0.5}, {1, Inf}, ...
    {1, NaN}, {true, 3}, {'a', 'd'}, {1e15, 1e15 + 3}};
for k = 1:numel(A)
    L = ev(L, sprintf('olustur/colon/%d', k), 'colon', A{k});
end
end

% ------------------------------------------------------------------------
function L = sec_birli()
L = {};
[ad, v] = girdiler();
U = {'abs', 'sign', 'sqrt', 'realsqrt', 'exp', 'expm1', 'log', 'log1p', 'log2', ...
    'log10', 'reallog', 'pow2', 'nextpow2', 'sin', 'cos', 'tan', 'sec', 'csc', 'cot', ...
    'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh', ...
    'sind', 'cosd', 'tand', 'asind', 'acosd', 'atand', 'deg2rad', 'rad2deg', ...
    'real', 'imag', 'conj', 'angle', 'isreal', 'round', 'fix', 'floor', 'ceil', ...
    'isnan', 'isinf', 'isfinite', 'gamma', 'uminus', 'uplus', 'not', ...
    'transpose', 'ctranspose', 'isempty', 'numel', 'length', 'ndims', 'size', ...
    'isscalar', 'isvector', 'isrow', 'iscolumn', 'ismatrix', 'double', 'logical', ...
    'char', 'class', 'isnumeric', 'islogical', 'ischar', 'isfloat', 'nnz', ...
    'fliplr', 'flipud', 'squeeze', 'cumsum', 'sum', 'max', 'min', 'any', 'all', ...
    'find', 'sort', 'mean', 'prod', 'diff', 'unwrap', 'norm', 'flip', 'nonzeros'};
for i = 1:numel(U)
    for k = 1:numel(ad)
        L = ev(L, sprintf('birli/%s/%s', U{i}, ad{k}), U{i}, v(k)); %#ok<AGROW>
    end
end
% special values for selected functions
x = [-0.5 0.5 1.5 2.5 -2.5 -1.5 0.49999999999999994 4503599627370495.5 -0];
for f = {'round', 'fix', 'floor', 'ceil'}
    L = ev(L, ['birli/' f{1} '/yarim'], f{1}, {x});
    L = ev(L, ['birli/' f{1} '/kyarim'], f{1}, {complex(x, fliplr(x))});
end
xd = [0 30 45 60 90 180 270 360 -90 540 1e6 Inf NaN];
for f = {'sind', 'cosd', 'tand'}
    L = ev(L, ['birli/' f{1} '/tam'], f{1}, {xd});
end
L = ev(L, 'birli/asind/tam', 'asind', {[0 0.5 1 -1 2]});
L = ev(L, 'birli/acosd/tam', 'acosd', {[0 0.5 1 -1 2]});
L = ev(L, 'birli/atand/tam', 'atand', {[0 1 -1 Inf]});
L = ev(L, 'birli/log2/2cikis', 'log2', {[1 0.75 1024 0 -3 Inf NaN 1e-310]}, 2);
L = ev(L, 'birli/log2/2cikis_mat', 'log2', {[1 2; 3 4]}, 2);
L = ev(L, 'birli/nextpow2/ozel', 'nextpow2', {[0 1 2 3 1024 1025 0.3 -5 Inf]});
L = ev(L, 'birli/pow2/ozel', 'pow2', {[0 1 -1 1023 1024 -1074]});
L = ev(L, 'birli/pow2/iki', 'pow2', {[1 3 0.5], [2 -1 10]});
L = ev(L, 'birli/factorial/tam', 'factorial', {[0 1 5 10 20 170 171]});
L = ev(L, 'birli/factorial/negatif', 'factorial', {-1});
L = ev(L, 'birli/factorial/kesir', 'factorial', {2.5});
L = ev(L, 'birli/gamma/ozel', 'gamma', {[0 -0 -1 -2.5 0.5 1 171 172 Inf -Inf NaN]});
L = ev(L, 'birli/expm1/kucuk', 'expm1', {[1e-10 -1e-10 1e-300 1 -40]});
L = ev(L, 'birli/log1p/kucuk', 'log1p', {[1e-10 -1e-10 -1 -2 1e-300]});
L = ev(L, 'birli/sign/kmpl', 'sign', {[3 + 4i, 0, -2i, complex(-0, 0)]});
L = ev(L, 'birli/angle/eksenler', 'angle', {[1 -1 1i -1i complex(-1, -0) complex(-0, 0) complex(-0, -0)]});
L = ev(L, 'birli/sqrt/negsifir', 'sqrt', {[-0 complex(-4, 0) complex(-4, -0)]});
L = ev(L, 'birli/size/2cikis', 'size', {ones(2, 3, 4)}, 2);
L = ev(L, 'birli/size/3cikis', 'size', {ones(2, 3)}, 3);
L = ev(L, 'birli/size/4cikis', 'size', {ones(2, 3, 4)}, 4);
L = ev(L, 'birli/size/boyut3', 'size', {ones(2, 3, 4), 3});
L = ev(L, 'birli/size/boyut5', 'size', {ones(2, 3, 4), 5});
L = ev(L, 'birli/size/vektor', 'size', {ones(2, 3, 4), [1 3]});
L = ev(L, 'birli/size/vektor2', 'size', {ones(2, 3, 4), [3 1 5]});
L = ev(L, 'birli/size/2cikis_e03', 'size', {zeros(0, 3)}, 2);
L = ev(L, 'birli/ndims/sondaki1', 'ndims', {ones(2, 3, 1)});
end

% ------------------------------------------------------------------------
function L = sec_ikili()
L = {};
s = rng;
rng(4103, 'twister');
m = round(randn(3, 4) * 1e4) / 1e4;
m2 = round(randn(3, 4) * 1e4) / 1e4;
cm = complex(round(randn(3, 4) * 1e3) / 1e3, round(randn(3, 4) * 1e3) / 1e3);
cm2 = complex(round(randn(3, 4) * 1e3) / 1e3, round(randn(3, 4) * 1e3) / 1e3);
nd = round(randn(2, 3, 2) * 1e4) / 1e4;
rng(s);
spec = [NaN Inf -Inf 0 -0 1 -1 1e-310 1e308 Inf 0];
spec2 = [1 Inf Inf -0 0 NaN 0 -1e-310 1e308 -Inf -Inf];
P = {
    's_s', 2.5, -0.75
    's_mat', 2.5, m
    'mat_s', m, -0.75
    'row_col', [-2 -0.5 0 3], [1; -1.5; 0]
    'mat_mat', m, m2
    'mat_row', m, [-2 -0.5 0 3]
    'mat_col', m, [1; -1.5; 0]
    'mat_row3', m, [1 2 3]
    'e03_row', zeros(0, 3), [1 2 3]
    'e00_s', [], 2
    'e10_e01', zeros(1, 0), zeros(0, 1)
    'nd_row', nd, [1 -2 3]
    'nd_col3', nd, reshape([1 -1], 1, 1, 2)
    'c_mat', 1 - 2i, m
    'cm_cm', cm, cm2
    'cz_s', complex([1 -2 3], 0), 2
    'spec', spec, spec2
    'lg_lg', [true false true false], [true true false false]
    'lg_s', [true false], 2
    'ch_s', 'ab', 2
    'ch_ch', 'ab', 'ba'
    'neg_frac', [-8 -2 -0.5 0 2 -0 0], [1/3 0.5 2 -1 -0.5 -1 0]
    'tamsayi', [-7 7 -7 7 5 5.5 -0 0 Inf 3], [3 3 -3 -3 0 -2 3 -3 3 Inf]
    };
F = {'plus', 'minus', 'times', 'rdivide', 'ldivide', 'power', 'atan2', 'hypot', ...
    'mod', 'rem', 'max', 'min', 'eq', 'ne', 'lt', 'le', 'gt', 'ge', 'and', 'or', ...
    'xor', 'isequal', 'isequaln', 'complex'};
for i = 1:numel(F)
    for k = 1:size(P, 1)
        L = ev(L, sprintf('ikili/%s/%s', F{i}, P{k, 1}), F{i}, P(k, 2:3)); %#ok<AGROW>
    end
end
L = ev(L, 'ikili/nthroot/1', 'nthroot', {[-27 16 -8 0 2 -Inf], [3 4 3 5 2 3]});
L = ev(L, 'ikili/nthroot/cift', 'nthroot', {-16, 4});
L = ev(L, 'ikili/nthroot/kmpl', 'nthroot', {1i, 3});
L = ev(L, 'ikili/gcd/1', 'gcd', {[12 0 -12 7], [18 5 18 0]});
L = ev(L, 'ikili/lcm/1', 'lcm', {[4 6 7], [6 4 3]});
L = ev(L, 'ikili/gcd/kesir', 'gcd', {2.5, 5});
L = ev(L, 'ikili/round/basamak', 'round', {[pi -pi 1234.5678 0.5 -0.125], 2});
L = ev(L, 'ikili/round/negbasamak', 'round', {[1234.5678 -1250 1350], -2});
L = ev(L, 'ikili/round/anlamli', 'round', {[pi 1234.5678 -0.0012345], 3, 'significant'});
L = ev(L, 'ikili/round/ondalik', 'round', {[2.675 1.005], 2, 'decimals'});
L = ev(L, 'ikili/max/bos', 'max', {2, []});
L = ev(L, 'ikili/max/nan', 'max', {[NaN 1 NaN], [1 NaN NaN]});
L = ev(L, 'ikili/max/kmplesit', 'max', {[1i -1], [-1i 1]});
L = ev(L, 'ikili/power/kmpl', 'power', {[1i -1 2], [0.5 0.5 1i]});
L = ev(L, 'ikili/power/sifir', 'power', {[0 0 0 -0 Inf], [0 -1 -2 -1 0]});
L = ev(L, 'ikili/mod/kmpl', 'mod', {1i, 2});
L = ev(L, 'ikili/and/nan', 'and', {[1 NaN], [1 1]});
L = ev(L, 'ikili/atan2/kmpl', 'atan2', {1i, 1});
L = ev(L, 'ikili/cross/1', 'cross', {[1 2 3], [4 5 6]});
L = ev(L, 'ikili/cross/sutun', 'cross', {[1; 2; 3], [4; 5; 6]});
L = ev(L, 'ikili/cross/mat', 'cross', {[1 2; 3 4; 5 6], [6 5; 4 3; 2 1]});
L = ev(L, 'ikili/cross/boyut', 'cross', {[1 2 3; 4 5 6], [6 5 4; 3 2 1], 2});
L = ev(L, 'ikili/cross/yanlis', 'cross', {[1 2], [3 4]});
L = ev(L, 'ikili/dot/1', 'dot', {[1 2 3], [4 5 6]});
L = ev(L, 'ikili/dot/kmpl', 'dot', {[1i 2], [3 4i]});
L = ev(L, 'ikili/dot/mat', 'dot', {[1 2; 3 4], [5 6; 7 8]});
L = ev(L, 'ikili/dot/boyut', 'dot', {[1 2; 3 4], [5 6; 7 8], 2});
L = ev(L, 'ikili/dot/yonler', 'dot', {[1 2 3], [4; 5; 6]});
L = ev(L, 'ikili/hypot/ozel', 'hypot', {[Inf NaN 3e200 1e-320], [NaN Inf 4e200 1e-320]});
L = ev(L, 'ikili/complex/lg', 'complex', {true, 1});
L = ev(L, 'ikili/xor/3', 'xor', {[1 0 1], 0});
end

% ------------------------------------------------------------------------
function L = sec_indis()
L = {};
A = reshape(1:12, 3, 4) + 0.5;
r = 1:5;
cl = (1:4)';
nd = reshape(1:24, 2, 3, 4);
P = @(varargin) substruct('()', varargin);
R = {
    'A_2_3', A, {2, 3}
    'A_5', A, {5}
    'A_c_2', A, {':', 2}
    'A_2_c', A, {2, ':'}
    'A_c', A, {':'}
    'A_13_24', A, {[1 3], [2 4]}
    'A_lg_2', A, {logical([1 0 1]), 2}
    'A_mask', A, {A > 6}
    'A_mask_lg_uzun', A, {logical([1 zeros(1, 12)])}
    'A_mask_lg_uzun_true', A, {logical([1 zeros(1, 11) 1])}
    'A_sut12', A, {[1; 2]}
    'A_sat12', A, {[1 2]}
    'A_mat', A, {[1 2; 3 4]}
    'r_sut', r, {[1; 2]}
    'r_mat', r, {[1 2; 3 4]}
    'cl_sat', cl, {[1 2]}
    'cl_mat', cl, {[1 2; 3 4]}
    's_mat', 7, {ones(2, 2)}
    's_sat', 7, {[1 1 1]}
    'r_lg', r, {logical([1 0 1 0 1])}
    'cl_lg', cl, {logical([1; 0; 1; 0])}
    'A_lgmat', A, {true(3, 4)}
    'A_4_1', A, {4, 1}
    'A_0', A, {0}
    'A_15', A, {1.5}
    'A_13', A, {13}
    'A_c_5', A, {':', 5}
    'A_neg', A, {-1}
    'A_bos', A, {[]}
    'r_bos', r, {[]}
    'cl_bos', cl, {[]}
    'A_e10', A, {zeros(1, 0)}
    'A_1_bos', A, {1, []}
    'A_bos_1', A, {[], 1}
    'A_2_3_1', A, {2, 3, 1}
    'A_2_3_2', A, {2, 3, 2}
    'nd_2_3_4', nd, {2, 3, 4}
    'nd_2_5', nd, {2, 5}
    'nd_c_c_2', nd, {':', ':', 2}
    'nd_c_c', nd, {':', ':'}
    'nd_1_c', nd, {1, ':'}
    'nd_15', nd, {15}
    'A_nan', A, {NaN}
    'A_lgsayi', A, {true}
    'e00_bos', [], {[]}
    'e00_c', [], {':'}
    'ch_2', 'abc', {2}
    'ch_lg', 'abc', {logical([1 0 1])}
    'lg_2', [true false true], {2}
    };
for k = 1:size(R, 1)
    L = ev(L, ['indis/oku/' R{k, 1}], 'subsref', {R{k, 2}, P(R{k, 3}{:})}); %#ok<AGROW>
end
W = {
    'A_2_3', A, {2, 3}, 0
    'A_5', A, {5}, -1
    'A_c2_skaler', A, {':', 2}, 0
    'A_c2_sutun', A, {':', 2}, [7; 8; 9]
    'A_c2_satir', A, {':', 2}, [7 8 9]
    'A_2_5_buyu', A, {2, 5}, 1
    'A_4_6_buyu', A, {4, 6}, 1
    'A_15_belirsiz', A, {15}, 1
    'r_8_buyu', r, {8}, 1
    'cl_6_buyu', cl, {6}, 1
    'e00_3', [], {3}, 1
    'e00_2_3', [], {2, 3}, 1
    's_3', 7, {3}, 1
    'A_c_hepsi', A, {':'}, 1:12
    'A_c_eksik', A, {':'}, 1:11
    'A_blok', A, {[1 2], [1 2]}, [1 2; 3 4]
    'A_blok_vek', A, {[1 2], [1 2]}, [1 2 3 4]
    'A_mask', A, {A > 6}, 0
    'A_mask_vek', A, {A > 9}, [10 20 30]
    'A_sil_sutun', A, {':', 2}, []
    'A_sil_satir', A, {2, ':'}, []
    'A_sil_satirlar', A, {[1 3], ':'}, []
    'A_sil_dogrusal', A, {2}, []
    'r_sil', r, {2}, []
    'r_sil_13', r, {[1 3]}, []
    'r_sil_lg', r, {logical([1 0 1 0 0])}, []
    'A_sil_hepsi', A, {':'}, []
    'A_sil_11', A, {1, 1}, []
    'r_sil_e10', r, {2}, zeros(1, 0)
    'r_sil_e00', r, {2}, zeros(0, 0)
    'A_kmpl', A, {1}, 1i
    'A_lg', A, {1}, true
    'A_ch', A, {1}, 'a'
    'lg_5', [true false true], {2}, 5
    'lg_nan', [true false true], {2}, NaN
    'lg_kmpl', [true false true], {2}, 1i
    'ch_66', 'abc', {2}, 66
    'ch_kesir', 'abc', {2}, 66.5
    'e00_ch', [], {1}, 'a'
    'e00_lg', [], {2}, true
    'kmpl_sifir', complex([1 2], [1 0]), {1}, 3
    'nd_buyu', nd, {2, 3, 5}, 1
    'A_3b_buyu', A, {1, 1, 2}, 9
    'cl_sil_e', cl, {[]}, []
    'A_lg_sayi', A, {logical([1 1 0]), 1}, [5; 6]
    'r_nan_indis', r, {NaN}, 1
    };
for k = 1:size(W, 1)
    L = ev(L, ['indis/yaz/' W{k, 1}], 'subsasgn', {W{k, 2}, P(W{k, 3}{:}), W{k, 4}}); %#ok<AGROW>
end
% cells
c = {1, 'a', [1 2 3]};
L = ev(L, 'indis/hucre/kume_2', 'subsref', {c, substruct('{}', {2})});
L = ev(L, 'indis/hucre/paren_2', 'subsref', {c, substruct('()', {2})});
L = ev(L, 'indis/hucre/kume_3_2', 'subsref', {c, substruct('{}', {3}, '()', {2})});
L = ev(L, 'indis/hucre/kume_hepsi', 'subsref', {c, substruct('{}', {':'})}, 3);
L = ev(L, 'indis/hucre/kume_4', 'subsref', {c, substruct('{}', {4})});
L = ev(L, 'indis/hucre/yaz_5', 'subsasgn', {c, substruct('{}', {5}), 7});
L = ev(L, 'indis/hucre/yaz_paren', 'subsasgn', {c, substruct('()', {2}), {9}});
L = ev(L, 'indis/hucre/sil_2', 'subsasgn', {c, substruct('()', {2}), []});
L = ev(L, 'indis/hucre/kume_bos', 'subsasgn', {c, substruct('{}', {2}), []});
L = ev(L, 'indis/hucre/e00_kume', 'subsasgn', {[], substruct('{}', {2}), 1});
L = ev(L, 'indis/hucre/yaz_ic', 'subsasgn', {c, substruct('{}', {3}, '()', {5}), 1});
% structs
s = struct('a', 1, 'b', {{1, 2}});
sa = struct('a', {1, 2, 3});
L = ev(L, 'indis/yapi/a', 'subsref', {s, substruct('.', 'a')});
L = ev(L, 'indis/yapi/b_kume', 'subsref', {s, substruct('.', 'b', '{}', {2})});
L = ev(L, 'indis/yapi/dizi_2_a', 'subsref', {sa, substruct('()', {2}, '.', 'a')});
L = ev(L, 'indis/yapi/dizi_a', 'subsref', {sa, substruct('.', 'a')}, 3);
L = ev(L, 'indis/yapi/yok', 'subsref', {s, substruct('.', 'z')});
L = ev(L, 'indis/yapi/yeni_alan', 'subsasgn', {s, substruct('.', 'c'), 5});
L = ev(L, 'indis/yapi/dizi_buyu', 'subsasgn', {sa, substruct('()', {5}, '.', 'a'), 9});
L = ev(L, 'indis/yapi/ic_buyu', 'subsasgn', {s, substruct('.', 'a', '()', {3}), 7});
L = ev(L, 'indis/yapi/ic_yeni', 'subsasgn', {s, substruct('.', 'd', '.', 'e'), 2});
L = ev(L, 'indis/yapi/e00_alan', 'subsasgn', {[], substruct('.', 'a'), 2});
L = ev(L, 'indis/yapi/sil', 'subsasgn', {sa, substruct('()', {2}), []});
end

% ------------------------------------------------------------------------
function L = sec_birlestir()
L = {};
s1 = struct('a', 1);
s2 = struct('a', 2);
s3 = struct('b', 2);
H = {
    'sayi', {1, 2}
    'lg_sayi', {true, 2}
    'ch_sayi', {'a', 66}
    'sayi_ch', {1, 'a'}
    'lg_ch', {true, 'a'}
    'kmpl', {1i, 2}
    'kmpl_sifir', {complex(1, 0), 2}
    'e10_s', {zeros(1, 0), 5}
    'e00_sutun', {[], [1; 2]}
    'e03_e02', {zeros(0, 3), zeros(0, 2)}
    'e03_sutun', {zeros(0, 3), [1; 2]}
    'e01_sutun', {zeros(0, 1), [1; 2]}
    'e20_sutun', {zeros(2, 0), [1; 2]}
    'uyumsuz', {[1; 2], [1; 2; 3]}
    'hucre', {{1}, {2}}
    'hucre_sayi', {{1}, 2}
    'hucre_bos', {{1}, []}
    'yapi', {s1, s2}
    'yapi_farkli', {s1, s3}
    'yapi_bos', {s1, []}
    'lg_lg', {true, false}
    'nd', {ones(2, 2, 2), zeros(2, 1, 2)}
    'hic', {}
    'tek', {[1 2]}
    };
for k = 1:size(H, 1)
    L = ev(L, ['birlestir/yatay/' H{k, 1}], 'horzcat', H{k, 2}); %#ok<AGROW>
end
V = {
    'sayi', {1, 2}
    'e03_mat', {zeros(0, 3), ones(2, 3)}
    'e10_satir', {zeros(1, 0), [1 2]}
    'e00_satir', {[], [1 2]}
    'ch_ch', {'ab', 'cd'}
    'ch_uyumsuz', {'ab', 'c'}
    'lg_sayi', {true, 2}
    'hucre', {{1}, {2}}
    'yapi', {s1, s2}
    'uyumsuz', {[1 2], [1 2 3]}
    };
for k = 1:size(V, 1)
    L = ev(L, ['birlestir/dikey/' V{k, 1}], 'vertcat', V{k, 2}); %#ok<AGROW>
end
L = ev(L, 'birlestir/cat/3', 'cat', {3, [1 2], [3 4]});
L = ev(L, 'birlestir/cat/1', 'cat', {1, [1 2], [3 4]});
L = ev(L, 'birlestir/cat/4', 'cat', {4, 1, 2});
L = ev(L, 'birlestir/cat/ch', 'cat', {2, 'ab', 'c'});
L = ev(L, 'birlestir/cat/tek', 'cat', {1});
L = ev(L, 'birlestir/cat/e03', 'cat', {3, zeros(0, 3), zeros(0, 3)});
end

% ------------------------------------------------------------------------
function L = sec_duzen()
L = {};
m = reshape(1:12, 3, 4) / 4;
nd = reshape(1:24, 2, 3, 4);
r = [3 1 4 1 5];
cm = m + 1i * fliplr(m);
D = {
    'repmat/1', 'repmat', {r, 2, 3}
    'repmat/2', 'repmat', {2.5, [2 2]}
    'repmat/3', 'repmat', {cm, 1, 1, 2}
    'repmat/4', 'repmat', {'ab', 2, 1}
    'repmat/5', 'repmat', {{1}, 2, 2}
    'repmat/6', 'repmat', {zeros(0, 3), 2, 1}
    'repmat/7', 'repmat', {r, 0, 2}
    'repmat/8', 'repmat', {r, 2}
    'repmat/9', 'repmat', {true, 2, 2}
    'reshape/1', 'reshape', {1:6, 2, 3}
    'reshape/2', 'reshape', {1:6, [], 2}
    'reshape/3', 'reshape', {1:6, [3 2]}
    'reshape/4', 'reshape', {1:6, 4, []}
    'reshape/5', 'reshape', {m, 1, []}
    'reshape/6', 'reshape', {[], 0, 3}
    'reshape/7', 'reshape', {nd, 4, []}
    'reshape/8', 'reshape', {1:6, 1, 2, 3}
    'reshape/9', 'reshape', {'abcd', 2, 2}
    'permute/1', 'permute', {nd, [3 1 2]}
    'permute/2', 'permute', {r, [2 1]}
    'permute/3', 'permute', {m, [2 1 3]}
    'permute/4', 'permute', {m, [1 1]}
    'permute/5', 'permute', {cm, [2 1]}
    'ipermute/1', 'ipermute', {permute(nd, [3 1 2]), [3 1 2]}
    'squeeze/1', 'squeeze', {ones(1, 1, 3)}
    'squeeze/2', 'squeeze', {ones(1, 3)}
    'squeeze/3', 'squeeze', {ones(2, 1, 3)}
    'squeeze/4', 'squeeze', {ones(1, 1, 1, 4)}
    'squeeze/5', 'squeeze', {zeros(1, 0, 3)}
    'flip/1', 'flip', {m}
    'flip/2', 'flip', {r}
    'flip/3', 'flip', {nd, 3}
    'flip/4', 'flip', {m, 2}
    'fliplr/1', 'fliplr', {m}
    'flipud/1', 'flipud', {m}
    'rot90/1', 'rot90', {m}
    'rot90/2', 'rot90', {m, 2}
    'rot90/3', 'rot90', {m, -1}
    'rot90/4', 'rot90', {m, 3}
    'circshift/1', 'circshift', {r, 2}
    'circshift/2', 'circshift', {m, 1}
    'circshift/3', 'circshift', {m, [1 -1]}
    'circshift/4', 'circshift', {m, 1, 2}
    'circshift/5', 'circshift', {r', -7}
    'diag/1', 'diag', {r}
    'diag/2', 'diag', {r', 1}
    'diag/3', 'diag', {r, -2}
    'diag/4', 'diag', {m}
    'diag/5', 'diag', {m, 1}
    'diag/6', 'diag', {m, -5}
    'diag/7', 'diag', {[]}
    'diag/8', 'diag', {2.5}
    'diag/9', 'diag', {cm}
    'diag/10', 'diag', {zeros(1, 0)}
    'diag/11', 'diag', {m', 2}
    'tril/1', 'tril', {m}
    'tril/2', 'tril', {m, 1}
    'tril/3', 'tril', {m, -1}
    'triu/1', 'triu', {m}
    'triu/2', 'triu', {m, -1}
    'triu/3', 'triu', {r}
    'triu/4', 'triu', {m, 5}
    'blkdiag/1', 'blkdiag', {[1 2; 3 4], magic(3)}
    'blkdiag/2', 'blkdiag', {2, r}
    'blkdiag/3', 'blkdiag', {[], [1 2; 3 4]}
    'blkdiag/4', 'blkdiag', {cm, 1}
    'blkdiag/5', 'blkdiag', {zeros(2, 0), 1}
    'blkdiag/6', 'blkdiag', {1}
    'kron/1', 'kron', {[1 2; 3 4], [0 1; 1 0]}
    'kron/2', 'kron', {r, r'}
    'kron/3', 'kron', {cm, eye(2)}
    'kron/4', 'kron', {[], m}
    'sub2ind/1', 'sub2ind', {[3 4], 2, 3}
    'sub2ind/2', 'sub2ind', {[3 4], [1 2], [3 4]}
    'sub2ind/3', 'sub2ind', {[3 4], 4, 1}
    'sub2ind/4', 'sub2ind', {[3 4 2], 2, 3, 2}
    'sub2ind/5', 'sub2ind', {[3 4], [1; 2], [3; 4]}
    'nnz/1', 'nnz', {[0 1 NaN -0 2]}
    'accumarray/1', 'accumarray', {[1; 2; 1], [10; 20; 30]}
    'accumarray/2', 'accumarray', {[1 1; 2 2; 1 1], [1; 2; 3]}
    'accumarray/3', 'accumarray', {[1; 3], [1; 2], [4 1]}
    'accumarray/4', 'accumarray', {[1; 2; 1], [10; 20; 30], [], @max}
    'accumarray/5', 'accumarray', {[1; 2; 1], 1}
    'accumarray/6', 'accumarray', {[2; 2], [1; 2], [3 1], [], NaN}
    };
for k = 1:size(D, 1)
    L = ev(L, ['duzen/' D{k, 1}], D{k, 2}, D{k, 3}); %#ok<AGROW>
end
L = ev(L, 'duzen/ind2sub/1', 'ind2sub', {[3 4], 7}, 2);
L = ev(L, 'duzen/ind2sub/2', 'ind2sub', {[3 4 2], 20}, 3);
L = ev(L, 'duzen/ind2sub/3', 'ind2sub', {[3 4], [7 12]}, 2);
L = ev(L, 'duzen/ind2sub/4', 'ind2sub', {[3 4], 7}, 1);
L = ev(L, 'duzen/ind2sub/5', 'ind2sub', {[3 4 2], 20}, 2);
L = ev(L, 'duzen/ind2sub/6', 'ind2sub', {[3 4], 13}, 2);
L = ev(L, 'duzen/meshgrid/1', 'meshgrid', {1:3, 1:2}, 2);
L = ev(L, 'duzen/meshgrid/2', 'meshgrid', {1:2}, 2);
L = ev(L, 'duzen/meshgrid/3', 'meshgrid', {1:2, 1:3, 1:2}, 3);
L = ev(L, 'duzen/meshgrid/4', 'meshgrid', {(1:3)', [5 6]}, 2);
L = ev(L, 'duzen/ndgrid/1', 'ndgrid', {1:3, 1:2}, 2);
L = ev(L, 'duzen/ndgrid/2', 'ndgrid', {1:3}, 1);
L = ev(L, 'duzen/ndgrid/3', 'ndgrid', {1:2}, 2);
L = ev(L, 'duzen/find/1', 'find', {[0 3 0 5 7]});
L = ev(L, 'duzen/find/2', 'find', {[0 3 0 5 7], 2});
L = ev(L, 'duzen/find/3', 'find', {[0 3 0 5 7], 2, 'last'});
L = ev(L, 'duzen/find/4', 'find', {[0; 3; 0; 5]});
L = ev(L, 'duzen/find/5', 'find', {m > 1.6}, 2);
L = ev(L, 'duzen/find/6', 'find', {m - 1.5}, 3);
L = ev(L, 'duzen/find/7', 'find', {zeros(1, 0)});
L = ev(L, 'duzen/find/8', 'find', {0});
L = ev(L, 'duzen/find/9', 'find', {[]});
L = ev(L, 'duzen/find/10', 'find', {zeros(1, 3)});
L = ev(L, 'duzen/find/11', 'find', {zeros(3, 1)});
L = ev(L, 'duzen/find/12', 'find', {zeros(2, 2)});
L = ev(L, 'duzen/find/13', 'find', {nd > 20});
L = ev(L, 'duzen/find/14', 'find', {[0 1i 0 NaN]});
L = ev(L, 'duzen/find/15', 'find', {[0 3 0 5 7], 0});
L = ev(L, 'duzen/find/16', 'find', {r, 2, 'first'});
I = {
    'aynisi', {m, m}
    'lg_sayi', {1, true}
    'nan', {[1 NaN], [1 NaN]}
    'ch_sayi', {'a', 97}
    'bos_boyut', {[], zeros(1, 0)}
    'kmpl', {1, complex(1, 0)}
    'yapi', {struct('a', 1, 'b', 2), struct('b', 2, 'a', 1)}
    'hucre', {{1, 'a'}, {1, 'a'}}
    'uc', {1, 1, 1}
    'uc_farkli', {1, 1, 2}
    'eksi_sifir', {0, -0}
    };
for k = 1:size(I, 1)
    L = ev(L, ['duzen/isequal/' I{k, 1}], 'isequal', I{k, 2}); %#ok<AGROW>
    L = ev(L, ['duzen/isequaln/' I{k, 1}], 'isequaln', I{k, 2}); %#ok<AGROW>
end
end

% ------------------------------------------------------------------------
function L = sec_indirge()
L = {};
[ad, v] = girdiler();
sec = {'row', 'col', 'mat', 'nd', 'e00', 'e10', 'e03', 'spec', 'lg', 'cm', 'cz', 's', 'cspec'};
F = {
    'sum', {{}, {1}, {2}, {3}, {'all'}, {'omitnan'}, {2, 'omitnan'}, {'native'}, {'double'}}
    'prod', {{}, {1}, {2}, {'all'}, {'omitnan'}}
    'cumsum', {{}, {2}, {'reverse'}, {1, 'reverse'}, {3}}
    'cumprod', {{}, {2}, {'reverse'}}
    'mean', {{}, {1}, {2}, {'all'}, {'omitnan'}, {2, 'omitnan'}}
    'median', {{}, {1}, {2}, {'all'}, {'omitnan'}}
    'mode', {{}, {2}}
    'std', {{}, {1}, {0, 2}, {1, 2}, {0, 'all'}, {0, 'omitnan'}}
    'var', {{}, {1}, {0, 2}, {1, 2}, {0, 'all'}, {0, 'omitnan'}, {[0.2 0.3 0.5]}}
    'max', {{}, {[], 1}, {[], 2}, {[], 3}, {[], 'all'}, {[], 'includenan'}, {[], 2, 'omitnan'}}
    'min', {{}, {[], 1}, {[], 2}, {[], 'all'}, {[], 'includenan'}}
    'any', {{}, {1}, {2}, {'all'}}
    'all', {{}, {1}, {2}, {'all'}}
    'cummax', {{}, {2}, {1, 'reverse'}}
    'cummin', {{}, {2}}
    'diff', {{}, {2}, {1, 2}, {5}, {1, 3}}
    'trapz', {{}, {2}}
    'cumtrapz', {{}, {2}}
    'maxk', {{2}, {2, 2}}
    'mink', {{2}}
    };
for i = 1:size(F, 1)
    fn = F{i, 1};
    forms = F{i, 2};
    for k = 1:numel(sec)
        x = v{strcmp(ad, sec{k})};
        for j = 1:numel(forms)
            L = ev(L, sprintf('indirge/%s/%s/%d', fn, sec{k}, j), fn, [{x}, forms{j}]); %#ok<AGROW>
        end
    end
end
% two-output forms
for k = 1:numel(sec)
    x = v{strcmp(ad, sec{k})};
    L = ev(L, sprintf('indirge/max2/%s', sec{k}), 'max', {x}, 2); %#ok<AGROW>
    L = ev(L, sprintf('indirge/max2/%s/2', sec{k}), 'max', {x, [], 2}, 2); %#ok<AGROW>
    L = ev(L, sprintf('indirge/min2/%s', sec{k}), 'min', {x}, 2); %#ok<AGROW>
    L = ev(L, sprintf('indirge/mode3/%s', sec{k}), 'mode', {x}, 3); %#ok<AGROW>
    L = ev(L, sprintf('indirge/bounds/%s', sec{k}), 'bounds', {x}, 2); %#ok<AGROW>
    L = ev(L, sprintf('indirge/maxk2/%s', sec{k}), 'maxk', {x, 2}, 2); %#ok<AGROW>
end
% ties, complex ordering, NaN rules
cv = [1i, -1, 1, -1i, complex(-1, -0), 0.5];
L = ev(L, 'indirge/max2/kmpl_aci', 'max', {cv}, 2);
L = ev(L, 'indirge/min2/kmpl_aci', 'min', {cv}, 2);
L = ev(L, 'indirge/max2/esit', 'max', {[3 1 3 2]}, 2);
L = ev(L, 'indirge/min2/esit', 'min', {[1 3 1 2]}, 2);
L = ev(L, 'indirge/max2/hepnan', 'max', {[NaN NaN]}, 2);
L = ev(L, 'indirge/max2/nanilk', 'max', {[NaN 2 NaN 5]}, 2);
L = ev(L, 'indirge/max2/includenan', 'max', {[1 NaN 3], [], 'includenan'}, 2);
L = ev(L, 'indirge/max/kmpl_esit_buyukluk', 'max', {[3 + 4i, 5, -5, 4 - 3i]});
L = ev(L, 'indirge/sum/lg_native', 'sum', {true(2, 3), 'native'});
L = ev(L, 'indirge/mean/ch', 'mean', {'abc'});
L = ev(L, 'indirge/median/cift', 'median', {[4 1 3 2]});
L = ev(L, 'indirge/median/nan', 'median', {[1 NaN 3]});
L = ev(L, 'indirge/mode/esit', 'mode', {[1 2 2 3 3]});
L = ev(L, 'indirge/std/tek', 'std', {5});
L = ev(L, 'indirge/var/agirlik_vektor', 'var', {[1 2 3; 4 5 7], [0.5 0.5], 1});
xv = [0 1 3 6 10];
yv = [1 4 2 8 5];
L = ev(L, 'indirge/trapz/x_y', 'trapz', {xv, yv});
L = ev(L, 'indirge/trapz/x_mat', 'trapz', {xv', [yv; yv.^2]'});
L = ev(L, 'indirge/trapz/x_mat_2', 'trapz', {xv, [yv; yv.^2], 2});
L = ev(L, 'indirge/trapz/skaler_aralik', 'trapz', {0.5, yv});
L = ev(L, 'indirge/trapz/kmpl', 'trapz', {xv, yv + 1i * yv});
L = ev(L, 'indirge/cumtrapz/x_y', 'cumtrapz', {xv, yv});
L = ev(L, 'indirge/diff/lg', 'diff', {[true false true]});
L = ev(L, 'indirge/diff/ch', 'diff', {'adb'});
L = ev(L, 'indirge/sum/uzun', 'sum', {(1:1000) / 7});
L = ev(L, 'indirge/sum/uzun_mat', 'sum', {reshape((1:3000) / 7, 1000, 3)});
L = ev(L, 'indirge/sum/uzun_satir', 'sum', {reshape((1:3000) / 7, 3, 1000), 2});
L = ev(L, 'indirge/mean/uzun', 'mean', {(1:1001) / 3});
L = ev(L, 'indirge/prod/uzun', 'prod', {1 + (1:500) / 1e4});
L = ev(L, 'indirge/cumsum/uzun', 'cumsum', {(1:1000) / 7});
end

% ------------------------------------------------------------------------
function L = sec_sirala()
L = {};
[ad, v] = girdiler();
cv = [1i, -1, 1, -1i, complex(-1, -0), 0.5, 2 - 1i, -0.5];
ties = [3 1 2 1 3 2 1];
cs = {'b', 'a', 'c', 'a'};
X = [ad, {'cv', 'ties', 'cs', 'nanties'}];
V = [v, {cv, ties, cs, [NaN 2 NaN 1 2]}];
sec = {'row', 'col', 'mat', 'spec', 'cm', 'lg', 'ch', 'e00', 'e10', 'e03', 'nd', 'cv', 'ties', 'cs', 'nanties'};
forms = {{}, {'descend'}, {2}, {2, 'descend'}, {1}, {3}, {'ascend'}};
for k = 1:numel(sec)
    x = V{strcmp(X, sec{k})};
    for j = 1:numel(forms)
        L = ev(L, sprintf('sirala/sort/%s/%d', sec{k}, j), 'sort', [{x}, forms{j}]); %#ok<AGROW>
    end
    L = ev(L, sprintf('sirala/sort2/%s', sec{k}), 'sort', {x}, 2); %#ok<AGROW>
    L = ev(L, sprintf('sirala/sort2/%s/desc', sec{k}), 'sort', {x, 'descend'}, 2); %#ok<AGROW>
    L = ev(L, sprintf('sirala/issorted/%s', sec{k}), 'issorted', {x}); %#ok<AGROW>
    L = ev(L, sprintf('sirala/unique/%s', sec{k}), 'unique', {x}); %#ok<AGROW>
    L = ev(L, sprintf('sirala/unique3/%s', sec{k}), 'unique', {x}, 3); %#ok<AGROW>
    L = ev(L, sprintf('sirala/unique3/%s/stable', sec{k}), 'unique', {x, 'stable'}, 3); %#ok<AGROW>
end
L = ev(L, 'sirala/sort/kmpl_abs', 'sort', {cv, 'ComparisonMethod', 'abs'});
L = ev(L, 'sirala/sort/kmpl_real', 'sort', {cv, 'ComparisonMethod', 'real'}, 2);
M = [3 1 2; 1 5 9; 3 0 7; 1 5 2; NaN 1 1];
SR = {{M}, {M, 2}, {M, [2 -1]}, {M, -1}, {M, [1 3]}, {M, 'descend'}, {cs'}, {[2 1; 1 2; 1 1]}};
for k = 1:numel(SR)
    L = ev(L, sprintf('sirala/sortrows/%d', k), 'sortrows', SR{k}); %#ok<AGROW>
    L = ev(L, sprintf('sirala/sortrows2/%d', k), 'sortrows', SR{k}, 2); %#ok<AGROW>
end
L = ev(L, 'sirala/unique/rows', 'unique', {M, 'rows'});
L = ev(L, 'sirala/unique3/rows', 'unique', {M, 'rows'}, 3);
L = ev(L, 'sirala/unique3/rows_stable', 'unique', {M, 'rows', 'stable'}, 3);
L = ev(L, 'sirala/unique3/last', 'unique', {ties, 'last'}, 3);
L = ev(L, 'sirala/unique3/first', 'unique', {ties, 'first'}, 3);
L = ev(L, 'sirala/unique/sorted', 'unique', {ties, 'sorted'});
S = {
    'sayi', [3 1 5 NaN 1], [1 5 7 NaN]
    'sutun', [3; 1; 5], [1 5 7]
    'ch', 'abc', 'bcd'
    'hucre', {'a', 'x', 'b'}, {'b', 'a', 'c'}
    'ch_hucre', 'b', {'a', 'b'}
    'bos', [], [1 2]
    'kmpl', [1i 2 3], [3 1i]
    };
for k = 1:size(S, 1)
    a = S{k, 2};
    b = S{k, 3};
    L = ev(L, ['sirala/ismember/' S{k, 1}], 'ismember', {a, b}, 2); %#ok<AGROW>
    L = ev(L, ['sirala/intersect/' S{k, 1}], 'intersect', {a, b}, 3); %#ok<AGROW>
    L = ev(L, ['sirala/union/' S{k, 1}], 'union', {a, b}, 3); %#ok<AGROW>
    L = ev(L, ['sirala/setdiff/' S{k, 1}], 'setdiff', {a, b}, 2); %#ok<AGROW>
    L = ev(L, ['sirala/intersect_stable/' S{k, 1}], 'intersect', {a, b, 'stable'}, 3); %#ok<AGROW>
    L = ev(L, ['sirala/setdiff_stable/' S{k, 1}], 'setdiff', {a, b, 'stable'}, 2); %#ok<AGROW>
end
L = ev(L, 'sirala/ismember/rows', 'ismember', {[1 2; 3 4; 1 2], [1 2; 5 6], 'rows'}, 2);
L = ev(L, 'sirala/setdiff/rows', 'setdiff', {[1 2; 3 4; 1 2], [1 2; 5 6], 'rows'}, 2);
L = ev(L, 'sirala/intersect/rows', 'intersect', {[1 2; 3 4; 1 2], [1 2; 5 6], 'rows'}, 3);
end

% ------------------------------------------------------------------------
function L = sec_lineer()
L = {};
s = rng;
rng(4104, 'twister');
A4 = round(randn(4) * 1e3) / 1e3 + 2 * eye(4);
SPD = A4' * A4 + eye(4);
Sym = A4 + A4';
R53 = round(randn(5, 3) * 1e3) / 1e3;
R35 = round(randn(3, 5) * 1e3) / 1e3;
Cx = complex(round(randn(3) * 1e3) / 1e3, round(randn(3) * 1e3) / 1e3);
B42 = round(randn(4, 2) * 1e3) / 1e3;
rng(s);
U = triu(A4);
Lw = tril(A4);
Sg = [1 2 3; 4 5 6; 7 8 9];
H8 = hilb(8);
RD = R53(:, [1 2 1]);
Herm = Cx * Cx' + eye(3);
Def = [2 1 0; 0 2 1; 0 0 2];
Rep = diag([1 1 2]);
Comp = compan([1 2 3 4]);
Bad = [1e8 1 0; 1 1e-8 1; 0 1 1];
Nn = [1 NaN; 2 3];
Hs = [1 2 3; 4 5 6; 0 7 8];
b4 = (1:4)';
b3 = [1; 2; 3];
b5 = (1:5)';
cb = [1i; 2; -1];
Mx = {
    'A4', A4
    'SPD', SPD
    'Sym', Sym
    'U', U
    'Lw', Lw
    'Sg', Sg
    'H8', H8
    'Cx', Cx
    'Herm', Herm
    'Def', Def
    'Rep', Rep
    'Comp', Comp
    'Bad', Bad
    'Hs', Hs
    'Nn', Nn
    'e00', zeros(0)
    's', 3
    };
% square-matrix functions on every matrix
Q = {'inv', 'det', 'trace', 'rcond', 'expm', 'logm', 'sqrtm', 'eig', 'schur', 'hess', ...
    'balance', 'cond', 'rank', 'pinv', 'null', 'orth', 'svd', 'norm', 'chol', 'lu', 'qr', ...
    'poly', 'transpose', 'ctranspose'};
for i = 1:numel(Q)
    for k = 1:size(Mx, 1)
        L = ev(L, sprintf('lineer/%s/%s', Q{i}, Mx{k, 1}), Q{i}, Mx(k, 2)); %#ok<AGROW>
    end
end
M2 = {'A4', 'SPD', 'Sym', 'Cx', 'Herm', 'Def', 'Rep', 'Comp', 'Bad', 'Sg', 'Hs', 'e00', 's', 'U'};
for k = 1:numel(M2)
    X = Mx{strcmp(Mx(:, 1), M2{k}), 2};
    L = ev(L, sprintf('lineer/eig2/%s', M2{k}), 'eig', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/eig3/%s', M2{k}), 'eig', {X}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/eig_nobalance/%s', M2{k}), 'eig', {X, 'nobalance'}); %#ok<AGROW>
    L = ev(L, sprintf('lineer/eig2_vector/%s', M2{k}), 'eig', {X, 'vector'}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/svd3/%s', M2{k}), 'svd', {X}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/schur2/%s', M2{k}), 'schur', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/schur2c/%s', M2{k}), 'schur', {X, 'complex'}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/hess2/%s', M2{k}), 'hess', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/balance2/%s', M2{k}), 'balance', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/balance3/%s', M2{k}), 'balance', {X}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/lu2/%s', M2{k}), 'lu', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/lu3/%s', M2{k}), 'lu', {X}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/lu3v/%s', M2{k}), 'lu', {X, 'vector'}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/qr2/%s', M2{k}), 'qr', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/qr3/%s', M2{k}), 'qr', {X}, 3); %#ok<AGROW>
    L = ev(L, sprintf('lineer/chol2/%s', M2{k}), 'chol', {X}, 2); %#ok<AGROW>
    L = ev(L, sprintf('lineer/chol_lower/%s', M2{k}), 'chol', {X, 'lower'}); %#ok<AGROW>
end
% rectangular
R = {'R53', R53; 'R35', R35; 'RD', RD; 'B42', B42};
for k = 1:size(R, 1)
    X = R{k, 2};
    id = R{k, 1};
    L = ev(L, ['lineer/svd/' id], 'svd', {X});
    L = ev(L, ['lineer/svd3/' id], 'svd', {X}, 3);
    L = ev(L, ['lineer/svd3_econ/' id], 'svd', {X, 'econ'}, 3);
    L = ev(L, ['lineer/svd3_0/' id], 'svd', {X, 0}, 3);
    L = ev(L, ['lineer/qr/' id], 'qr', {X});
    L = ev(L, ['lineer/qr2/' id], 'qr', {X}, 2);
    L = ev(L, ['lineer/qr2_0/' id], 'qr', {X, 0}, 2);
    L = ev(L, ['lineer/qr3/' id], 'qr', {X}, 3);
    L = ev(L, ['lineer/qr3_0/' id], 'qr', {X, 0}, 3);
    L = ev(L, ['lineer/lu3/' id], 'lu', {X}, 3);
    L = ev(L, ['lineer/pinv/' id], 'pinv', {X});
    L = ev(L, ['lineer/pinv_tol/' id], 'pinv', {X, 1e-3});
    L = ev(L, ['lineer/rank/' id], 'rank', {X});
    L = ev(L, ['lineer/rank_tol/' id], 'rank', {X, 1e-10});
    L = ev(L, ['lineer/null/' id], 'null', {X});
    L = ev(L, ['lineer/null_r/' id], 'null', {X, 'r'});
    L = ev(L, ['lineer/orth/' id], 'orth', {X});
    L = ev(L, ['lineer/cond/' id], 'cond', {X});
    for p = {1, 2, Inf, 'fro'}
        L = ev(L, sprintf('lineer/norm/%s/%s', id, num2str(p{1})), 'norm', {X, p{1}}); %#ok<AGROW>
    end
end
% norms of vectors and matrices
for p = {1, 2, Inf, -Inf, 3, 0.5, 'fro', 'inf'}
    pid = num2str(p{1});
    L = ev(L, ['lineer/norm/satir/' pid], 'norm', {[3 -4 1 0], p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/sutun/' pid], 'norm', {[3; -4; 1i], p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/A4/' pid], 'norm', {A4, p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/nan/' pid], 'norm', {[1 NaN 2], p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/inf/' pid], 'norm', {[1 Inf 2], p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/bos/' pid], 'norm', {[], p{1}}); %#ok<AGROW>
    L = ev(L, ['lineer/norm/buyuk/' pid], 'norm', {[1e200 1e200], p{1}}); %#ok<AGROW>
end
L = ev(L, 'lineer/norm/A4_nanmat', 'norm', {[1 2; NaN 3]});
L = ev(L, 'lineer/vecnorm/1', 'vecnorm', {A4});
L = ev(L, 'lineer/vecnorm/2', 'vecnorm', {A4, 1});
L = ev(L, 'lineer/vecnorm/3', 'vecnorm', {A4, Inf, 2});
L = ev(L, 'lineer/vecnorm/4', 'vecnorm', {Cx});
L = ev(L, 'lineer/vecnorm/5', 'vecnorm', {[3 4]});
L = ev(L, 'lineer/cond/p1', 'cond', {A4, 1});
L = ev(L, 'lineer/cond/pinf', 'cond', {A4, Inf});
L = ev(L, 'lineer/cond/fro', 'cond', {A4, 'fro'});
% generalized eigenvalues
G = {
    'A4_SPD', A4, SPD
    'SPD_SPD', SPD, SPD + diag(1:4)
    'Sym_SPD', Sym, SPD
    'Cx_Herm', Cx, Herm
    'tekil', Sg, eye(3)
    'tekilB', eye(3), diag([1 0 1])
    };
for k = 1:size(G, 1)
    L = ev(L, ['lineer/eigAB/' G{k, 1}], 'eig', G(k, 2:3)); %#ok<AGROW>
    L = ev(L, ['lineer/eigAB2/' G{k, 1}], 'eig', G(k, 2:3), 2); %#ok<AGROW>
    L = ev(L, ['lineer/eigAB_qz/' G{k, 1}], 'eig', [G(k, 2:3), {'qz'}]); %#ok<AGROW>
    L = ev(L, ['lineer/eigAB_chol/' G{k, 1}], 'eig', [G(k, 2:3), {'chol'}]); %#ok<AGROW>
end
% products and solves
S = {
    'mtimes/Ab', 'mtimes', {A4, b4}
    'mtimes/rect', 'mtimes', {R53, R35}
    'mtimes/bos1', 'mtimes', {zeros(3, 0), zeros(0, 4)}
    'mtimes/bos2', 'mtimes', {zeros(0, 3), zeros(3, 0)}
    'mtimes/skaler', 'mtimes', {2, A4}
    'mtimes/kmpl', 'mtimes', {Cx, Cx}
    'mtimes/ic', 'mtimes', {[1 2 3], [4; 5; 6]}
    'mtimes/dis', 'mtimes', {[4; 5; 6], [1 2 3]}
    'mtimes/lg', 'mtimes', {true(2), true(2)}
    'mtimes/uyumsuz', 'mtimes', {A4, b3}
    'mtimes/nd', 'mtimes', {ones(2, 2, 2), 1}
    'mtimes/nan', 'mtimes', {Nn, [1; 0]}
    'mtimes/inf0', 'mtimes', {[Inf 0], [0; 1]}
    'mldivide/genel', 'mldivide', {A4, b4}
    'mldivide/genel_cok', 'mldivide', {A4, B42}
    'mldivide/spd', 'mldivide', {SPD, b4}
    'mldivide/sym', 'mldivide', {Sym, b4}
    'mldivide/ust', 'mldivide', {U, b4}
    'mldivide/alt', 'mldivide', {Lw, b4}
    'mldivide/tekil', 'mldivide', {Sg, b3}
    'mldivide/hilb', 'mldivide', {H8, ones(8, 1)}
    'mldivide/ekk', 'mldivide', {R53, b5}
    'mldivide/eksik', 'mldivide', {R35, b3}
    'mldivide/rankeksik', 'mldivide', {RD, b5}
    'mldivide/kmpl', 'mldivide', {Cx, cb}
    'mldivide/herm', 'mldivide', {Herm, cb}
    'mldivide/bos', 'mldivide', {zeros(0), zeros(0, 1)}
    'mldivide/skaler', 'mldivide', {2, b3}
    'mldivide/defekt', 'mldivide', {Def, b3}
    'mldivide/hess', 'mldivide', {Hs, b3}
    'mldivide/nan', 'mldivide', {Nn, [1; 2]}
    'mldivide/sifir', 'mldivide', {zeros(3), b3}
    'mldivide/uyumsuz', 'mldivide', {A4, b3}
    'mldivide/bad', 'mldivide', {Bad, b3}
    'mrdivide/genel', 'mrdivide', {b4', A4}
    'mrdivide/skaler', 'mrdivide', {A4, 2}
    'mrdivide/ekk', 'mrdivide', {b3', R35'}
    'mrdivide/tekil', 'mrdivide', {b3', Sg}
    'mpower/3', 'mpower', {A4, 3}
    'mpower/-2', 'mpower', {A4, -2}
    'mpower/0', 'mpower', {A4, 0}
    'mpower/yarim', 'mpower', {A4, 0.5}
    'mpower/spd_yarim', 'mpower', {SPD, 0.5}
    'mpower/skaler_mat', 'mpower', {2, A4}
    'mpower/defekt', 'mpower', {Def, 2.5}
    'mpower/tekil_-1', 'mpower', {Sg, -1}
    'mpower/skaler', 'mpower', {2.5, -0.75}
    'mpower/kmpl', 'mpower', {Cx, 2}
    'mpower/buyuk', 'mpower', {A4, 25}
    'mpower/kare_degil', 'mpower', {R53, 2}
    'linsolve/genel', 'linsolve', {A4, b4}
    'linsolve/ust', 'linsolve', {U, b4, struct('UT', true)}
    'linsolve/alt', 'linsolve', {Lw, b4, struct('LT', true)}
    'linsolve/ekk', 'linsolve', {R53, b5}
    'linsolve/tekil', 'linsolve', {Sg, b3}
    'linsolve/spd', 'linsolve', {SPD, b4, struct('SYM', true, 'POSDEF', true)}
    'kron/1', 'kron', {Def, [1 2]}
    };
for k = 1:size(S, 1)
    L = ev(L, ['lineer/' S{k, 1}], S{k, 2}, S{k, 3}); %#ok<AGROW>
end
L = ev(L, 'lineer/linsolve2/tekil', 'linsolve', {Sg, b3}, 2);
L = ev(L, 'lineer/inv/kmpl_tekil', 'inv', {[1 1i; 1i -1]});
L = ev(L, 'lineer/det/buyuk', 'det', {1e100 * eye(4)});
L = ev(L, 'lineer/expm/buyuk', 'expm', {10 * A4});
L = ev(L, 'lineer/expm/sifir', 'expm', {zeros(3)});
L = ev(L, 'lineer/rank/sifir', 'rank', {zeros(3)});
L = ev(L, 'lineer/svd/sifir', 'svd', {zeros(3, 2)});
L = ev(L, 'lineer/svd3/vektor', 'svd', {[3 4]}, 3);
L = ev(L, 'lineer/eig/simetrik_neredeyse', 'eig', {SPD + 1e-15 * triu(ones(4), 1)});
L = ev(L, 'lineer/eig2/herm_tam', 'eig', {Herm}, 2);
end

% ------------------------------------------------------------------------
function L = sec_polinom()
L = {};
p = [1 -6 11 -6];
P = {
    'polyval/1', 'polyval', {p, 2.5}
    'polyval/2', 'polyval', {p, [1 2; 3 4]}
    'polyval/3', 'polyval', {p, [1i, -1]}
    'polyval/4', 'polyval', {[], 3}
    'polyval/5', 'polyval', {p, []}
    'polyval/6', 'polyval', {[2 0 1], (0:4)'}
    'polyval/7', 'polyval', {[1i 2], 3}
    'polyval/8', 'polyval', {5, [1 2 3]}
    'polyfit/1', 'polyfit', {0:4, [1 3 2 5 4], 1}
    'polyfit/2', 'polyfit', {0:4, [1 3 2 5 4], 2}
    'polyfit/3', 'polyfit', {(0:4)', [1 3 2 5 4]', 4}
    'polyfit/4', 'polyfit', {0:4, [1 3 2 5 4], 6}
    'polyfit/5', 'polyfit', {1000:1004, [1 3 2 5 4], 3}
    'roots/1', 'roots', {p}
    'roots/2', 'roots', {[0 0 1 2 0 0]}
    'roots/3', 'roots', {[1 0 1]}
    'roots/4', 'roots', {5}
    'roots/5', 'roots', {[0 0]}
    'roots/6', 'roots', {[]}
    'roots/7', 'roots', {[1 1i 2]}
    'roots/8', 'roots', {[1 2 NaN]}
    'roots/9', 'roots', {[1 -4 6 -4 1]}
    'roots/10', 'roots', {[1; 3; 2]}
    'roots/11', 'roots', {[1e-20 1 1]}
    'poly/1', 'poly', {[1 2 3]}
    'poly/2', 'poly', {[1 2; 3 4]}
    'poly/3', 'poly', {[1i -1i 2]}
    'poly/4', 'poly', {[]}
    'poly/5', 'poly', {[1; 2]}
    'conv/1', 'conv', {[1 2 3], [1 -1]}
    'conv/2', 'conv', {[1 2 3], [1 -1 2], 'same'}
    'conv/3', 'conv', {[1 2 3 4], [1 -1], 'valid'}
    'conv/4', 'conv', {[1; 2; 3], [1 -1]}
    'conv/5', 'conv', {[1 2], [1; -1]}
    'conv/6', 'conv', {[1i 2], [3 -1i]}
    'conv/7', 'conv', {[], [1 2]}
    'conv/8', 'conv', {2, [1 2]}
    'polyder/1', 'polyder', {p}
    'polyder/2', 'polyder', {[1 2], [1 -1 3]}
    'polyder/3', 'polyder', {5}
    'polyder/4', 'polyder', {[0 0 1 2]}
    'polyint/1', 'polyint', {p}
    'polyint/2', 'polyint', {p, 3}
    'cplxpair/1', 'cplxpair', {[1 + 2i, 3, 1 - 2i, -1i, 1i]}
    'cplxpair/2', 'cplxpair', {[1 + 2i, 1 - 2i + 1e-10, 2]}
    'cplxpair/3', 'cplxpair', {[1 + 2i, 1 - 2i + 1e-10, 2], 1e-8}
    'cplxpair/4', 'cplxpair', {[1 + 2i, 3]}
    'cplxpair/5', 'cplxpair', {[1i; -1i; 2; -3]}
    'cplxpair/6', 'cplxpair', {roots([1 2 3 4 5 6])}
    'unwrap/1', 'unwrap', {[0 3 6.5 -3 -6 0.5]}
    'unwrap/2', 'unwrap', {[0 3 6.5 -3 -6 0.5], 4}
    'unwrap/3', 'unwrap', {[0 3; 6.5 -3; -6 0.5]}
    'unwrap/4', 'unwrap', {[0 3; 6.5 -3; -6 0.5], [], 2}
    'unwrap/5', 'unwrap', {[0 NaN 6.5 -3]}
    };
for k = 1:size(P, 1)
    L = ev(L, ['polinom/' P{k, 1}], P{k, 2}, P{k, 3}); %#ok<AGROW>
end
L = ev(L, 'polinom/deconv/1', 'deconv', {[1 1 -4 -4], [1 1]}, 2);
L = ev(L, 'polinom/deconv/2', 'deconv', {[1 2 3 4], [2 1]}, 2);
L = ev(L, 'polinom/deconv/3', 'deconv', {[1 2], [1 2 3]}, 2);
L = ev(L, 'polinom/deconv/4', 'deconv', {[1 2 3], [0 1]}, 2);
L = ev(L, 'polinom/polyder2/1', 'polyder', {[1 2], [1 -1 3]}, 2);
L = ev(L, 'polinom/polyfit3/1', 'polyfit', {0:4, [1 3 2 5 4], 2}, 3);
L = ev(L, 'polinom/residue/1', 'residue', {[1 2], [1 3 2]}, 3);
L = ev(L, 'polinom/residue/2', 'residue', {[1 0 0 1], [1 3 2]}, 3);
L = ev(L, 'polinom/residue/3', 'residue', {1, [1 2 1]}, 3);
L = ev(L, 'polinom/residue/4', 'residue', {[1 1], [1 0 1]}, 3);
% interpolation
x = 0:5;
y = x .^ 2;
xi = [-1 0 0.5 2.25 5 6 NaN];
for mth = {'linear', 'nearest', 'next', 'previous', 'pchip', 'cubic', 'spline', 'makima'}
    m = mth{1};
    L = ev(L, ['polinom/interp1/' m], 'interp1', {x, y, xi, m}); %#ok<AGROW>
    L = ev(L, ['polinom/interp1/' m '/extrap'], 'interp1', {x, y, xi, m, 'extrap'}); %#ok<AGROW>
    L = ev(L, ['polinom/interp1/' m '/deger'], 'interp1', {x, y, xi, m, 0}); %#ok<AGROW>
    L = ev(L, ['polinom/interp1/' m '/mat'], 'interp1', {x', [y; -y]', xi', m}); %#ok<AGROW>
    L = ev(L, ['polinom/interp1/' m '/duzensiz'], 'interp1', {[0 0.1 1 3 3.5 7], [1 -2 4 0 3 1], [0.05 2 5 6.9], m}); %#ok<AGROW>
    L = ev(L, ['polinom/interp1/' m '/kmpl'], 'interp1', {x, y + 1i * x, [0.5 4.5], m}); %#ok<AGROW>
end
L = ev(L, 'polinom/interp1/varsayilan', 'interp1', {x, y, xi});
L = ev(L, 'polinom/interp1/ikigirdi', 'interp1', {y, [1.5 3]});
L = ev(L, 'polinom/interp1/azalan', 'interp1', {fliplr(x), y, [0.5 4.5]});
L = ev(L, 'polinom/interp1/tekrarli', 'interp1', {[0 1 1 2], [0 1 2 3], 0.5});
L = ev(L, 'polinom/interp1/sutun_satir', 'interp1', {x', y', [0.5 1.5]});
L = ev(L, 'polinom/interp1/satir_sutun', 'interp1', {x, y, [0.5; 1.5]});
L = ev(L, 'polinom/interp1/mat_xi', 'interp1', {x, y, [0.5 1.5; 2.5 3.5]});
L = ev(L, 'polinom/interp1/ymat_xi_satir', 'interp1', {x, [y; -y]', [0.5 1.5]});
L = ev(L, 'polinom/interp1/log_izgara', 'interp1', {logspace(-2, 2, 50), 1 ./ (1 + logspace(-2, 2, 50)), [0.013 0.7 33 99]});
L = ev(L, 'polinom/interp1/iki_nokta', 'interp1', {[1 2], [3 5], 1.5, 'spline'});
L = ev(L, 'polinom/interp1/uc_nokta', 'interp1', {[1 2 3], [3 5 4], 1.5, 'spline'});
L = ev(L, 'polinom/interp1/tek_nokta', 'interp1', {1, 3, 1});
[X, Y] = meshgrid(0:3, 0:2);
Z = X .^ 2 + Y;
for mth = {'linear', 'nearest', 'cubic', 'spline'}
    L = ev(L, ['polinom/interp2/' mth{1}], 'interp2', {X, Y, Z, [0.5 2.5 4], [0.5 1.5 1], mth{1}}); %#ok<AGROW>
end
L = ev(L, 'polinom/interp2/izgara', 'interp2', {0:3, 0:2, Z, (0:0.5:1)', 0.5});
L = ev(L, 'polinom/spline/1', 'spline', {x, y, xi});
L = ev(L, 'polinom/spline/egim', 'spline', {x, [0 y 10], [0.5 2.5]});
L = ev(L, 'polinom/spline/pp', 'spline', {x, y});
L = ev(L, 'polinom/pchip/1', 'pchip', {x, y, xi});
L = ev(L, 'polinom/pchip/pp', 'pchip', {x, [1 -2 4 0 3 1]});
L = ev(L, 'polinom/ppval/1', 'ppval', {spline(x, y), [0.5 2.5 7]});
L = ev(L, 'polinom/ppval/2', 'ppval', {pchip(x, [1 -2 4 0 3 1]), [0.5; 2.5]});
end

% ------------------------------------------------------------------------
function L = sec_tur()
L = {};
s = struct('a', 1, 'b', 'x', 'c', {{1, 2}});
sa = struct('a', {1, 2, 3});
c = {1, 'ab', [], {2}, [1 2 3]};
T = {
    'double/ch', 'double', {'abc'}
    'double/lg', 'double', {[true false]}
    'double/hucre', 'double', {{1}}
    'logical/sayi', 'logical', {[0 2 -1 0.5 -0]}
    'logical/nan', 'logical', {[1 NaN]}
    'logical/kmpl', 'logical', {1i}
    'logical/ch', 'logical', {'a'}
    'char/sayi', 'char', {[72 105]}
    'char/hucre', 'char', {{'a', 'bcd'}}
    'char/kesir', 'char', {72.6}
    'char/negatif', 'char', {-1}
    'char/coklu', 'char', {'a', 'bcd', ''}
    'char/bos', 'char', {[]}
    'class/fh', 'class', {@sin}
    'class/yapi', 'class', {s}
    'class/hucre', 'class', {c}
    'isa/1', 'isa', {1, 'numeric'}
    'isa/2', 'isa', {true, 'numeric'}
    'isa/3', 'isa', {1, 'float'}
    'isa/4', 'isa', {'a', 'char'}
    'isa/5', 'isa', {1, 'double'}
    'isa/6', 'isa', {s, 'struct'}
    'isa/7', 'isa', {1i, 'float'}
    'cast/1', 'cast', {[1.7 0], 'logical'}
    'cast/2', 'cast', {true, 'double'}
    'cast/3', 'cast', {65, 'char'}
    'iscellstr/1', 'iscellstr', {{'a', 'b'}}
    'iscellstr/2', 'iscellstr', {{'a', 1}}
    'iscellstr/3', 'iscellstr', {{}}
    'iscell/1', 'iscell', {c}
    'isstruct/1', 'isstruct', {s}
    'isfield/1', 'isfield', {s, 'a'}
    'isfield/2', 'isfield', {s, {'a', 'z', 'c'}}
    'isfield/3', 'isfield', {1, 'a'}
    'fieldnames/1', 'fieldnames', {s}
    'fieldnames/2', 'fieldnames', {struct()}
    'rmfield/1', 'rmfield', {s, 'a'}
    'rmfield/2', 'rmfield', {s, {'a', 'b'}}
    'rmfield/3', 'rmfield', {s, 'z'}
    'setfield/1', 'setfield', {s, 'a', 5}
    'setfield/2', 'setfield', {s, 'd', 5}
    'getfield/1', 'getfield', {s, 'b'}
    'getfield/2', 'getfield', {s, 'z'}
    'orderfields/1', 'orderfields', {struct('b', 1, 'a', 2, 'C', 3)}
    'struct2cell/1', 'struct2cell', {s}
    'struct2cell/2', 'struct2cell', {sa}
    'cell2struct/1', 'cell2struct', {{1; 2}, {'a'; 'b'}, 1}
    'cell2struct/2', 'cell2struct', {{1, 2; 3, 4}, {'a', 'b'}, 2}
    'struct/1', 'struct', {'a', 1, 'b', 'x'}
    'struct/2', 'struct', {'a', {1, 2}}
    'struct/3', 'struct', {'a', {{1, 2}}}
    'struct/4', 'struct', {}
    'struct/5', 'struct', {'a', {}}
    'struct/6', 'struct', {'a', {1, 2}, 'b', 5}
    'struct/7', 'struct', {'a', {1, 2}, 'b', {3, 4, 5}}
    'struct/8', 'struct', {'a', []}
    'struct/9', 'struct', {[]}
    'cell/1', 'cell', {2, 3}
    'cell/2', 'cell', {2}
    'cell/3', 'cell', {[1 2]}
    'cell/4', 'cell', {0}
    'num2cell/1', 'num2cell', {[1 2; 3 4]}
    'num2cell/2', 'num2cell', {'ab'}
    'num2cell/3', 'num2cell', {[]}
    'cell2mat/1', 'cell2mat', {{[1 2], 3; [4 5], 6}}
    'cell2mat/2', 'cell2mat', {{}}
    'cell2mat/3', 'cell2mat', {{'ab', 'c'}}
    'cell2mat/4', 'cell2mat', {{1, 'a'}}
    'cell2mat/5', 'cell2mat', {{[1; 2], [3; 4]}}
    'cellfun/isempty_ad', 'cellfun', {'isempty', c}
    'cellfun/length_ad', 'cellfun', {'length', c}
    'cellfun/isempty', 'cellfun', {@isempty, c}
    'cellfun/numel', 'cellfun', {@numel, c}
    'cellfun/numel_u', 'cellfun', {@numel, c, 'UniformOutput', false}
    'cellfun/class', 'cellfun', {@class, c, 'UniformOutput', false}
    'cellfun/class_hata', 'cellfun', {@class, c}
    'cellfun/max_iki', 'cellfun', {@max, {1, 5}, {3, 2}}
    'cellfun/bos', 'cellfun', {@numel, {}}
    'cellfun/upper', 'cellfun', {@upper, {'a', 'b'}, 'UniformOutput', false}
    'cellfun/lg', 'cellfun', {@isempty, {}}
    'arrayfun/1', 'arrayfun', {@abs, [-1 2 -3]}
    'arrayfun/2', 'arrayfun', {@(x) x * 2, [1 2; 3 4]}
    'arrayfun/3', 'arrayfun', {@(x) 1:x, [1 2 3], 'UniformOutput', false}
    'arrayfun/4', 'arrayfun', {@numel, sa}
    'arrayfun/5', 'arrayfun', {@(x) x, []}
    'structfun/1', 'structfun', {@numel, struct('a', 1, 'b', [1 2])}
    'structfun/2', 'structfun', {@numel, s, 'UniformOutput', false}
    'isempty/yapi0', 'isempty', {struct([])}
    'numel/yapi', 'numel', {sa}
    'numel/hucre', 'numel', {c}
    'size/yapi', 'size', {sa}
    'isnumeric/lg', 'isnumeric', {true}
    'isnumeric/ch', 'isnumeric', {'a'}
    'isfloat/lg', 'isfloat', {true}
    };
for k = 1:size(T, 1)
    L = ev(L, ['tur/' T{k, 1}], T{k, 2}, T{k, 3}); %#ok<AGROW>
end
L = ev(L, 'tur/deal/1', 'deal', {7}, 2);
L = ev(L, 'tur/deal/2', 'deal', {7, 'a'}, 2);
L = ev(L, 'tur/deal/3', 'deal', {7, 'a'}, 3);
L = ev(L, 'tur/cellfun2/1', 'cellfun', {@max, {[1 5 2], [7 3]}}, 2);
L = ev(L, 'tur/cellfun2/2', 'cellfun', {@size, {ones(2, 3), 1}}, 2);
L = ev(L, 'tur/arrayfun2/1', 'arrayfun', {@max, [1 5 2]}, 2);
end

% ------------------------------------------------------------------------
function L = sec_metin()
L = {};
T = {
    'sprintf/d', 'sprintf', {'%d', 5}
    'sprintf/d_kesir', 'sprintf', {'%d', 2.5}
    'sprintf/d_buyuk', 'sprintf', {'%d', 2^53 + 2}
    'sprintf/d_nan', 'sprintf', {'%d|%d|%d', NaN, Inf, -Inf}
    'sprintf/d_negsifir', 'sprintf', {'%d %i %g', -0, -0, -0}
    'sprintf/g_vektor', 'sprintf', {'%g,', [1 2.5 1e-5 1e10 123456 1234567]}
    'sprintf/u_d', 'sprintf', {'u%d', 1:3}
    'sprintf/f', 'sprintf', {'%5.2f|', pi, -1}
    'sprintf/e', 'sprintf', {'%e %E', 12345.678, 0.000123}
    'sprintf/s_d', 'sprintf', {'%s-%d', 'ab', 3}
    'sprintf/c', 'sprintf', {'%c%c', 72, 105}
    'sprintf/yuzde', 'sprintf', {'%%'}
    'sprintf/x', 'sprintf', {'%x %X %o', 255, 255, 8}
    'sprintf/arti', 'sprintf', {'%+.3g', 1e-5}
    'sprintf/bos', 'sprintf', {'%d', []}
    'sprintf/s_cok', 'sprintf', {'%s', 'abc', 'de'}
    'sprintf/karisik', 'sprintf', {'%d %s', 1, 'ab'}
    'sprintf/s_sayi', 'sprintf', {'%s', 65}
    'sprintf/s_kesir', 'sprintf', {'%s', 2.5}
    'sprintf/d_ch', 'sprintf', {'%d', 'a'}
    'sprintf/genislik', 'sprintf', {'[%8.3f][%-8d][%08.2f][%*d]', pi, 42, -pi, 5, 7}
    'sprintf/g_hassas', 'sprintf', {'%.15g %.17g %g', 0.1, 0.1, 100000}
    'sprintf/kacis', 'sprintf', {'a\tb\nc\\'}
    'sprintf/argsiz', 'sprintf', {'abc'}
    'sprintf/fazla', 'sprintf', {'%d-%d;', 1, 2, 3}
    'sprintf/kmpl', 'sprintf', {'%g', 1 + 2i}
    'sprintf/lg', 'sprintf', {'%d', true}
    'sprintf/matris', 'sprintf', {'%d %d\n', [1 2; 3 4]}
    'sprintf/hucre', 'sprintf', {'%s', {'a'}}
    'num2str/pi', 'num2str', {pi}
    'num2str/tam', 'num2str', {3}
    'num2str/neg', 'num2str', {-0.5}
    'num2str/buyuk', 'num2str', {1e10}
    'num2str/buyuk_tam', 'num2str', {123456789}
    'num2str/kucuk', 'num2str', {1.23456789e-5}
    'num2str/vektor', 'num2str', {[1 2 3]}
    'num2str/kesir_vektor', 'num2str', {[1.5 -2.25 100]}
    'num2str/mat', 'num2str', {[1.5 -2; 3 4]}
    'num2str/hassas', 'num2str', {pi, 8}
    'num2str/bicim', 'num2str', {pi, '%10.5f'}
    'num2str/lg', 'num2str', {true}
    'num2str/kmpl', 'num2str', {1 + 2i}
    'num2str/kmpl_vektor', 'num2str', {[1 + 2i, -3.5i]}
    'num2str/nan', 'num2str', {[NaN Inf -Inf]}
    'num2str/ch', 'num2str', {'abc'}
    'num2str/negsifir', 'num2str', {-0}
    'num2str/bos', 'num2str', {[]}
    'num2str/sutun', 'num2str', {[1; 22; 333]}
    'num2str/cok_basamak', 'num2str', {123.456789012}
    'int2str/1', 'int2str', {2.5}
    'int2str/2', 'int2str', {[1.4 -2.6 3.5]}
    'int2str/3', 'int2str', {[1 2; 30 4]}
    'mat2str/1', 'mat2str', {[1 2; 3 4]}
    'mat2str/2', 'mat2str', {pi}
    'mat2str/3', 'mat2str', {[0.1 NaN Inf -Inf]}
    'mat2str/4', 'mat2str', {true(2)}
    'mat2str/5', 'mat2str', {pi, 4}
    'mat2str/6', 'mat2str', {'ab'}
    'mat2str/7', 'mat2str', {[1 + 2i 3]}
    'mat2str/8', 'mat2str', {zeros(0, 3)}
    'mat2str/9', 'mat2str', {[1; 2]}
    'strcat/1', 'strcat', {'a ', 'b'}
    'strcat/2', 'strcat', {{'a '}, 'b'}
    'strcat/3', 'strcat', {'x', {'1', '2'}}
    'strcat/4', 'strcat', {'a', 'b', 'c'}
    'strcat/5', 'strcat', {['a '; 'bc'], 'd'}
    'strcat/6', 'strcat', {'a', 1}
    'strcmp/1', 'strcmp', {'a', 'a'}
    'strcmp/2', 'strcmp', {{'a', 'b'}, 'a'}
    'strcmp/3', 'strcmp', {1, 'a'}
    'strcmp/4', 'strcmp', {{'a', 'b'}, {'a', 'c'}}
    'strcmp/5', 'strcmp', {'a', 'A'}
    'strcmp/6', 'strcmp', {'', []}
    'strcmpi/1', 'strcmpi', {'aB', 'Ab'}
    'strncmp/1', 'strncmp', {'abc', 'abd', 2}
    'strncmp/2', 'strncmp', {'ab', 'abd', 3}
    'strncmpi/1', 'strncmpi', {'ABc', 'abd', 2}
    'upper/1', 'upper', {'aBc1'}
    'lower/1', 'lower', {{'aB', 'C'}}
    'strtrim/1', 'strtrim', {sprintf('  a b \t')}
    'strtrim/2', 'strtrim', {{' a ', 'b '}}
    'strrep/1', 'strrep', {'abcabc', 'bc', 'X'}
    'strrep/2', 'strrep', {'aaa', 'aa', 'b'}
    'strrep/3', 'strrep', {{'ab', 'cb'}, 'b', ''}
    'strsplit/1', 'strsplit', {'a,b,,c', ','}
    'strsplit/2', 'strsplit', {'a b  c'}
    'strsplit/3', 'strsplit', {'a1b22c', {'1', '22'}}
    'strjoin/1', 'strjoin', {{'a', 'b'}, '-'}
    'strjoin/2', 'strjoin', {{'a', 'b'}}
    'strjoin/3', 'strjoin', {{'a', 'b'}, '\n'}
    'strfind/1', 'strfind', {'abcbc', 'bc'}
    'strfind/2', 'strfind', {'aaa', 'aa'}
    'strfind/3', 'strfind', {'abc', 'x'}
    'strfind/4', 'strfind', {{'ab', 'bb'}, 'b'}
    'contains/1', 'contains', {'abc', 'b'}
    'contains/2', 'contains', {{'ab', 'cd'}, 'c'}
    'contains/3', 'contains', {'abc', {'x', 'c'}}
    'contains/4', 'contains', {'ABC', 'b', 'IgnoreCase', true}
    'startsWith/1', 'startsWith', {'abc', 'ab'}
    'startsWith/2', 'startsWith', {{'ab', 'ba'}, 'b'}
    'endsWith/1', 'endsWith', {'abc', 'bc'}
    'str2double/1', 'str2double', {'3.5'}
    'str2double/2', 'str2double', {'abc'}
    'str2double/3', 'str2double', {{'1', 'x', '2e3'}}
    'str2double/4', 'str2double', {'1+2i'}
    'str2double/5', 'str2double', {' 1,000 '}
    'str2double/6', 'str2double', {5}
    'str2double/7', 'str2double', {'Inf'}
    'regexp/1', 'regexp', {'a1b22', '\d+', 'match'}
    'regexp/2', 'regexp', {'a1b22', '\d+'}
    'regexp/3', 'regexp', {'u12', '^u(\d+)$', 'tokens'}
    'regexprep/1', 'regexprep', {'abc', 'b', 'X'}
    'regexprep/2', 'regexprep', {'a1b22', '(\d+)', '<$1>'}
    'fliplr/ch', 'fliplr', {'abc'}
    'double/ch', 'double', {'aZ'}
    'blanks/1', 'blanks', {3}
    'deblank/1', 'deblank', {'ab  '}
    'isspace/1', 'isspace', {sprintf('a b\t')}
    'isletter/1', 'isletter', {'a1B_'}
    'num2str/genislik', 'num2str', {[1 10 100]'}
    };
for k = 1:size(T, 1)
    L = ev(L, ['metin/' T{k, 1}], T{k, 2}, T{k, 3}); %#ok<AGROW>
end
end
