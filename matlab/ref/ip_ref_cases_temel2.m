function cases = ip_ref_cases_temel2()
%IP_REF_CASES_TEMEL2  Faz1: follow-up questions to the 'temel' reference.
%   Edge cases whose MATLAB behaviour was guessed in C after ref_temel.mat:
%   output orientation (conv), tie order (cplxpair), rounding of exact
%   ties in sprintf, num2str/mat2str layout, regexp output shapes when
%   nothing matches, error identifiers, complex products and sums with
%   NaN/Inf, and linear algebra on Inf/NaN or N-D input.
%
%   Only fixed values are used.
L = {};
L = ip_ref_section(L, 'temel2/polinom', @() sec_polinom());
L = ip_ref_section(L, 'temel2/bicim', @() sec_bicim());
L = ip_ref_section(L, 'temel2/metin', @() sec_metin());
L = ip_ref_section(L, 'temel2/hata', @() sec_hata());
L = ip_ref_section(L, 'temel2/karmasik', @() sec_karmasik());
L = ip_ref_section(L, 'temel2/lineer', @() sec_lineer());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = ev(L, id, fn, args, nout)
if nargin < 5
    nout = 1;
end
L{end + 1} = ip_ref_eval(['temel2/' id], fn, args, nout);
end

function L = tablo(L, onek, T)
% T rows: {id, fn, args} or {id, fn, args, nout}
for k = 1:size(T, 1)
    nout = 1;
    if size(T, 2) >= 4 && ~isempty(T{k, 4})
        nout = T{k, 4};
    end
    L = ev(L, [onek T{k, 1}], T{k, 2}, T{k, 3}, nout);
end
end

% ------------------------------------------------------------------------
function L = sec_polinom()
L = {};
r4 = [0.3 -1.1 2.7 0.45];
c3 = [1.25; -0.7; 0.9];
T = {
    'conv/satir_sutun', 'conv', {r4, c3}, []
    'conv/sutun_satir', 'conv', {c3, r4}, []
    'conv/skaler_sutun', 'conv', {2.5, c3}, []
    'conv/sutun_skaler', 'conv', {c3, 2.5}, []
    'conv/bos_sutun', 'conv', {zeros(1, 0), c3}, []
    'conv/same_ss', 'conv', {r4, c3, 'same'}, []
    'conv/same_sr', 'conv', {c3, r4, 'same'}, []
    'conv/valid_kisa', 'conv', {c3, r4, 'valid'}, []
    'conv/valid_ss', 'conv', {r4, c3', 'valid'}, []
    'conv/valid_sutun', 'conv', {[c3; 4; 5], c3, 'valid'}, []
    'deconv/satir_sutun', 'deconv', {[1 2 3 4], [1; 2]}, 2
    'deconv/sutun_satir', 'deconv', {[1; 2; 3; 4], [1 2]}, 2
    'cplxpair/ayni_reel', 'cplxpair', {[1+2i 1-1i 1+1i 1-2i 3 2]}, []
    'cplxpair/ayni_reel2', 'cplxpair', {[-1-3i 2 -1+1i -1+3i -1-1i 0.5]}, []
    'cplxpair/sutun', 'cplxpair', {[1+2i; 3; 1-2i]}, []
    'cplxpair/sadece_reel', 'cplxpair', {[3 -1 2 -1]}, []
    'cplxpair/tol_yakin', 'cplxpair', {[1+1i 1-1i*(1+1e-13) 2]}, []
    'cplxpair/sanal', 'cplxpair', {[2i -2i 1i -1i]}, []
    'cplxpair/sifir_sanal', 'cplxpair', {[complex(2, 0) 1+1i 1-1i]}, []
    'polyder/carpim', 'polyder', {[0.1 0.7 0.3], [0.9 0.2 0.11]}, []
    'polyder/carpim_ters', 'polyder', {[0.9 0.2 0.11], [0.1 0.7 0.3]}, []
    'polyder/bolum', 'polyder', {[0.1 0.7 0.3], [0.9 0.2 0.11]}, 2
    'polyder/bolum_ters', 'polyder', {[0.9 0.2 0.11], [0.1 0.7 0.3]}, 2
    'polyder/sutun', 'polyder', {[0.1; 0.7; 0.3]}, []
    'polyfit/tekrar', 'polyfit', {[1 1 1 2], [1 2 3 4], 2}, []
    'polyfit/tekil', 'polyfit', {[1 2 3], [1 2 3], 5}, []
    'polyfit/sutun', 'polyfit', {[1; 2; 3; 4], [2; 1; 3; 5], 1}, []
    'polyval/sutun_p', 'polyval', {[1; 2; 3], [0 1 2]}, []
    'roots/sutun', 'roots', {[1; -3; 2]}, []
    'interp1/spline_sutun', 'interp1', {[1 2 3 4], [1 4 2 5], [1.5; 2.5], 'spline'}, []
    'interp1/makima_sutun', 'interp1', {[1 2 3 4 5], [1 4 2 5 3], [1.5 4.5], 'makima'}, []
    };
L = tablo(L, 'polinom/', T);
end

% ------------------------------------------------------------------------
function L = sec_bicim()
L = {};
T = {
    'sprintf/f_esit1', 'sprintf', {'%.2f|%.2f|%.2f|%.2f', 0.125, 0.375, 2.675, 1.005}
    'sprintf/f_esit0', 'sprintf', {'%.0f|%.0f|%.0f|%.0f|%.0f', 0.5, 1.5, 2.5, 3.5, -2.5}
    'sprintf/f_esit_uzun', 'sprintf', {'%.1f|%.1f|%.3f', 0.25, 0.35, 1.0005}
    'sprintf/e_esit', 'sprintf', {'%.2e|%.0e|%.1e', 1.125, 2.5, 0.25}
    'sprintf/g_esit', 'sprintf', {'%.3g|%.1g|%.2g', 2.0625, 0.25, 1.25}
    'sprintf/f_buyuk', 'sprintf', {'%.20f|%.30e', 0.1, 0.1}
    'sprintf/f_cok_buyuk', 'sprintf', {'%f|%.0f', 1e300, 2^70}
    'sprintf/f_alt_normal', 'sprintf', {'%.20e|%g', 4.9406564584124654e-324, 2.2250738585072014e-308}
    'sprintf/x_neg', 'sprintf', {'%x|%X|%o|%u', -1, -255, -8, -3}
    'sprintf/x_buyuk', 'sprintf', {'%x|%o|%u|%d', 2^53, 2^53, 2^64, 2^64}
    'sprintf/d_buyuk_neg', 'sprintf', {'%d|%i|%u', -2^63, -2^64, -2^31}
    'sprintf/d_1e20', 'sprintf', {'%d|%x', 1e20, 1e20}
    'sprintf/x_kesir', 'sprintf', {'%x|%o|%c|%u', 3.5, 3.5, 3.5, 3.5}
    'sprintf/s_buyuk', 'sprintf', {'%s|%c', 70000, 70000}
    'sprintf/s_neg', 'sprintf', {'%s|%c', -1, -1}
    'sprintf/s_genislik', 'sprintf', {'[%5.1s][%-5s][%+s][%05s]', 'abc', 'ab', 'a', 'b'}
    'sprintf/c_genislik', 'sprintf', {'[%3c][%-3c]', 'a', 'b'}
    'sprintf/d_lg_ch', 'sprintf', {'%d|%s|%f', true, 'A', 'B'}
    'sprintf/bos_bicim', 'sprintf', {'', 1, 2}
    'sprintf/yalniz_bos', 'sprintf', {'%d|%s', [], ''}
    'sprintf/n_yildiz', 'sprintf', {'[%*.*f]', 8, 3, pi}
    'sprintf/yildiz_neg', 'sprintf', {'[%*d]', -5, 7}
    'sprintf/hash', 'sprintf', {'%#x|%#o|%#g|%#.0f', 255, 8, 1, 3}
    'sprintf/bosluk', 'sprintf', {'[% d][% d][% .2f]', 5, -5, 1.5}
    'sprintf/kacis2', 'sprintf', {'\x41\101\a\\%%\q'}
    'sprintf/inf_genislik', 'sprintf', {'[%8.2f][%-8d][%08.3f][%+e]', Inf, -Inf, NaN, Inf}
    'sprintf/lu', 'sprintf', {'%ld|%lu|%hd|%lld', 5, 6, 7, 8}
    'sprintf/bilinmeyen', 'sprintf', {'%k|%d', 1, 2}
    'sprintf/sonda_yuzde', 'sprintf', {'abc%', 1}
    'sprintf/bicim_hucre', 'sprintf', {{'%d'}, 1}
    'num2str/kesir_pozitif', 'num2str', {[1.5 2.25]}
    'num2str/kesir_pozitif_sutun', 'num2str', {[1.5; 22.25]}
    'num2str/kesir_kucuk', 'num2str', {[0.1 0.2]}
    'num2str/negsifir_kesir', 'num2str', {[-0 1.5]}
    'num2str/negsifir', 'num2str', {-0}
    'num2str/nan_kesir', 'num2str', {[NaN 1.5]}
    'num2str/nan_kesir_neg', 'num2str', {[NaN -1.5 Inf]}
    'num2str/tam_nan', 'num2str', {[1 NaN -Inf]}
    'num2str/tam_buyuk', 'num2str', {[1e15 -3]}
    'num2str/tam_cok_buyuk', 'num2str', {[1e20 1]}
    'num2str/kmpl_tam', 'num2str', {[1+2i 3-4i]}
    'num2str/kmpl_tam_sutun', 'num2str', {[1+2i; -30-4i]}
    'num2str/kmpl_kesir', 'num2str', {[1.5+2i -3.25-4i]}
    'num2str/kmpl_skaler', 'num2str', {-1.5 + 0.25i}
    'num2str/kmpl_sifir_sanal', 'num2str', {complex(2, 0)}
    'num2str/kmpl_nan', 'num2str', {complex(NaN, -Inf)}
    'num2str/hassas_kmpl', 'num2str', {pi + 1i * exp(1), 4}
    'num2str/hassas_vektor', 'num2str', {[pi exp(1) -1], 3}
    'num2str/bicim_mat', 'num2str', {[1 2; 3 4], '%5.1f'}
    'num2str/lg', 'num2str', {[true false]}
    'num2str/ch', 'num2str', {'ab'}
    'num2str/bos', 'num2str', {zeros(0, 3)}
    'num2str/nd', 'num2str', {reshape(1:8, 2, 2, 2)}
    'num2str/kucuk_buyuk', 'num2str', {[1e-10 1e10]}
    'int2str/kmpl', 'int2str', {2.5 + 3.5i}
    'int2str/nan', 'int2str', {[NaN 2.5 -Inf]}
    'mat2str/negsifir', 'mat2str', {-0}
    'mat2str/negsifir_kmpl', 'mat2str', {complex(-0, -0)}
    'mat2str/bos00', 'mat2str', {[]}
    'mat2str/bos03', 'mat2str', {zeros(0, 3)}
    'mat2str/bos_ch', 'mat2str', {''}
    'mat2str/bos_lg', 'mat2str', {true(0, 2)}
    'mat2str/sinif', 'mat2str', {[1.5 2], 'class'}
    'mat2str/sinif_lg', 'mat2str', {true, 'class'}
    'mat2str/sinif_ch', 'mat2str', {'ab', 'class'}
    'mat2str/hassas', 'mat2str', {[pi exp(1)], 4}
    'mat2str/hassas_kmpl', 'mat2str', {pi + 1i, 3}
    'mat2str/kmpl_sifir_sanal', 'mat2str', {complex([1 2], 0)}
    'mat2str/kmpl_karisik', 'mat2str', {[1+2i 3]}
    'mat2str/ozel', 'mat2str', {[Inf -Inf NaN 1e20 1e-20]}
    'mat2str/ch_tirnak', 'mat2str', {'it''s'}
    'mat2str/ch_mat', 'mat2str', {['ab'; 'cd']}
    'mat2str/ch_satirsonu', 'mat2str', {['a' char(10) 'b']}
    'mat2str/nd', 'mat2str', {ones(2, 2, 2)}
    };
L = tablo(L, 'bicim/', T);
end

% ------------------------------------------------------------------------
function L = sec_metin()
L = {};
T = {
    'regexp/once_yok_match', 'regexp', {'abc', 'x', 'match', 'once'}, []
    'regexp/once_yok_tokens', 'regexp', {'abc', 'x', 'tokens', 'once'}, []
    'regexp/once_yok_names', 'regexp', {'abc', '(?<a>x)', 'names', 'once'}, []
    'regexp/once_yok_start', 'regexp', {'abc', 'x', 'once'}, []
    'regexp/once_yok_split', 'regexp', {'abc', 'x', 'split', 'once'}, []
    'regexp/once_yok_te', 'regexp', {'abc', '(x)', 'tokenExtents', 'once'}, []
    'regexp/yok_start', 'regexp', {'abc', 'x'}, []
    'regexp/yok_hepsi', 'regexp', {'abc', 'x'}, 6
    'regexp/yok_names', 'regexp', {'abc', '(?<a>x)', 'names'}, []
    'regexp/bos_metin', 'regexp', {'', 'x', 'match'}, []
    'regexp/bos_metin_split', 'regexp', {'', 'x', 'split'}, []
    'regexp/bos_desen', 'regexp', {'abc', ''}, []
    'regexp/esmeyen_grup', 'regexp', {'abc', '(x)?b', 'tokens'}, []
    'regexp/esmeyen_grup_te', 'regexp', {'abc', '(x)?(b)', 'tokenExtents'}, []
    'regexp/esmeyen_grup_once', 'regexp', {'abc', '(x)?b', 'tokens', 'once'}, []
    'regexp/esmeyen_ad', 'regexp', {'ab', '(?<n>x)?b', 'names'}, []
    'regexp/ad_cok', 'regexp', {'a1b2', '(?<h>[a-z])(?<r>\d)', 'names'}, []
    'regexp/grupsuz_tokens', 'regexp', {'abab', 'b', 'tokens'}, []
    'regexp/grupsuz_te', 'regexp', {'abab', 'b', 'tokenExtents'}, []
    'regexp/hucre', 'regexp', {{'ab', 'cd'}, 'b', 'match'}, []
    'regexp/hucre_desen', 'regexp', {{'ab', 'cd'}, {'b', 'c'}, 'start'}, []
    'regexp/hucre_once', 'regexp', {{'ab'; 'cd'}, 'b', 'match', 'once'}, []
    'regexpi/once', 'regexpi', {'aBc', 'b', 'match', 'once'}, []
    'regexprep/yok', 'regexprep', {'abc', 'x', 'y'}, []
    'regexprep/bos_metin', 'regexprep', {'', 'x', 'y'}, []
    'regexprep/bos_eslesme', 'regexprep', {'abc', 'x*', '-'}, []
    'regexprep/bos_eslesme_em', 'regexprep', {'abc', 'x*', '-', 'emptymatch'}, []
    'regexprep/esmeyen_grup', 'regexprep', {'abc', '(x)?b', '[$1]'}, []
    'regexprep/olmayan_grup', 'regexprep', {'abc', 'b', '[$2]'}, []
    'strcmp/bos_1x0', 'strcmp', {'', char(zeros(1, 0))}, []
    'strcmp/bos_sayi', 'strcmp', {'', zeros(1, 0)}, []
    'strcmp/bos_0x1', 'strcmp', {'', char(zeros(0, 1))}, []
    'strcmp/ch_mat', 'strcmp', {['ab'; 'cd'], ['ab'; 'cd']}, []
    'strcmp/hucre_ch_mat', 'strcmp', {{'ab', 'cd'}, ['ab'; 'cd']}, []
    'strcmp/hucre_boyut', 'strcmp', {{'a', 'b'}, {'a'; 'b'}}, []
    'strcmpi/turkce', 'strcmpi', {char([73 305]), char([305 73])}, []
    'strncmp/sifir', 'strncmp', {'abc', 'xyz', 0}, []
    'strncmp/uzun', 'strncmp', {'abc', 'abc', 5}, []
    'strncmp/kisa_esit', 'strncmp', {'ab', 'abc', 2}, []
    'strncmp/kisa_fazla', 'strncmp', {'ab', 'abc', 3}, []
    'strncmp/kesir', 'strncmp', {'abc', 'abd', 2.5}, []
    'strncmp/bos', 'strncmp', {'', '', 1}, []
    'str2double/d_us', 'str2double', {{'1d3', '1D3', '1e3', '1E+3', '1e', 'e3'}}, []
    'str2double/nokta', 'str2double', {{'.5', '5.', '.', '-.5e-1', '+5'}}, []
    'str2double/ozel', 'str2double', {{'Inf', '-inf', 'nan', 'NaN', '+Inf', 'infinity'}}, []
    'str2double/kmpl', 'str2double', {{'i', '-j', '1+i', '2i', '1 + 2i', 'i2', '3*i', '1e2i'}}, []
    'str2double/bosluk', 'str2double', {{' 12 ', '1 2', '1,000.5', '1,00', ',1', ''}}, []
    'str2double/ch_mat', 'str2double', {['12'; '34']}, []
    'str2double/sayi', 'str2double', {5}, []
    'strtrim/hucre_karisik', 'strtrim', {{' a ', char(160), sprintf('\tb\n')}}, []
    'strtrim/nbsp', 'strtrim', {[char(160) 'a' char(160)]}, []
    'deblank/nbsp', 'deblank', {['a' char(160) char(0)]}, []
    'isspace/ozel', 'isspace', {[char(9:13) char(32) char(160) char(133) char(8200) char(12288)]}, []
    'upper/ozel', 'upper', {char([223 255 181 305 105])}, []
    'lower/ozel', 'lower', {char([304 7838 73 931 1025])}, []
    'strsplit/bos', 'strsplit', {''}, []
    'strsplit/sadece_ayrac', 'strsplit', {'  '}, []
    'strjoin/bos', 'strjoin', {{}}, []
    'strjoin/sutun', 'strjoin', {{'a'; 'b'}}, []
    'strrep/bos_desen', 'strrep', {'abc', '', 'x'}, []
    'strrep/hucre', 'strrep', {{'aa', 'ba'}, 'a', 'c'}, []
    'strfind/bos_desen', 'strfind', {'abc', ''}, []
    'strfind/uzun_desen', 'strfind', {'ab', 'abc'}, []
    'strfind/hucre', 'strfind', {{'abab', 'c'}, 'b'}, []
    'strcat/bos', 'strcat', {'', 'a '}, []
    'strcat/sayi', 'strcat', {'a', 66}, []
    'char/bos_hucre', 'char', {{}}, []
    'char/hucre_bos', 'char', {{''}}, []
    'char/sayi_hucre', 'char', {{65, 'b'}}, []
    };
L = tablo(L, 'metin/', T);
end

% ------------------------------------------------------------------------
function L = sec_hata()
L = {};
T = {
    'struct/gecersiz_ad', 'struct', {'1a', 2}
    'struct/tek_arg', 'struct', {'a'}
    'struct/ad_degil', 'struct', {5, 2}
    'struct/bosluklu_ad', 'struct', {'a b', 2}
    'cell2struct/sayi_uyumsuz', 'cell2struct', {{1}, {'a', 'b'}, 1}
    'cell2struct/boyut', 'cell2struct', {{1, 2}, {'a', 'b'}, 3}
    'cell2struct/ad_degil', 'cell2struct', {{1}, {5}, 1}
    'rmfield/struct_degil', 'rmfield', {1, 'a'}
    'getfield/struct_degil', 'getfield', {1, 'a'}
    'fieldnames/sayi', 'fieldnames', {5}
    'orderfields/struct_degil', 'orderfields', {5}
    'cellfun/tur_uyumsuz', 'cellfun', {@transpose, {1, true}}
    'cellfun/tur_uyumsuz_ch', 'cellfun', {@transpose, {1, 'a'}}
    'cellfun/kmpl_karisik', 'cellfun', {@transpose, {1, 1i}}
    'cellfun/hucre_degil', 'cellfun', {@isempty, 5}
    'cellfun/boyut', 'cellfun', {@plus, {1, 2}, {1; 2}}
    'arrayfun/boyut', 'arrayfun', {@plus, [1 2], [1; 2]}
    'arrayfun/tur_uyumsuz', 'arrayfun', {@transpose, {1, 2}}
    'structfun/struct_degil', 'structfun', {@isempty, 5}
    'cell2mat/hucre_degil', 'cell2mat', {5}
    'cell2mat/hucre_icinde_hucre', 'cell2mat', {{{1}, {2}}}
    'cell2mat/boyut', 'cell2mat', {{[1 2], [3; 4]}}
    'num2cell/hucre', 'num2cell', {{1, 2}}
    'contains/sayi', 'contains', {1, 'a'}
    'contains/desen_sayi', 'contains', {'a', 1}
    'startsWith/sayi', 'startsWith', {1, 'a'}
    'strtrim/sayi', 'strtrim', {1}
    'deblank/sayi', 'deblank', {1}
    'upper/sayi', 'upper', {1}
    'strsplit/sayi', 'strsplit', {1}
    'strjoin/ch', 'strjoin', {'abc'}
    'strrep/sayi', 'strrep', {1, 'a', 'b'}
    'strfind/sayi', 'strfind', {1, 'a'}
    'regexp/sayi', 'regexp', {1, 'a'}
    'regexp/hatali_desen', 'regexp', {'abc', '(a'}
    'regexp/hatali_secenek', 'regexp', {'abc', 'a', 'xyz'}
    'regexprep/sayi', 'regexprep', {'a', 'a', 1}
    'cast/bilinmeyen', 'cast', {1, 'foo'}
    'cast/hucre', 'cast', {{1}, 'double'}
    'isa/sayi', 'isa', {1, 5}
    'sprintf/bicim_sayi', 'sprintf', {5}
    'sprintf/struct', 'sprintf', {'%d', struct('a', 1)}
    'num2str/hucre', 'num2str', {{1}}
    'num2str/bicim_sayi', 'num2str', {1, 'x'}
    'mat2str/hucre', 'mat2str', {{1}}
    'int2str/hucre', 'int2str', {{1}}
    'str2double/struct', 'str2double', {struct('a', 1)}
    'interp1/tekrar', 'interp1', {[1 1 2], [1 2 3], 1.5}
    'interp1/az_nokta', 'interp1', {1, 1, 1}
    'interp1/yontem', 'interp1', {[1 2], [1 2], 1.5, 'foo'}
    'interp1/boyut', 'interp1', {[1 2 3], [1 2], 1.5}
    'spline/az', 'spline', {1, 2, 1.5}
    'pchip/boyut', 'pchip', {[1 2 3], [1 2], 1.5}
    'polyfit/boyut', 'polyfit', {[1 2 3], [1 2], 1}
    'polyval/hucre', 'polyval', {{1}, 2}
    'roots/matris', 'roots', {[1 2; 3 4]}
    'conv/matris', 'conv', {[1 2; 3 4], [1 2]}
    'conv/secenek', 'conv', {[1 2], [1 2], 'foo'}
    'deconv/sifir', 'deconv', {[1 2], [0 1]}
    'cross/boyut', 'cross', {[1 2], [3 4]}
    'dot/boyut', 'dot', {[1 2 3], [1 2]}
    'unwrap/hucre', 'unwrap', {{1}}
    };
L = tablo(L, 'hata/', T);
end

% ------------------------------------------------------------------------
function L = sec_karmasik()
% complex products and sums with NaN/Inf parts: which multiplication rule
% prod, cumprod, cumtrapz and trapz use
L = {};
z = [complex(NaN, 1), complex(Inf, -1), complex(0, Inf), complex(NaN, 0), complex(-0, -0), ...
    complex(1, 0), complex(0, 1), complex(Inf, Inf), complex(-Inf, 0), complex(0, -0)];
L = ev(L, 'karmasik/times_dis', 'times', {z.', z});
L = ev(L, 'karmasik/mtimes_dis', 'mtimes', {z.', z});
L = ev(L, 'karmasik/times_reel', 'times', {z.', [0.5 -2 Inf NaN 0 -0]});
L = ev(L, 'karmasik/rdivide_reel', 'rdivide', {z.', [2 -0.5 0 Inf]});
L = ev(L, 'karmasik/rdivide_dis', 'rdivide', {z.', z(1:6)});
for i = 1:5
    for j = 1:5
        if i ~= j
            p = z([i j]);
            id = sprintf('%d_%d', i, j);
            L = ev(L, ['karmasik/prod/' id], 'prod', {p}); %#ok<AGROW>
        end
    end
end
L = ev(L, 'karmasik/prod/234', 'prod', {z([2 3 4])});
L = ev(L, 'karmasik/prod/235', 'prod', {z([2 3 5])});
L = ev(L, 'karmasik/prod/325', 'prod', {z([3 2 5])});
L = ev(L, 'karmasik/prod/523', 'prod', {z([5 2 3])});
L = ev(L, 'karmasik/prod/hepsi', 'prod', {z});
L = ev(L, 'karmasik/prod/omitnan_235', 'prod', {z([2 3 5]), 'omitnan'});
L = ev(L, 'karmasik/prod/sutun', 'prod', {z([2 3 5]).'});
L = ev(L, 'karmasik/prod/mat', 'prod', {[z(2) z(1); z(3) z(4); z(5) z(6)]});
L = ev(L, 'karmasik/cumprod', 'cumprod', {z(1:6)});
L = ev(L, 'karmasik/cumprod_235', 'cumprod', {z([2 3 5])});
S = {[1 2], [3 4], [1 4], [2 3], [1 2 3], [2 3 4], [4 2 3], [1 2 3 4 5], [6 8], [8 9], [6 3]};
for k = 1:numel(S)
    p = z(S{k});
    id = sprintf('%d', S{k});
    L = ev(L, ['karmasik/cumtrapz/' id], 'cumtrapz', {p}); %#ok<AGROW>
    L = ev(L, ['karmasik/trapz/' id], 'trapz', {p}); %#ok<AGROW>
    L = ev(L, ['karmasik/cumsum/' id], 'cumsum', {p}); %#ok<AGROW>
    L = ev(L, ['karmasik/sum/' id], 'sum', {p}); %#ok<AGROW>
end
L = ev(L, 'karmasik/cumtrapz_x', 'cumtrapz', {[0 1 3], z([1 2 3])});
L = ev(L, 'karmasik/trapz_x', 'trapz', {[0 1 3], z([1 2 3])});
L = ev(L, 'karmasik/cumtrapz_kesir', 'cumtrapz', {[0.5 1.5i 2-1i]});
L = ev(L, 'karmasik/mean', 'mean', {z(1:6)});
L = ev(L, 'karmasik/dot', 'dot', {z(1:5), z(6:10)});
L = ev(L, 'karmasik/abs', 'abs', {z});
L = ev(L, 'karmasik/sqrt', 'sqrt', {z});
L = ev(L, 'karmasik/exp', 'exp', {z});
L = ev(L, 'karmasik/log', 'log', {z});
L = ev(L, 'karmasik/power2', 'power', {z, 2});
L = ev(L, 'karmasik/power_yarim', 'power', {z, 0.5});
L = ev(L, 'karmasik/mpower', 'mpower', {z(2), 3});
end

% ------------------------------------------------------------------------
function L = sec_lineer()
L = {};
T = {
    'inv/inf', 'inv', {[Inf 1; 1 1]}, []
    'inv/nan', 'inv', {[NaN 1; 1 1]}, []
    'inv/inf_kosegen', 'inv', {[Inf 0; 0 1]}, []
    'inv/sifir', 'inv', {zeros(2)}, []
    'inv/bos', 'inv', {zeros(0)}, []
    'inv/nd', 'inv', {ones(2, 2, 2)}, []
    'inv/kare_degil', 'inv', {ones(2, 3)}, []
    'rcond/inf', 'rcond', {[Inf 1; 1 1]}, []
    'rcond/nan', 'rcond', {[NaN 1; 1 1]}, []
    'rcond/sifir', 'rcond', {zeros(2)}, []
    'rcond/bos', 'rcond', {zeros(0)}, []
    'det/inf', 'det', {[Inf 1; 1 1]}, []
    'det/nan', 'det', {[NaN 1; 1 1]}, []
    'det/nd', 'det', {ones(2, 2, 2)}, []
    'mldivide/inf', 'mldivide', {[Inf 1; 1 1], [1; 2]}, []
    'mldivide/nan_sag', 'mldivide', {[2 1; 1 3], [NaN; 2]}, []
    'mldivide/nd', 'mldivide', {ones(2, 2, 2), [1; 2]}, []
    'mrdivide/nd', 'mrdivide', {[1 2], ones(2, 2, 2)}, []
    'mtimes/nd', 'mtimes', {ones(2, 2, 2), ones(2, 2)}, []
    'mpower/nd', 'mpower', {ones(2, 2, 2), 2}, []
    'mpower/kare_degil', 'mpower', {ones(2, 3), 2}, []
    'chol/nd', 'chol', {ones(2, 2, 2)}, []
    'chol/inf', 'chol', {[Inf 1; 1 2]}, []
    'chol/nan', 'chol', {[NaN 1; 1 2]}, []
    'lu/nd', 'lu', {ones(2, 2, 2)}, []
    'qr/nd', 'qr', {ones(2, 2, 2)}, []
    'qr/inf', 'qr', {[Inf 1; 1 2]}, []
    'svd/nd', 'svd', {ones(2, 2, 2)}, []
    'svd/inf', 'svd', {[Inf 1; 1 2]}, []
    'svd/nan', 'svd', {[NaN 1; 1 2]}, []
    'eig/nd', 'eig', {ones(2, 2, 2)}, []
    'eig/inf', 'eig', {[Inf 1; 1 2]}, []
    'eig/nan', 'eig', {[NaN 1; 1 2]}, []
    'norm/nd', 'norm', {ones(2, 2, 2)}, []
    'norm/inf', 'norm', {[Inf 1; 1 2]}, []
    'norm/nan', 'norm', {[NaN 1; 1 2]}, []
    'norm/nan_vektor', 'norm', {[NaN Inf 1]}, []
    'norm/nan_vektor_inf', 'norm', {[NaN Inf 1], Inf}, []
    'cond/inf', 'cond', {[Inf 1; 1 2]}, []
    'cond/nan', 'cond', {[NaN 1; 1 2]}, []
    'rank/inf', 'rank', {[Inf 1; 1 2]}, []
    'rank/nan', 'rank', {[NaN 1; 1 2]}, []
    'pinv/inf', 'pinv', {[Inf 1; 1 2]}, []
    'pinv/nan', 'pinv', {[NaN 1; 1 2]}, []
    'null/nan', 'null', {[NaN 1; 1 2]}, []
    'expm/inf', 'expm', {[Inf 1; 1 2]}, []
    'expm/nan', 'expm', {[NaN 1; 1 2]}, []
    'expm/nd', 'expm', {ones(2, 2, 2)}, []
    'kron/nd', 'kron', {ones(2, 2, 2), 1}, []
    'trace/nd', 'trace', {ones(2, 2, 2)}, []
    'trace/kare_degil', 'trace', {ones(2, 3)}, []
    'triu/nd', 'triu', {ones(2, 2, 2)}, []
    'diag/nd', 'diag', {ones(2, 2, 2)}, []
    };
L = tablo(L, 'lineer/', T);
end
