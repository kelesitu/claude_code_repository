function C = ip_ref_donustur_list()
%IP_REF_DONUSTUR_LIST  Cases of the converter's test functions
%   (tests/m/conv/cv_*.m): rows of {id, function, inputs, nargout}. Used by
%   ip_ref_cases_donustur (reference data) and ipc_mex_test (MEX files
%   built by ipc_build compared with MATLAB).
C = {
    'temel/1', 'cv_temel', {[1 2 3]}, 2
    'temel/2', 'cv_temel', {[1 2 3], 5}, 2
    'temel/3', 'cv_temel', {0}, 2
    'temel/bos', 'cv_temel', {zeros(1, 0)}, 1
    'temel/cok_cikis', 'cv_temel', {1}, 3
    'temel/girdisiz', 'cv_temel', {}, 1
    'temel/sutun', 'cv_temel', {[4; -1; 2; 7]}, 2
    'hucre/1', 'cv_hucre', {2.5}, 2
    'hucre/metin', 'cv_hucre', {'abc'}, 2
    'anon/1', 'cv_anon', {1.5}, 1
    'anon/2', 'cv_anon', {-2}, 1
    'kontrol/topla', 'cv_kontrol', {'topla', [1 2 3]}, 3
    'kontrol/carp', 'cv_kontrol', {'carp', [2 3]}, 3
    'kontrol/mul', 'cv_kontrol', {'mul', [-2 3]}, 3
    'kontrol/sayi', 'cv_kontrol', {3, [1 2 3 4 5 6 7 8 9 10]}, 3
    'kontrol/diger', 'cv_kontrol', {'xyz', 1}, 3
    'mantik/1', 'cv_mantik', {[3 -1 0 2]}, 1
    'mantik/2', 'cv_mantik', {[-3 -1]}, 1
    'argv/0', 'cv_argv', {}, 1
    'argv/3', 'cv_argv', {1, 2, 3}, 3
    'argv2/1', 'cv_argv2', {4}, 1
    'argv2/2', 'cv_argv2', {4, 6}, 1
    'struct/1', 'cv_struct', {3}, 2
    'metin/1', 'cv_metin', {'abc', 7}, 2
    'metin/2', 'cv_metin', {'Xy', -2}, 2
    'hata/1', 'cv_hata', {1}, 3
    'hata/2', 'cv_hata', {2}, 3
    'hata/3', 'cv_hata', {3}, 3
    'hata/4', 'cv_hata', {4}, 3
    'hata/5', 'cv_hata', {5}, 3
    'hata/6', 'cv_hata', {6}, 3
    'hata/7', 'cv_hata', {7}, 3
    'hata/8', 'cv_hata', {8}, 3
    'kapanis/3', 'cv_kapanis', {3}, 1
    'sayisal/1', 'cv_sayisal', {[0.5; -1.25]}, 2
    'sayisal/f', 'cv_sayisal', {[2; 3]}, 1
    'dongu/4', 'cv_dongu', {4}, 2
    'dongu/1', 'cv_dongu', {1}, 2
    'yokla/1', 'cv_yokla', {1}, 1
    'yokla/2', 'cv_yokla', {2}, 1
    'yokla/3', 'cv_yokla', {3}, 1
    'yokla/4', 'cv_yokla', {4}, 1
    'yokla/5', 'cv_yokla', {5}, 1
    'yokla/6', 'cv_yokla', {6}, 1
    'yokla/7', 'cv_yokla', {7}, 1
    'yokla/8', 'cv_yokla', {8}, 1
    'yokla/9', 'cv_yokla', {9}, 1
    'yokla/10', 'cv_yokla', {10}, 1
    'yokla/11', 'cv_yokla', {11}, 1
    'yokla/12', 'cv_yokla', {12}, 1
    'yokla/13', 'cv_yokla', {13}, 1
    'yokla/14', 'cv_yokla', {14}, 1
    'yokla/15', 'cv_yokla', {15}, 1
    'yokla/16', 'cv_yokla', {16}, 1
    'yokla/17', 'cv_yokla', {17}, 1
    'yokla/18', 'cv_yokla', {18}, 1
    'yokla/19', 'cv_yokla', {19}, 1
    'yokla/20', 'cv_yokla', {20}, 1
    'yokla/21', 'cv_yokla', {21}, 1
    'yokla/22', 'cv_yokla', {22}, 1
    'yokla/23', 'cv_yokla', {23}, 1
    'yokla/24', 'cv_yokla', {24}, 1
    'yokla/25', 'cv_yokla', {25}, 1
    'yokla/26', 'cv_yokla', {26}, 1
    'yokla/27', 'cv_yokla', {27}, 1
    'yokla/28', 'cv_yokla', {28}, 1
    'yokla/29', 'cv_yokla', {29}, 1
    'yokla/30', 'cv_yokla', {30}, 1
    'yokla/31', 'cv_yokla', {31}, 1
    'yokla/32', 'cv_yokla', {32}, 1
    'yokla/33', 'cv_yokla', {33}, 1
    'yokla/34', 'cv_yokla', {34}, 1
    'yokla/35', 'cv_yokla', {35}, 1
    'yokla/36', 'cv_yokla', {36}, 1
    'yokla/37', 'cv_yokla', {37}, 1
    'yokla/38', 'cv_yokla', {38}, 2
    'yokla/39', 'cv_yokla', {39}, 2
    'yokla/40', 'cv_yokla', {40}, 1
    'yokla/41', 'cv_yokla', {41}, 1
    'yokla/42', 'cv_yokla', {42}, 1
    'yokla/43', 'cv_yokla', {43}, 1
    'yokla/44', 'cv_yokla', {44}, 1
    'yokla/45', 'cv_yokla', {45}, 1
    'yokla/46', 'cv_yokla', {46}, 1
    'yokla/47', 'cv_yokla', {47}, 1
    'yokla/48', 'cv_yokla', {48}, 2
    'yokla/49', 'cv_yokla', {49}, 1
    'yokla/50', 'cv_yokla', {50}, 1
    'yokla/51', 'cv_yokla', {51}, 1
    'yokla/52', 'cv_yokla', {52}, 1
    'yokla/53', 'cv_yokla', {53}, 1
    'yokla/54', 'cv_yokla', {54}, 1
    'yokla/55', 'cv_yokla', {55}, 2
    'yokla/56', 'cv_yokla', {56}, 1
    'yokla/57', 'cv_yokla', {57}, 1
    'yokla/58', 'cv_yokla', {58}, 1
    'yokla/59', 'cv_yokla', {59}, 1
    'yokla/60', 'cv_yokla', {60}, 1
    'yokla/61', 'cv_yokla', {61}, 1
    'yokla/62', 'cv_yokla', {62}, 1
    'yokla/63', 'cv_yokla', {63}, 1
    'yokla/fazla_girdi', 'cv_yokla', {1, 2}, 1
    'yokla/fazla_cikti', 'cv_yokla', {1}, 3
    'yokla3/1', 'cv_yokla3', {1}, 2
    'yokla3/2', 'cv_yokla3', {2}, 2
    'yokla3/3', 'cv_yokla3', {3}, 2
    'yokla3/4', 'cv_yokla3', {4}, 2
    'yokla3/5', 'cv_yokla3', {5}, 2
    'yokla3/6', 'cv_yokla3', {6}, 2
    'yokla3/7', 'cv_yokla3', {7}, 2
    'yokla3/8', 'cv_yokla3', {8}, 2
    'yokla3/9', 'cv_yokla3', {9}, 2
    'yokla3/10', 'cv_yokla3', {10}, 2
    'yokla3/11', 'cv_yokla3', {11}, 2
    'yokla3/12', 'cv_yokla3', {12}, 2
    'yokla3/13', 'cv_yokla3', {13}, 2
    'yokla3/14', 'cv_yokla3', {14}, 2
    'yokla3/15', 'cv_yokla3', {15}, 2
    'yokla3/16', 'cv_yokla3', {16}, 2
    'deopt/5', 'cv_deopt', {5}, 1
    'deopt/2', 'cv_deopt', {2}, 1
    'dilim/4', 'cv_dilim', {4}, 1
    'dilim/2', 'cv_dilim', {2}, 1
    'ewfn/5', 'cv_ewfn', {5}, 1
    'ewfn/1', 'cv_ewfn', {1}, 1
    'skaler/4', 'cv_skaler', {4}, 1
    'skaler/2', 'cv_skaler', {2}, 1
    'aralik/4', 'cv_aralik', {4}, 1
    'aralik/6', 'cv_aralik', {6}, 1
    'ewmat/5', 'cv_ewmat', {5}, 1
    'ewmat/2', 'cv_ewmat', {2}, 1
    'gorunum/5', 'cv_gorunum', {5}, 1
    'gorunum/2', 'cv_gorunum', {2}, 1
    'secenek/5', 'cv_secenek', {5}, 1
    'secenek/2', 'cv_secenek', {2}, 1
    'sinif/5', 'cv_sinif', {5}, 1
    'sinif/2', 'cv_sinif', {2}, 1
    'ewsum/5', 'cv_ewsum', {5}, 1
    'ewsum/2', 'cv_ewsum', {2}, 1
    'optset/5', 'cv_optset', {5}, 1
    'optset/2', 'cv_optset', {2}, 1
    };
end
