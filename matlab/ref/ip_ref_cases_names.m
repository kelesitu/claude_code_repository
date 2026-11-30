function cases = ip_ref_cases_names()
%IP_REF_CASES_NAMES  InputName / OutputName assignment (vector expansion)
%   and how names propagate through operations.
rng(808, 'twister');
L = {};
L = ip_ref_section(L, 'names/all', @sec_all);
cases = [L{:}];
end

function L = sec_all()
L = {};
G22 = ip_ref_rss(3, 2, 2, 0);
L{end+1} = ip_ref_eval('names/set/vector_expand', 'setnames', {G22, 'u', 'y'}); %#ok<*AGROW>
L{end+1} = ip_ref_eval('names/set/cell', 'setnames', {G22, {'a'; 'b'}, {'c'; 'd'}});
L{end+1} = ip_ref_eval('names/set/row_cell', 'setnames', {G22, {'a', 'b'}, []});
L{end+1} = ip_ref_eval('names/set/err_count', 'setnames', {G22, {'a'; 'b'; 'c'}, []});
L{end+1} = ip_ref_eval('names/set/tf', 'setnames', {ip_ref_rtf(2, 1, 1, 0), 'w', 'z'});
L{end+1} = ip_ref_eval('names/set/zpk', 'setnames', {ip_ref_rzpk(1, 2, 2, 1, 0), 'w', 'z'});
L{end+1} = ip_ref_eval('names/set/vector_index_names', 'setnames', {G22, {'u(1)'; 'u(2)'}, []});

G1 = setio(ip_ref_rss(2, 1, 1, 0), 'u1', 'y1');
G2 = setio(ip_ref_rss(2, 1, 1, 0), 'y1', 'y2');
G3 = setio(ip_ref_rss(2, 1, 1, 0), 'u1', 'y1');
G4 = setio(ip_ref_rss(1, 1, 1, 0), 'v', 'w');
T1 = setio(ip_ref_rtf(1, 1, 2, 0), 'y1', 'y2');
M = setio(ip_ref_rss(3, 2, 2, 0), 'u', 'y');
L{end+1} = ip_ref_eval('names/prop/mtimes', 'mtimes', {G2, G1});
L{end+1} = ip_ref_eval('names/prop/mtimes_tf_ss', 'mtimes', {T1, G1});
L{end+1} = ip_ref_eval('names/prop/series', 'series', {G1, G2});
L{end+1} = ip_ref_eval('names/prop/plus_same', 'plus', {G1, G3});
L{end+1} = ip_ref_eval('names/prop/plus_diff', 'plus', {G1, G4});
L{end+1} = ip_ref_eval('names/prop/parallel', 'parallel', {G1, G3});
L{end+1} = ip_ref_eval('names/prop/feedback', 'feedback', {G1, G4});
L{end+1} = ip_ref_eval('names/prop/append', 'append', {G1, G4});
L{end+1} = ip_ref_eval('names/prop/horzcat', 'horzcat', {G1, G4});
L{end+1} = ip_ref_eval('names/prop/vertcat', 'vertcat', {G1, G4});
L{end+1} = ip_ref_eval('names/prop/inv', 'inv', {G1});
L{end+1} = ip_ref_eval('names/prop/uminus', 'uminus', {G1});
L{end+1} = ip_ref_eval('names/prop/scalar_times', 'mtimes', {2, G1});
L{end+1} = ip_ref_eval('names/prop/index', 'index', {M, 2, ':'});
L{end+1} = ip_ref_eval('names/prop/convert_tf', 'tf', {G1});
L{end+1} = ip_ref_eval('names/prop/convert_zpk', 'zpk', {M});
L{end+1} = ip_ref_eval('names/prop/convert_ss', 'ss', {T1});
L{end+1} = ip_ref_eval('names/prop/minreal', 'minreal', {G1});
L{end+1} = ip_ref_eval('names/prop/lft', 'lft', {M, setio(ss(0.5), 'y(2)', 'u(2)')});
end

function s = setio(s, in, out)
s.InputName = in;
s.OutputName = out;
end
