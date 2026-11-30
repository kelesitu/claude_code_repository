function cases = ip_ref_cases_intercon()
%IP_REF_CASES_INTERCON  series, parallel, feedback, lft and connect
%   (name based, with sumblk and analysis points).
rng(404, 'twister');
L = {};

for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['intercon/basic/' tag], @() sec_basic(Ts, tag));
    L = ip_ref_section(L, ['intercon/connect/' tag], @() sec_connect(Ts, tag));
end
cases = [L{:}];
end

function L = sec_basic(Ts, tag)
L = {};
s1 = ip_ref_rss(2, 1, 1, Ts);
s2 = ip_ref_rss(1, 1, 1, Ts);
t1 = ip_ref_rtf(1, 1, 2, Ts);
z1 = ip_ref_rzpk(1, 1, 2, 1, Ts);
objs = {s1, s2, t1, z1};
nm = {'ss', 'ss', 'tf', 'zpk'};
pairs = [1 2; 3 1; 1 3; 3 4; 4 1];
for p = 1:size(pairs, 1)
    a = objs{pairs(p, 1)}; b = objs{pairs(p, 2)};
    pn = sprintf('%s-%s', nm{pairs(p, 1)}, nm{pairs(p, 2)});
    L{end+1} = ip_ref_eval(sprintf('intercon/series/%s/%s', pn, tag), 'series', {a, b}); %#ok<*AGROW>
    L{end+1} = ip_ref_eval(sprintf('intercon/parallel/%s/%s', pn, tag), 'parallel', {a, b});
    L{end+1} = ip_ref_eval(sprintf('intercon/feedback/%s/%s', pn, tag), 'feedback', {a, b});
    L{end+1} = ip_ref_eval(sprintf('intercon/feedback_pos/%s/%s', pn, tag), 'feedback', {a, b, +1});
end
L{end+1} = ip_ref_eval(['intercon/feedback/ss-1/' tag], 'feedback', {s1, 1});
L{end+1} = ip_ref_eval(['intercon/feedback/1-ss/' tag], 'feedback', {1, s1});
L{end+1} = ip_ref_eval(['intercon/feedback/tf-1/' tag], 'feedback', {t1, 1});
L{end+1} = ip_ref_eval(['intercon/feedback/zpk-1/' tag], 'feedback', {z1, 1});

% MIMO
G = ip_ref_rss(3, 2, 2, Ts);
K = ip_ref_rss(2, 2, 2, Ts);
G32 = ip_ref_rss(4, 3, 2, Ts);
K11 = ip_ref_rss(1, 1, 1, Ts);
L{end+1} = ip_ref_eval(['intercon/feedback/mimo/' tag], 'feedback', {G, K});
L{end+1} = ip_ref_eval(['intercon/feedback/feedin_out/' tag], 'feedback', {G32, K11, 2, 3});
L{end+1} = ip_ref_eval(['intercon/feedback/feedin_out_pos/' tag], 'feedback', {G32, K11, 2, 3, +1});
L{end+1} = ip_ref_eval(['intercon/feedback/feedin_vec/' tag], 'feedback', {G32, K, [1 2], [3 1]});
L{end+1} = ip_ref_eval(['intercon/feedback/tf_mimo/' tag], 'feedback', {ip_ref_rtf(2, 2, 1, Ts), ip_ref_rtf(2, 2, 1, Ts)});
L{end+1} = ip_ref_eval(['intercon/series/idx/' tag], 'series', {G32, K, [1 3], [2 1]});
L{end+1} = ip_ref_eval(['intercon/parallel/idx/' tag], 'parallel', {G32, K, 1, 2, 3, 1});
P = ip_ref_rss(4, 3, 3, Ts);
Kl = ip_ref_rss(2, 1, 1, Ts);
L{end+1} = ip_ref_eval(['intercon/lft/default/' tag], 'lft', {P, Kl});
L{end+1} = ip_ref_eval(['intercon/lft/nu_ny/' tag], 'lft', {P, ip_ref_rss(1, 2, 2, Ts), 2, 2});
L{end+1} = ip_ref_eval(['intercon/lft/upper/' tag], 'lft', {Kl, P});
L{end+1} = ip_ref_eval(['intercon/lft/static/' tag], 'lft', {P, 0.5});
end

function L = sec_connect(Ts, tag)
L = {};
% ---- connect (name based) -------------------------------------------
Gn = setio(ip_ref_rss(3, 1, 1, Ts), 'u', 'y');
Kn = setio(ip_ref_rtf(1, 1, 1, Ts), 'e', 'u');
Sn = withTs(sumblk('e = r - y'), Ts);
L{end+1} = ip_ref_eval(['intercon/connect/siso_loop/' tag], 'connect', {Gn, Kn, Sn, 'r', 'y'});
L{end+1} = ip_ref_eval(['intercon/connect/siso_loop_order2/' tag], 'connect', {Sn, Gn, Kn, 'r', 'y'});
L{end+1} = ip_ref_eval(['intercon/connect/multi_out/' tag], 'connect', {Gn, Kn, Sn, 'r', {'y', 'u', 'e'}});
L{end+1} = ip_ref_eval(['intercon/connect/APs/' tag], 'connect', {Gn, Kn, Sn, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(['intercon/connect/APs2/' tag], 'connect', {Gn, Kn, Sn, 'r', 'y', {'u', 'e'}});
X = withTs(AnalysisPoint('X'), Ts);
X.InputName = 'u0'; X.OutputName = 'u';
Kx = setio(Kn, 'e', 'u0');
L{end+1} = ip_ref_eval(['intercon/connect/APblock/' tag], 'connect', {Gn, Kx, Sn, X, 'r', 'y'});
Dn = setio(ip_ref_rss(2, 1, 1, Ts), 'd', 'yd');
S2 = withTs(sumblk('y = yg + yd'), Ts);
Gg = setio(ip_ref_rss(3, 1, 1, Ts), 'u', 'yg');
L{end+1} = ip_ref_eval(['intercon/connect/disturbance/' tag], 'connect', {Gg, Dn, Kn, Sn, S2, {'r', 'd'}, {'y', 'u'}});
% unused block and structurally disconnected states (Simplify)
Wn = setio(ip_ref_rss(2, 1, 1, Ts), 'y', 'w');
L{end+1} = ip_ref_eval(['intercon/connect/unused_output/' tag], 'connect', {Gn, Kn, Sn, Wn, 'r', 'y'});
L{end+1} = ip_ref_eval(['intercon/connect/internal_as_output/' tag], 'connect', {Gn, Kn, Sn, Wn, 'r', {'y', 'w'}});
% MIMO with vector names
Gm = setio(ip_ref_rss(4, 2, 2, Ts), 'u', 'y');
Km = setio(ip_ref_rss(2, 2, 2, Ts), 'e', 'u');
Sm = withTs(sumblk('e = r - y', 2), Ts);
L{end+1} = ip_ref_eval(['intercon/connect/mimo_vector/' tag], 'connect', {Gm, Km, Sm, 'r', 'y'});
L{end+1} = ip_ref_eval(['intercon/connect/mimo_vector_AP/' tag], 'connect', {Gm, Km, Sm, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(['intercon/connect/mimo_partial/' tag], 'connect', {Gm, Km, Sm, 'r(1)', 'y(2)'});
% static blocks only (algebraic loop)
Ks = setio(withTs(ss(2), Ts), 'e', 'u');
Gs = setio(withTs(ss(0.5), Ts), 'u', 'y');
L{end+1} = ip_ref_eval(['intercon/connect/static_loop/' tag], 'connect', {Gs, Ks, Sn, 'r', 'y'});
% zpk and tf blocks
Gz = setio(ip_ref_rzpk(1, 1, 3, 1, Ts), 'u', 'y');
L{end+1} = ip_ref_eval(['intercon/connect/zpk_tf/' tag], 'connect', {Gz, Kn, Sn, 'r', 'y'});
% errors
L{end+1} = ip_ref_eval(['intercon/connect/err_unknown_input/' tag], 'connect', {Gn, Kn, Sn, 'q', 'y'});
end

function s = setio(s, in, out)
s.InputName = in;
s.OutputName = out;
end

function s = withTs(s, Ts)
% static helper blocks get the loop's sample time in discrete cases
if Ts ~= 0
    s.Ts = Ts;
end
end
