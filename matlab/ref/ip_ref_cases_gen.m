function cases = ip_ref_cases_gen()
%IP_REF_CASES_GEN  Generalized and uncertain models: genss from connect
%   with tunableGain / AnalysisPoint, block values, genmat matrices,
%   ultidyn and uss, class precedence with blocks.
rng(505, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['gen/siso_loop/' tag], @() sec_siso(Ts, tag));
    L = ip_ref_section(L, ['gen/mimo_loop/' tag], @() sec_mimo(Ts, tag));
    L = ip_ref_section(L, ['gen/precedence/' tag], @() sec_prec(Ts, tag));
end
L = ip_ref_section(L, 'gen/genss_numeric', @sec_genss_numeric);
L = ip_ref_section(L, 'gen/uss', @sec_uss);
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_siso(Ts, tag)
% SISO loop with a tunable gain
L = {};
G = setio(ip_ref_rss(3, 1, 1, Ts), 'u', 'y');
K = withTs(tunableGain('K', 1, 1), Ts);
K.InputName = 'e'; K.OutputName = 'u';
K.Gain.Value = 1.7;
S = withTs(sumblk('e = r - y'), Ts);
T = connect(G, K, S, 'r', 'y');
L{end+1} = ip_ref_eval(['gen/connect/tunable_siso/' tag], 'connect', {G, K, S, 'r', 'y'});
L{end+1} = ip_ref_eval(['gen/connect/tunable_siso_AP/' tag], 'connect', {G, K, S, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(['gen/getValue/T/' tag], 'getValue', {T});
L{end+1} = ip_ref_eval(['gen/setBlockValue/T/' tag], 'setBlockValue', {T, 'K', -0.4});
L{end+1} = ip_ref_eval(['gen/setgain/T/' tag], 'setgain', {T, 'K', 3.2});
L{end+1} = ip_ref_eval(['gen/getBlockValue/T/' tag], 'getBlockValue', {T, 'K'});
f = {'A', 'B', 'C', 'D'};
for i = 1:4
    L{end+1} = ip_ref_eval(['gen/getprop/T_' f{i} '/' tag], 'getprop', {T, f{i}});
end
L{end+1} = ip_ref_eval(['gen/ss_of_genss/' tag], 'ss', {T});
L{end+1} = ip_ref_eval(['gen/getLFTModel/T/' tag], 'getLFTModel', {T}, 2);

% the three ways x enters (as in the user's code)
Kx = K; Kx.Gain.Value = 0.9;
L{end+1} = ip_ref_eval(['gen/xpath_a/connect_new_value/' tag], 'connect', {G, Kx, S, 'r', 'y'});
L{end+1} = ip_ref_eval(['gen/xpath_b/setBlockValue/' tag], 'setBlockValue', {T, 'K', 0.9});
Gx = G; Gx.A(1, 1) = Gx.A(1, 1) - 0.9;
L{end+1} = ip_ref_eval(['gen/xpath_c/matrix_then_connect/' tag], 'connect', {Gx, K, S, 'r', 'y'});
end

% ------------------------------------------------------------------------
function L = sec_mimo(Ts, tag)
% MIMO loop: 2x2 tunable gain, two scalar gains, 2-channel analysis point
L = {};
Gm = setio(ip_ref_rss(4, 2, 2, Ts), 'u', 'y');
Km = withTs(tunableGain('Km', 2, 2), Ts);
Km.Gain.Value = [1 0.2; -0.3 0.8];
Km.InputName = 'e'; Km.OutputName = 'u';
Sm = withTs(sumblk('e = r - y', 2), Ts);
Tm = connect(Gm, Km, Sm, 'r', 'y', 'u');
L{end+1} = ip_ref_eval(['gen/connect/tunable_mimo_AP/' tag], 'connect', {Gm, Km, Sm, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(['gen/getValue/Tm/' tag], 'getValue', {Tm});
L{end+1} = ip_ref_eval(['gen/setBlockValue/Tm/' tag], 'setBlockValue', {Tm, 'Km', [0.5 0; 0 0.5]});
L{end+1} = ip_ref_eval(['gen/getprop/Tm_A/' tag], 'getprop', {Tm, 'A'});
K1 = withTs(tunableGain('K1', 1, 1), Ts);
K1.InputName = 'e(1)'; K1.OutputName = 'u(1)'; K1.Gain.Value = 1.1;
K2 = withTs(tunableGain('K2', 1, 1), Ts);
K2.InputName = 'e(2)'; K2.OutputName = 'u(2)'; K2.Gain.Value = 0.6;
L{end+1} = ip_ref_eval(['gen/connect/two_gains/' tag], 'connect', {Gm, K1, K2, Sm, 'r', 'y'});
APm = withTs(AnalysisPoint('U', 2), Ts);
APm.InputName = 'u0'; APm.OutputName = 'u';
Km0 = Km; Km0.OutputName = 'u0';
L{end+1} = ip_ref_eval(['gen/connect/AP_block_2ch/' tag], 'connect', {Gm, Km0, Sm, APm, 'r', 'y'});
end

% ------------------------------------------------------------------------
function L = sec_prec(Ts, tag)
% class precedence with blocks
L = {};
s1 = ip_ref_rss(2, 1, 1, Ts);
t1 = ip_ref_rtf(1, 1, 2, Ts);
z1 = ip_ref_rzpk(1, 1, 2, 1, Ts);
Kb = withTs(tunableGain('Kb', 1, 1), Ts);
Xb = withTs(AnalysisPoint('Xb'), Ts);
L{end+1} = ip_ref_eval(['gen/prec/ss_times_tunable/' tag], 'mtimes', {s1, Kb});
L{end+1} = ip_ref_eval(['gen/prec/tf_times_tunable/' tag], 'mtimes', {t1, Kb});
L{end+1} = ip_ref_eval(['gen/prec/zpk_plus_tunable/' tag], 'plus', {z1, Kb});
L{end+1} = ip_ref_eval(['gen/prec/tunable_plus_double/' tag], 'plus', {Kb, 1});
L{end+1} = ip_ref_eval(['gen/prec/AP_times_ss/' tag], 'mtimes', {Xb, s1});
L{end+1} = ip_ref_eval(['gen/prec/feedback_ss_tunable/' tag], 'feedback', {s1, Kb});
end

% ------------------------------------------------------------------------
function L = sec_genss_numeric()
% genss(ss(A,B,C,D)); note: genss(A,B,C,D) is not valid syntax in R2019b
L = {};
[A, B, C, D] = ip_ref_rabcd(3, 2, 2, 0);
Tn = genss(ss(A, B, C, D));
L{end+1} = ip_ref_eval('gen/genss_numeric/getprop_A', 'getprop', {Tn, 'A'});
L{end+1} = ip_ref_eval('gen/genss_numeric/getValue', 'getValue', {Tn});
L{end+1} = ip_ref_eval('gen/genss_numeric/plus_ss', 'plus', {Tn, ss(A, B, C, D)});
L{end+1} = ip_ref_eval('gen/genss_numeric/ss_of', 'ss', {Tn});
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    K = withTs(tunableGain('K', 1, 1), Ts);
    K.InputName = 'e'; K.OutputName = 'u'; K.Gain.Value = 0.8;
    S = withTs(sumblk('e = r - y'), Ts);
    % plant given as genss(ss(...)), ss, tf or zpk, closed with connect
    Gg = setio(genss(ip_ref_rss(3, 1, 1, Ts)), 'u', 'y');
    Gt = setio(ip_ref_rtf(1, 1, 3, Ts, struct('monic', false)), 'u', 'y');
    Gz = setio(ip_ref_rzpk(1, 1, 3, 1, Ts), 'u', 'y');
    Gs = setio(ip_ref_rss(3, 1, 1, Ts), 'u', 'y');
    plants = {Gg, Gt, Gz, Gs};
    pn = {'genss', 'tf', 'zpk', 'ss'};
    for i = 1:4
        id = sprintf('gen/plant_%s/%s', pn{i}, tag);
        L{end+1} = ip_ref_eval([id '/connect'], 'connect', {plants{i}, K, S, 'r', 'y'}); %#ok<*AGROW>
        T = connect(plants{i}, K, S, 'r', 'y');
        L{end+1} = ip_ref_eval([id '/getprop_A'], 'getprop', {T, 'A'});
        L{end+1} = ip_ref_eval([id '/setBlockValue'], 'setBlockValue', {T, 'K', 1.3});
    end
    % tf controller block (no tunable part) closing a genss(ss) plant
    Kt = setio(ip_ref_rtf(1, 1, 1, Ts), 'e', 'u');
    L{end+1} = ip_ref_eval(['gen/plant_genss_tfK/' tag], 'connect', {Gg, Kt, S, 'r', 'y'});
end
end

% ------------------------------------------------------------------------
function L = sec_uss()
% ultidyn and uss
L = {};
G = setio(ip_ref_rss(3, 1, 1, 0), 'u', 'y');
d = ultidyn('delta', [1 1]);
W = tf([1 0.2], [0.1 1]);
Wd = W * d;
Gp = G * (1 + Wd);
L{end+1} = ip_ref_eval('gen/uss/W_times_delta', 'mtimes', {W, d});
L{end+1} = ip_ref_eval('gen/uss/one_plus', 'plus', {1, Wd});
L{end+1} = ip_ref_eval('gen/uss/G_times', 'mtimes', {G, 1 + Wd});
L{end+1} = ip_ref_eval('gen/uss/nominal', 'nominal', {Gp});
L{end+1} = ip_ref_eval('gen/uss/lftdata', 'lftdata', {Gp}, 3);
L{end+1} = ip_ref_eval('gen/uss/getLFTModel', 'getLFTModel', {Gp}, 2);
L{end+1} = ip_ref_eval('gen/uss/blkdiag_same_name', 'blkdiag', {d, d});
L{end+1} = ip_ref_eval('gen/uss/blkdiag_same_name_new_object', 'blkdiag', ...
    {d, ultidyn('delta', [1 1])});
L{end+1} = ip_ref_eval('gen/uss/blkdiag_two_names', 'blkdiag', ...
    {ultidyn('d1', [1 1]), ultidyn('d2', [1 1])});
Dm = blkdiag(ultidyn('d1', [1 1]), ultidyn('d2', [1 1]));
Gm2 = ip_ref_rss(3, 2, 2, 0);
L{end+1} = ip_ref_eval('gen/uss/mimo_input_unc', 'mtimes', {Gm2, eye(2) + 0.3 * Dm});
% uss in a loop, with a tunable gain and an analysis point
Gp = setio(Gp, 'u', 'y');
K = tunableGain('K', 1, 1);
K.InputName = 'e'; K.OutputName = 'u'; K.Gain.Value = 1.2;
S = sumblk('e = r - y');
L{end+1} = ip_ref_eval('gen/uss/connect_uss_only', 'connect', ...
    {Gp, setio(tf(2, [1 1]), 'e', 'u'), S, 'r', 'y'});
L{end+1} = ip_ref_eval('gen/uss/connect_uss_tunable_AP', 'connect', {Gp, K, S, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval('gen/prec/uss_times_tunable', 'mtimes', {Gp, tunableGain('Kq', 1, 1)});
L{end+1} = ip_ref_eval('gen/prec/uss_plus_ss', 'plus', {Gp, ip_ref_rss(2, 1, 1, 0)});
L{end+1} = ip_ref_eval('gen/prec/ss_times_ultidyn', 'mtimes', {ip_ref_rss(2, 1, 1, 0), d});
end

% ------------------------------------------------------------------------
function s = setio(s, in, out)
s.InputName = in;
s.OutputName = out;
end

function s = withTs(s, Ts)
if Ts ~= 0
    s.Ts = Ts;
end
end
