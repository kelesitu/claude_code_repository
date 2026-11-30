function cases = ip_ref_cases_descriptor()
%IP_REF_CASES_DESCRIPTOR  Descriptor (dss) models and improper tf/zpk/genss:
%   construction, conversion, arithmetic, interconnection, genss, minreal.
rng(909, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['descriptor/construct/' tag], @() sec_construct(Ts, tag));
    L = ip_ref_section(L, ['descriptor/convert/' tag], @() sec_convert(Ts, tag));
    L = ip_ref_section(L, ['descriptor/arith/' tag], @() sec_arith(Ts, tag));
    L = ip_ref_section(L, ['descriptor/intercon/' tag], @() sec_intercon(Ts, tag));
    L = ip_ref_section(L, ['descriptor/gen/' tag], @() sec_gen(Ts, tag));
    L = ip_ref_section(L, ['descriptor/minreal/' tag], @() sec_minreal(Ts, tag));
end
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_construct(Ts, tag)
L = {};
[A, B, C, D] = ip_ref_rabcd(3, 2, 2, Ts);
En = randn(3) + 3 * eye(3);
L{end+1} = ip_ref_eval(['descriptor/dss/E_nonsingular/' tag], 'dss', tsargs({A, B, C, D, En}, Ts)); %#ok<*AGROW>
L{end+1} = ip_ref_eval(['descriptor/dss/E_identity/' tag], 'dss', tsargs({A, B, C, D, eye(3)}, Ts));
Ez = diag([1 1 0]);
L{end+1} = ip_ref_eval(['descriptor/dss/E_singular_diag/' tag], 'dss', tsargs({A, B, C, D, Ez}, Ts));
L{end+1} = ip_ref_eval(['descriptor/dss/index1/' tag], 'deal', {ip_ref_rdss(2, 1, 1, 1, Ts, 'zero')});
L{end+1} = ip_ref_eval(['descriptor/dss/improper/' tag], 'deal', {ip_ref_rdss(2, 2, 1, 1, Ts)});
L{end+1} = ip_ref_eval(['descriptor/dss/improper_mimo/' tag], 'deal', {ip_ref_rdss(3, 3, 2, 2, Ts)});
% ss(A,B,C,D,'E',E) property syntax
L{end+1} = ip_ref_eval(['descriptor/dss/prop_syntax/' tag], 'ss', tsargs({A, B, C, D}, Ts, {'E', En}));
end

% ------------------------------------------------------------------------
function L = sec_convert(Ts, tag)
L = {};
if Ts == 0
    s = tf('s');
else
    s = tf('z', Ts);
end
% improper tf: PD, lead with a free zero, higher relative degree
Tpd = 2 + 0.5 * s;
T1 = (s^2 + 2 * s + 3) / (s + 2);
T2 = (s^3 + s + 1) / (s + 0.5);
T3 = (2 * s^2 + 1) / (s^2 + 0.3 * s + 1) * s;
Tm = [Tpd, 1 / (s + 1); s + 1, T1];
objs = {Tpd, T1, T2, T3, Tm};
nm = {'pd', 'deg1', 'deg2', 'biprop_times_s', 'mimo'};
for i = 1:numel(objs)
    L{end+1} = ip_ref_eval(sprintf('descriptor/tf2ss/%s/%s', nm{i}, tag), 'ss', {objs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/tf2zpk/%s/%s', nm{i}, tag), 'zpk', {objs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/isproper/tf_%s/%s', nm{i}, tag), 'isproper', {objs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/order/tf_%s/%s', nm{i}, tag), 'order', {objs{i}});
end
Zi = zpk(zpk(T2));
L{end+1} = ip_ref_eval(['descriptor/zpk2ss/deg2/' tag], 'ss', {Zi});
L{end+1} = ip_ref_eval(['descriptor/zpk2tf/deg2/' tag], 'tf', {Zi});
L{end+1} = ip_ref_eval(['descriptor/order/zpk_deg2/' tag], 'order', {Zi});
Di = ip_ref_rdss(2, 2, 1, 1, Ts);
Dz = ip_ref_rdss(2, 1, 1, 1, Ts, 'zero');
[A, B, C, D] = ip_ref_rabcd(3, 1, 1, Ts);
Dn = dss(A, B, C, D, randn(3) + 3 * eye(3), Ts);
dobjs = {Di, Dz, Dn};
dnm = {'improper', 'index1', 'E_nonsingular'};
for i = 1:3
    L{end+1} = ip_ref_eval(sprintf('descriptor/dss2tf/%s/%s', dnm{i}, tag), 'tf', {dobjs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/dss2zpk/%s/%s', dnm{i}, tag), 'zpk', {dobjs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/ss_of_dss/%s/%s', dnm{i}, tag), 'ss', {dobjs{i}});
    L{end+1} = ip_ref_eval(sprintf('descriptor/isproper/dss_%s/%s', dnm{i}, tag), 'isproper', {dobjs{i}});
end
L{end+1} = ip_ref_eval(['descriptor/ssdata/improper/' tag], 'ssdata', {Di}, 5);
L{end+1} = ip_ref_eval(['descriptor/dssdata/improper/' tag], 'dssdata', {Di}, 6);
L{end+1} = ip_ref_eval(['descriptor/ssdata/E_nonsingular/' tag], 'ssdata', {Dn}, 5);
end

% ------------------------------------------------------------------------
function L = sec_arith(Ts, tag)
L = {};
if Ts == 0
    s = tf('s');
else
    s = tf('z', Ts);
end
d1 = ip_ref_rdss(2, 2, 1, 1, Ts);           % improper
d2 = ip_ref_rdss(2, 1, 1, 1, Ts, 'zero');   % index 1
s1 = ip_ref_rss(2, 1, 1, Ts);
t1 = (s^2 + 2 * s + 3) / (s + 2);
z1 = zpk(t1);
M = ip_ref_rss(3, 2, 2, Ts);
objs = {d1, d2, s1, t1, z1};
nm = {'dss', 'dss1', 'ss', 'tfimp', 'zpkimp'};
pairs = [1 3; 3 1; 1 2; 4 3; 4 4; 5 4; 3 5; 1 4];
for p = 1:size(pairs, 1)
    a = objs{pairs(p, 1)}; b = objs{pairs(p, 2)};
    pn = sprintf('%s-%s', nm{pairs(p, 1)}, nm{pairs(p, 2)});
    L{end+1} = ip_ref_eval(sprintf('descriptor/plus/%s/%s', pn, tag), 'plus', {a, b});
    L{end+1} = ip_ref_eval(sprintf('descriptor/mtimes/%s/%s', pn, tag), 'mtimes', {a, b});
end
L{end+1} = ip_ref_eval(['descriptor/minus/dss-ss/' tag], 'minus', {d1, s1});
L{end+1} = ip_ref_eval(['descriptor/uminus/dss/' tag], 'uminus', {d1});
L{end+1} = ip_ref_eval(['descriptor/inv/dss/' tag], 'inv', {d1});
L{end+1} = ip_ref_eval(['descriptor/inv/tfimp/' tag], 'inv', {t1});
L{end+1} = ip_ref_eval(['descriptor/mpower/dss_2/' tag], 'mpower', {d1, 2});
L{end+1} = ip_ref_eval(['descriptor/mpower/dss_m1/' tag], 'mpower', {d1, -1});
L{end+1} = ip_ref_eval(['descriptor/mtimes/double-dss/' tag], 'mtimes', {2.5, d1});
L{end+1} = ip_ref_eval(['descriptor/horzcat/dss-ss/' tag], 'horzcat', {d1, s1});
L{end+1} = ip_ref_eval(['descriptor/vertcat/ss-dss/' tag], 'vertcat', {s1, d1});
L{end+1} = ip_ref_eval(['descriptor/append/dss-ss/' tag], 'append', {d1, s1});
L{end+1} = ip_ref_eval(['descriptor/plus/siso_dss-mimo/' tag], 'plus', {d1, M});
L{end+1} = ip_ref_eval(['descriptor/mtimes/siso_dss-mimo/' tag], 'mtimes', {d1, M});
Dm = ip_ref_rdss(3, 2, 2, 3, Ts);
L{end+1} = ip_ref_eval(['descriptor/index/dss_21/' tag], 'index', {Dm, 2, [1 3]});
end

% ------------------------------------------------------------------------
function L = sec_intercon(Ts, tag)
L = {};
if Ts == 0
    s = tf('s');
else
    s = tf('z', Ts);
end
G = setio(ip_ref_rss(3, 1, 1, Ts, struct('D0', true)), 'u', 'y');
Kpd = setio(1.5 + 0.4 * s, 'e', 'u');
Kz = setio(zpk(Kpd), 'e', 'u');
Kd = setio(ip_ref_rdss(1, 2, 1, 1, Ts), 'e', 'u');
S = withTs(sumblk('e = r - y'), Ts);
L{end+1} = ip_ref_eval(['descriptor/feedback/ss_pd/' tag], 'feedback', {G, Kpd});
L{end+1} = ip_ref_eval(['descriptor/feedback/ss_dss/' tag], 'feedback', {G, Kd});
L{end+1} = ip_ref_eval(['descriptor/series/pd_ss/' tag], 'series', {Kpd, G});
L{end+1} = ip_ref_eval(['descriptor/parallel/dss_ss/' tag], 'parallel', {Kd, G});
P = ip_ref_rss(4, 2, 2, Ts, struct('D0', true));
L{end+1} = ip_ref_eval(['descriptor/lft/ss_pd/' tag], 'lft', {P, Kpd});
L{end+1} = ip_ref_eval(['descriptor/connect/pd_tf/' tag], 'connect', {G, Kpd, S, 'r', {'y', 'u'}});
L{end+1} = ip_ref_eval(['descriptor/connect/pd_zpk/' tag], 'connect', {G, Kz, S, 'r', 'y'});
L{end+1} = ip_ref_eval(['descriptor/connect/dss_block/' tag], 'connect', {G, Kd, S, 'r', 'y'});
end

% ------------------------------------------------------------------------
function L = sec_gen(Ts, tag)
L = {};
if Ts == 0
    s = tf('s');
else
    s = tf('z', Ts);
end
Dg = genss(ip_ref_rdss(2, 2, 1, 1, Ts));
L{end+1} = ip_ref_eval(['descriptor/genss_of_dss/getprop_A/' tag], 'getprop', {Dg, 'A'});
L{end+1} = ip_ref_eval(['descriptor/genss_of_dss/getprop_E/' tag], 'getprop', {Dg, 'E'});
L{end+1} = ip_ref_eval(['descriptor/genss_of_dss/getValue/' tag], 'getValue', {Dg});
G = setio(ip_ref_rss(3, 1, 1, Ts, struct('D0', true)), 'u', 'y');
K = withTs(tunableGain('K', 1, 1), Ts);
K.InputName = 'e'; K.OutputName = 'v'; K.Gain.Value = 0.7;
Wpd = setio(1 + 0.3 * s, 'v', 'u');          % improper block after the gain
S = withTs(sumblk('e = r - y'), Ts);
L{end+1} = ip_ref_eval(['descriptor/genss/connect_tunable_pd/' tag], 'connect', ...
    {G, K, Wpd, S, 'r', {'y', 'u'}, 'u'});
T = connect(G, K, Wpd, S, 'r', {'y', 'u'}, 'u');
L{end+1} = ip_ref_eval(['descriptor/genss/getValue/' tag], 'getValue', {T});
L{end+1} = ip_ref_eval(['descriptor/genss/getprop_A/' tag], 'getprop', {T, 'A'});
L{end+1} = ip_ref_eval(['descriptor/genss/getprop_E/' tag], 'getprop', {T, 'E'});
L{end+1} = ip_ref_eval(['descriptor/genss/setBlockValue/' tag], 'setBlockValue', {T, 'K', 1.4});
try
    d = ultidyn('delta', [1 1]);
    if Ts ~= 0
        d.Ts = Ts;
    end
    L{end+1} = ip_ref_eval(['descriptor/uss/improper_weight/' tag], 'mtimes', ...
        {G, 1 + (0.1 + 0.2 * s) * d});
catch err
    L{end+1} = ip_ref_fail(['descriptor/uss/improper_weight/' tag], err);
end
end

% ------------------------------------------------------------------------
function L = sec_minreal(Ts, tag)
L = {};
if Ts == 0
    s = tf('s'); pc = -1;
else
    s = tf('z', Ts); pc = 0.5;
end
Ti = (s - pc) * (s^2 + 1) / ((s - pc) * (s + 2 * (Ts == 0) - 0.3 * (Ts ~= 0)));
L{end+1} = ip_ref_eval(['descriptor/minreal/tfimp_cancel/' tag], 'minreal', {Ti});
L{end+1} = ip_ref_eval(['descriptor/minreal/zpkimp_cancel/' tag], 'minreal', {zpk(Ti)});
L{end+1} = ip_ref_eval(['descriptor/minreal/ss_of_tfimp/' tag], 'minreal', {ss(Ti)});
Di = ip_ref_rdss(2, 2, 1, 1, Ts);
L{end+1} = ip_ref_eval(['descriptor/minreal/dss_minimal/' tag], 'minreal', {Di});
% descriptor with an extra uncontrollable finite mode
[A, B, C, D] = dssdata(Di);
E = Di.E;
A2 = blkdiag(A, -0.7 * (Ts == 0) + 0.4 * (Ts ~= 0));
E2 = blkdiag(E, 1);
B2 = [B; 0];
C2 = [C, 1];
L{end+1} = ip_ref_eval(['descriptor/minreal/dss_unctrb/' tag], 'minreal', ...
    {dss(A2, B2, C2, D, E2, Ts)});
L{end+1} = ip_ref_eval(['descriptor/sminreal/dss_unctrb/' tag], 'sminreal', ...
    {dss(A2, B2, C2, D, E2, Ts)});
L{end+1} = ip_ref_eval(['descriptor/order/dss_unctrb/' tag], 'order', {dss(A2, B2, C2, D, E2, Ts)});
end

% ------------------------------------------------------------------------
function c = tsargs(c, Ts, extra)
% append the sample time (discrete) and optional property/value pairs
if Ts ~= 0
    c{end+1} = Ts;
end
if nargin > 2
    c = [c, extra];
end
end

function s = setio(s, in, out)
s.InputName = in;
s.OutputName = out;
end

function s = withTs(s, Ts)
if Ts ~= 0
    s.Ts = Ts;
end
end
