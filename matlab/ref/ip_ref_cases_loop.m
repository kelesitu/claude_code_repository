function cases = ip_ref_cases_loop()
%IP_REF_CASES_LOOP  Faz0b: analysis-point queries and block values.
%   getLoopTransfer getIOTransfer getSensitivity getCompSensitivity
%   getBlockValue setBlockValue getValue setValue
rng(3105, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['loop/siso/' tag], @() sec_siso(tag, Ts));
    L = ip_ref_section(L, ['loop/mimo/' tag], @() sec_mimo(tag, Ts));
    L = ip_ref_section(L, ['loop/apblock/' tag], @() sec_apblock(tag, Ts));
    L = ip_ref_section(L, ['loop/values/' tag], @() sec_values(tag, Ts));
end
cases = [L{:}];
end

% ------------------------------------------------------------------------
function T = siso_loop(Ts, aps)
% r -> e = r - y -> K (tunableGain) -> u -> G -> y, plus a tf prefilter F
G = ip_ref_rss(3, 1, 1, Ts);
G.InputName = 'u';  G.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = 0.5 + rand;
K.InputName = 'e';  K.OutputName = 'uk';
C = tf([1 2], [1 5]);
if Ts ~= 0
    C = c2d(C, Ts);
end
C.InputName = 'uk';  C.OutputName = 'u';
S = sumblk('e = r - y');
T = connect(G, K, C, S, 'r', {'y', 'u'}, aps);
end

function L = sec_siso(tag, Ts)
L = {};
T = siso_loop(Ts, {'u', 'e', 'y'});
id = @(s) sprintf('loop/%s/%s', s, tag);
L{end+1} = ip_ref_eval(id('getLoopTransfer/u'), 'getLoopTransfer', {T, 'u'}); %#ok<*AGROW>
L{end+1} = ip_ref_eval(id('getLoopTransfer/u_neg'), 'getLoopTransfer', {T, 'u', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/u_pos'), 'getLoopTransfer', {T, 'u', +1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/e'), 'getLoopTransfer', {T, 'e', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/y'), 'getLoopTransfer', {T, 'y', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/u_open_e'), 'getLoopTransfer', {T, 'u', -1, 'e'});
L{end+1} = ip_ref_eval(id('getLoopTransfer/ue'), 'getLoopTransfer', {T, {'u', 'e'}, -1});
L{end+1} = ip_ref_eval(id('getIOTransfer/r_y'), 'getIOTransfer', {T, 'r', 'y'});
L{end+1} = ip_ref_eval(id('getIOTransfer/r_u'), 'getIOTransfer', {T, 'r', 'u'});
L{end+1} = ip_ref_eval(id('getIOTransfer/r_e'), 'getIOTransfer', {T, 'r', 'e'});
L{end+1} = ip_ref_eval(id('getIOTransfer/u_y'), 'getIOTransfer', {T, 'u', 'y'});
L{end+1} = ip_ref_eval(id('getIOTransfer/u_u'), 'getIOTransfer', {T, 'u', 'u'});
L{end+1} = ip_ref_eval(id('getIOTransfer/r_y_open_u'), 'getIOTransfer', {T, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(id('getIOTransfer/ru_ye'), 'getIOTransfer', {T, {'r', 'u'}, {'y', 'e'}});
L{end+1} = ip_ref_eval(id('getIOTransfer/ru_ye_open_e'), 'getIOTransfer', {T, {'r', 'u'}, {'y', 'e'}, 'e'});
L{end+1} = ip_ref_eval(id('getSensitivity/u'), 'getSensitivity', {T, 'u'});
L{end+1} = ip_ref_eval(id('getSensitivity/y_open_u'), 'getSensitivity', {T, 'y', 'u'});
L{end+1} = ip_ref_eval(id('getCompSensitivity/u'), 'getCompSensitivity', {T, 'u'});
L{end+1} = ip_ref_eval(id('getCompSensitivity/e'), 'getCompSensitivity', {T, 'e'});
% unknown location
L{end+1} = ip_ref_eval(id('getLoopTransfer/unknown'), 'getLoopTransfer', {T, 'zz'});
% the same queries on a model without the tunable block (ss blocks only)
T2 = siso_loop(Ts, {'u'});
T2 = setBlockValue(T2, 'K', 0.8);
L{end+1} = ip_ref_eval(id('getLoopTransfer/set_K'), 'getLoopTransfer', {T2, 'u', -1});
end

% ------------------------------------------------------------------------
function L = sec_mimo(tag, Ts)
L = {};
n = 2;
G = ip_ref_rss(4, n, n, Ts);
G.InputName = 'u';  G.OutputName = 'y';
K = tunableGain('K', n, n);
K.Gain.Value = 0.3 * eye(n) + 0.1 * randn(n);
K.InputName = 'e';  K.OutputName = 'u';
S = sumblk('e = r - y', n);
if Ts ~= 0
    S.Ts = Ts;
end
T = connect(G, K, S, 'r', 'y', {'u', 'y(2)'});
id = @(s) sprintf('loop/mimo/%s/%s', s, tag);
L{end+1} = ip_ref_eval(id('getLoopTransfer/u'), 'getLoopTransfer', {T, 'u', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/u1'), 'getLoopTransfer', {T, 'u(1)', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/u1_open_u2'), 'getLoopTransfer', {T, 'u(1)', -1, 'u(2)'});
L{end+1} = ip_ref_eval(id('getLoopTransfer/y2'), 'getLoopTransfer', {T, 'y(2)', -1});
L{end+1} = ip_ref_eval(id('getIOTransfer/r_y'), 'getIOTransfer', {T, 'r', 'y'});
L{end+1} = ip_ref_eval(id('getIOTransfer/r1_y_open_u2'), 'getIOTransfer', {T, 'r(1)', 'y', 'u(2)'});
L{end+1} = ip_ref_eval(id('getIOTransfer/u_y'), 'getIOTransfer', {T, 'u', 'y'});
L{end+1} = ip_ref_eval(id('getSensitivity/u'), 'getSensitivity', {T, 'u'});
L{end+1} = ip_ref_eval(id('getCompSensitivity/u'), 'getCompSensitivity', {T, 'u'});
end

% ------------------------------------------------------------------------
function L = sec_apblock(tag, Ts)
% AnalysisPoint blocks placed directly in the model (not through connect)
L = {};
G = ip_ref_rtf(1, 1, 2, Ts);
C = tf(2, [1 1]);
if Ts ~= 0
    C = c2d(C, Ts);
end
X = AnalysisPoint('X');
T = feedback(G * X * C, 1);
id = @(s) sprintf('loop/apblock/%s/%s', s, tag);
L{end+1} = ip_ref_eval(id('getLoopTransfer/X'), 'getLoopTransfer', {T, 'X', -1});
L{end+1} = ip_ref_eval(id('getIOTransfer/X_X'), 'getIOTransfer', {T, 'X', 'X'});
L{end+1} = ip_ref_eval(id('getSensitivity/X'), 'getSensitivity', {T, 'X'});
L{end+1} = ip_ref_eval(id('getBlockValue/X'), 'getBlockValue', {T, 'X'});
X2 = AnalysisPoint('V', 2);
G2 = ip_ref_rss(3, 2, 2, Ts);
T2 = feedback(G2 * X2, 0.5 * eye(2));
L{end+1} = ip_ref_eval(id('getLoopTransfer/V'), 'getLoopTransfer', {T2, 'V', -1});
L{end+1} = ip_ref_eval(id('getLoopTransfer/V1'), 'getLoopTransfer', {T2, 'V(1)', -1});
end

% ------------------------------------------------------------------------
function L = sec_values(tag, Ts)
L = {};
G = ip_ref_rss(2, 1, 1, Ts);
G.InputName = 'u';  G.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = 1.3;
K.InputName = 'e';  K.OutputName = 'u';
K2 = tunableGain('F', 1, 1);
K2.Gain.Value = 0.7;
K2.InputName = 'r0';  K2.OutputName = 'r';
S = sumblk('e = r - y');
if Ts ~= 0
    S.Ts = Ts;
end
T = connect(G, K, K2, S, 'r0', 'y', 'u');
id = @(s) sprintf('loop/values/%s/%s', s, tag);
% getBlockValue forms
L{end+1} = ip_ref_eval(id('getBlockValue/K'), 'getBlockValue', {T, 'K'});
L{end+1} = ip_ref_eval(id('getBlockValue/K_F'), 'getBlockValue', {T, 'K', 'F'}, 2);
L{end+1} = ip_ref_eval(id('getBlockValue/all'), 'getBlockValue', {T});
L{end+1} = ip_ref_eval(id('getBlockValue/unknown'), 'getBlockValue', {T, 'Q'});
% setBlockValue forms
L{end+1} = ip_ref_eval(id('setBlockValue/K_num'), 'setBlockValue', {T, 'K', 2.5});
L{end+1} = ip_ref_eval(id('setBlockValue/K_ss'), 'setBlockValue', {T, 'K', ss(2.5)});
L{end+1} = ip_ref_eval(id('setBlockValue/struct'), 'setBlockValue', {T, struct('K', 2.5, 'F', 0.1)});
Kn = K;  Kn.Gain.Value = -0.4;
L{end+1} = ip_ref_eval(id('setBlockValue/block'), 'setBlockValue', {T, Kn});
L{end+1} = ip_ref_eval(id('setBlockValue/wrong_size'), 'setBlockValue', {T, 'K', [1 2]});
% getValue / setValue on blocks and models
L{end+1} = ip_ref_eval(id('getValue/T'), 'getValue', {T});
L{end+1} = ip_ref_eval(id('getValue/K'), 'getValue', {K});
L{end+1} = ip_ref_eval(id('getValue/T_struct'), 'getValue', {T, struct('K', 3)});
L{end+1} = ip_ref_eval(id('setValue/K_num'), 'setValue', {K, 2});
L{end+1} = ip_ref_eval(id('setValue/K_ss'), 'setValue', {K, ss(2)});
K22 = tunableGain('K22', 2, 2);
L{end+1} = ip_ref_eval(id('setValue/K22'), 'setValue', {K22, [1 2; 3 4]});
L{end+1} = ip_ref_eval(id('setValue/T'), 'setValue', {T, 2});
% block built with a value, then used in arithmetic
Kv = tunableGain('Kv', [1 2; 3 4]);
L{end+1} = ip_ref_eval(id('tunableGain/value_ctor'), 'getValue', {Kv});
L{end+1} = ip_ref_eval(id('tunableGain/size'), 'size', {Kv});
end
