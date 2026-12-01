function cases = ip_ref_cases_extra()
%IP_REF_CASES_EXTRA  Follow-up cases after N4 (2026-12):
%   - zpk -> ss when sorting zeros by magnitude strands a complex zero pair
%     (a complex pole already holds one real zero, a lone real pole is
%     left): which sections does MATLAB build?
%   - connect with analysis points: order of the locations inside
%     'AnalysisPoints_' (sorted? block order?), vector signals with 10+
%     channels, a location on an external input
%   - connect with an internal signal listed as an input
%   - ss/tf/zpk of genss, ss of uss, getBlockValue of other block types
rng(2024, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['extra/zpk_strand/' tag], @() sec_zpk_strand(Ts, tag));
    L = ip_ref_section(L, ['extra/ap_order/' tag], @() sec_ap_order(Ts, tag));
end
L = ip_ref_section(L, 'extra/inject', @() sec_inject());
L = ip_ref_section(L, 'extra/blocks', @() sec_blocks());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_zpk_strand(Ts, tag)
L = {};
if Ts == 0
    pc1 = 0.5 * exp(1i * 2.2);  pc2 = 1.5 * exp(1i * 2.0);  pr = -3;
    zr = -0.3;  zc1 = 2 * exp(1i * 2.4);  zc2 = 5 * exp(1i * 0.9);
else
    pc1 = 0.29 * exp(1i * 0.4);  pc2 = 0.52 * exp(1i * 2.2);  pr = -0.85;
    zr = 0.36;  zc1 = 1.77 * exp(1i * 2.4);  zc2 = 5.7 * exp(1i * 0.9);
end
cp = @(c) [c; conj(c)];
% the stranding pattern found in N4 (convert/tf2zpk, Ts 0.1) and variants
cfg = { ...
    'c_c_r__r_c_c',  [zr; cp(zc1); cp(zc2)],  [cp(pc1); cp(pc2); pr]; ...
    'c_c_r__r_c',    [zr; cp(zc1)],           [cp(pc1); cp(pc2); pr]; ...
    'c_r__r_c',      [zr; cp(zc2)],           [cp(pc1); pr]; ...
    'c_c_r__r_c_r',  [zr; cp(zc1); 2 * zr],   [cp(pc1); cp(pc2); pr]; ...
    'c_r_r__r_c_c',  [zr; cp(zc1); cp(zc2)],  [cp(pc1); pr; 1.1 * pr]};
for i = 1:size(cfg, 1)
    H = zpk(cfg{i, 2}, cfg{i, 3}, 1.7, Ts);
    L{end+1} = ip_ref_eval(sprintf('extra/zpk_strand/%s/%s', cfg{i, 1}, tag), 'ss', {H}); %#ok<*AGROW>
end
% random biproper and strictly proper SISO zpk (mixed real / complex roots)
for k = 1:30
    np = 3 + mod(k, 4);
    nz = np - mod(k, 2);
    p = ip_ref_rroots(np, Ts);
    z = ip_ref_rroots(nz, 0) .* (0.2 + 3 * rand(nz, 1));
    z = fixpairs(z);
    H = zpk(z, p, randn, Ts);
    L{end+1} = ip_ref_eval(sprintf('extra/zpk_strand/random_%d/%s', k, tag), 'ss', {H});
end
end

function z = fixpairs(z)
% keep conjugate pairs exact after scaling
for i = 1:numel(z)
    if imag(z(i)) > 0 && i < numel(z)
        z(i + 1) = conj(z(i));
    end
end
end

% ------------------------------------------------------------------------
function L = sec_ap_order(Ts, tag)
L = {};
G = ip_ref_rss(2, 1, 1, Ts);
C = tf(2, [1 3]);
if Ts ~= 0
    C = c2d(C, Ts);
end
% signals named so that alphabetical order differs from block order
G.InputName = 'zz';  G.OutputName = 'mm';
C.InputName = 'aa';  C.OutputName = 'zz';
S = sumblk('aa = r - mm');
L{end+1} = ip_ref_eval(['extra/ap_order/zz_aa/' tag], 'connect', {G, C, S, 'r', 'mm', {'zz', 'aa'}});
L{end+1} = ip_ref_eval(['extra/ap_order/aa_zz/' tag], 'connect', {G, C, S, 'r', 'mm', {'aa', 'zz'}});
L{end+1} = ip_ref_eval(['extra/ap_order/mm_zz_aa/' tag], 'connect', {G, C, S, 'r', 'mm', {'mm', 'zz', 'aa'}});
L{end+1} = ip_ref_eval(['extra/ap_order/on_input_r/' tag], 'connect', {G, C, S, 'r', 'mm', 'r'});
% 11-channel vector signal: order of u(10), u(11)
n = 11;
P = ss(-eye(n), eye(n), eye(n), zeros(n), Ts);
if Ts ~= 0
    P.A = 0.5 * eye(n);
end
P.InputName = 'u';  P.OutputName = 'y';
K = ss(0.3 * eye(n), 'Ts', Ts);
K.InputName = 'e';  K.OutputName = 'u';
Sv = sumblk('e = r - y', n);
L{end+1} = ip_ref_eval(['extra/ap_order/vector11/' tag], 'connect', {P, K, Sv, 'r', 'y', 'u'});
L{end+1} = ip_ref_eval(['extra/ap_order/vector11_two/' tag], 'connect', {P, K, Sv, 'r', 'y', {'u', 'e'}});
end

% ------------------------------------------------------------------------
function L = sec_inject()
L = {};
G = ip_ref_rss(2, 1, 1, 0);
G.InputName = 'u';  G.OutputName = 'y';
C = tf(2, [1 3]);
C.InputName = 'e';  C.OutputName = 'u';
S = sumblk('e = r - y');
% an internal signal (u, output of C) listed as an input
L{end+1} = ip_ref_eval('extra/inject/internal_u_as_input', 'connect', {G, C, S, {'r', 'u'}, 'y'});
L{end+1} = ip_ref_eval('extra/inject/internal_u_in_out', 'connect', {G, C, S, {'r', 'u'}, {'y', 'u'}});
% an external input listed as an output
L{end+1} = ip_ref_eval('extra/inject/input_as_output', 'connect', {G, C, S, 'r', {'y', 'r'}});
end

% ------------------------------------------------------------------------
function L = sec_blocks()
L = {};
G = ip_ref_rss(2, 1, 1, 0);
G.InputName = 'u';  G.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = 1.3;
K.InputName = 'e';  K.OutputName = 'u';
S = sumblk('e = r - y');
T = connect(G, K, S, 'r', 'y', 'u');
L{end+1} = ip_ref_eval('extra/blocks/tf_of_genss', 'tf', {T});
L{end+1} = ip_ref_eval('extra/blocks/zpk_of_genss', 'zpk', {T});
L{end+1} = ip_ref_eval('extra/blocks/getBlockValue_AP', 'getBlockValue', {T, 'AnalysisPoints_'});
L{end+1} = ip_ref_eval('extra/blocks/getBlockValue_K', 'getBlockValue', {T, 'K'});
d = ultidyn('delta', [1 1]);
U = feedback(G * (1 + 0.3 * d), 1);
L{end+1} = ip_ref_eval('extra/blocks/ss_of_uss', 'ss', {U});
L{end+1} = ip_ref_eval('extra/blocks/getBlockValue_ultidyn', 'getBlockValue', {U, 'delta'});
L{end+1} = ip_ref_eval('extra/blocks/getValue_uss', 'getValue', {U});
end
