function cases = ip_ref_cases_robust()
%IP_REF_CASES_ROBUST  Round-12: the Robust Control functions of rows 66-70
%   of the function list (loopsens, mussv, mussvextract, diskmargin,
%   robstab), on random and structured data only.
%
%   robust/mussv/<struct>/<opt>   [bounds, muinfo] = mussv(M, blk[, opt])
%       constant complex and real matrices; block structures: 1x1 complex
%       (ultidyn 1x1), full complex blocks (also non-square), repeated
%       complex and real scalars, real scalars, mixed; options '', 'a',
%       'f', 'U', 'L'; special matrices (zero, scalar, rank one, badly
%       scaled)
%   robust/mussv/array|frd|ss/... frequency-response inputs: a 3-D array
%       from freqresp, an frd model, an ss model
%   robust/mussvextract/...       [VDelta, VSigma, VLmi] = mussvextract(muinfo)
%   robust/loopsens/...           loopsens(P, C): ss/tf/zpk, SISO and MIMO,
%       continuous and discrete, uss plant, genss controller, unstable loop
%   robust/diskmargin/...         [DM, MM] = diskmargin(L), diskmargin(P, C)
%       with 1 and 3 outputs, diskmargin(L, 0.5)
%   robust/robstab/...            [stabmarg, wcu, info] = robstab(usys) with
%       ultidyn 1x1 blocks (one and two), robust and not robust, discrete,
%       robOptions
%
%   Cases that MATLAB rejects are recorded with their error (that is
%   reference behaviour, too).
rng(1212, 'twister');
L = {};
L = ip_ref_section(L, 'robust/mussv', @sec_mussv);
L = ip_ref_section(L, 'robust/mussv_freq', @sec_mussv_freq);
L = ip_ref_section(L, 'robust/mussvextract', @sec_extract);
L = ip_ref_section(L, 'robust/loopsens', @sec_loopsens);
L = ip_ref_section(L, 'robust/loopsens_gen', @sec_loopsens_gen);
L = ip_ref_section(L, 'robust/diskmargin', @sec_diskmargin);
L = ip_ref_section(L, 'robust/robstab', @() sec_robstab(0));
L = ip_ref_section(L, 'robust/robstab_d', @() sec_robstab(0.1));
cases = [L{:}];
end

% ------------------------------------------------------------------------
function S = mucases()
% {name, M, blk}
S = {};
for n = 1:5
    S(end+1, :) = {sprintf('c1x%d', n), cm(n, n), repmat([1 1], n, 1)}; %#ok<*AGROW>
end
M5 = cm(5, 5);
S(end+1, :) = {'full_2_3', M5, [2 2; 3 3]};
S(end+1, :) = {'full_5', M5, [5 5]};
S(end+1, :) = {'full_1_2_2', M5, [1 1; 2 2; 2 2]};
S(end+1, :) = {'nonsq_1x2_2x2', cm(4, 3), [1 2; 2 2]};
M3 = cm(3, 3);
S(end+1, :) = {'rep_c3', M3, [3 0]};
S(end+1, :) = {'rep_c2_c1', M3, [2 0; 1 1]};
S(end+1, :) = {'real_1x3', M3, [-1 0; -1 0; -1 0]};
M4 = cm(4, 4);
S(end+1, :) = {'mixed_r_c_r_c', M4, [-1 0; 1 1; -1 0; 1 1]};
S(end+1, :) = {'rep_r2_c_c', M4, [-2 0; 1 1; 1 1]};
S(end+1, :) = {'real_r_full3', M4, [-1 0; 3 3]};
S(end+1, :) = {'realM_c1x3', randn(3), [1 1; 1 1; 1 1]};
S(end+1, :) = {'realM_r1x3', randn(3), [-1 0; -1 0; -1 0]};
S(end+1, :) = {'zero_c1x3', zeros(3), [1 1; 1 1; 1 1]};
S(end+1, :) = {'scalar_c', 2 - 3i, [1 1]};
S(end+1, :) = {'scalar_r', 2 - 3i, [-1 0]};
S(end+1, :) = {'scalar_r_real', -2.5, [-1 0]};
u = cm(4, 1);
v = cm(4, 1);
S(end+1, :) = {'rank1_c1x4', u * v', [1 1; 1 1; 1 1; 1 1]};
S(end+1, :) = {'rank1_mixed', u * v', [-1 0; -1 0; 1 1; 1 1]};
S(end+1, :) = {'scaled_c1x4', M4 .* 10.^(2 * randn(4)), [1 1; 1 1; 1 1; 1 1]};
S(end+1, :) = {'scaled_mixed', M4 .* 10.^(2 * randn(4)), [-1 0; 1 1; -1 0; 1 1]};
S(end+1, :) = {'c1x8', cm(8, 8), repmat([1 1], 8, 1)};
S(end+1, :) = {'mixed8', cm(8, 8), [repmat([-1 0], 4, 1); repmat([1 1], 4, 1)]};
end

function L = sec_mussv()
L = {};
S = mucases();
for i = 1:size(S, 1)
    id = ['robust/mussv/' S{i, 1}];
    L{end+1} = ip_ref_eval([id '/default'], 'mussv', {S{i, 2}, S{i, 3}}, 2);
    L{end+1} = ip_ref_eval([id '/bounds_only'], 'mussv', {S{i, 2}, S{i, 3}});
end
% options on a few structures
for i = [3 5 8 12 13 24 25 27]
    for opt = {'a', 'f', 'U', 'L', 'Uf', 's'}
        id = sprintf('robust/mussv/%s/opt_%s', S{i, 1}, opt{1});
        L{end+1} = ip_ref_eval(id, 'mussv', {S{i, 2}, S{i, 3}, opt{1}}, 2);
    end
end
% invalid structure (sizes do not match M)
L{end+1} = ip_ref_eval('robust/mussv/err_size', 'mussv', {cm(3, 3), [1 1; 1 1]}, 2);
end

% ------------------------------------------------------------------------
function L = sec_mussv_freq()
% frequency responses of a random 3x3 M(s) seen by three ultidyn 1x1
L = {};
blk = [1 1; 1 1; 1 1];
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    P = ip_ref_rss(4, 3, 3, Ts);
    if Ts == 0
        w = logspace(-1, 1, 20);
    else
        w = logspace(-1, log10(pi / Ts), 20);
    end
    H = freqresp(P, w);
    L{end+1} = ip_ref_eval(['robust/mussv/array/c1x3/' tag], 'mussv', {H, blk}, 2);
    L{end+1} = ip_ref_eval(['robust/mussv/array/mixed/' tag], 'mussv', {H, [-1 0; 1 1; 1 1]}, 2);
    L{end+1} = ip_ref_eval(['robust/mussv/frd/c1x3/' tag], 'mussv', {frd(H, w, Ts), blk}, 2);
    L{end+1} = ip_ref_eval(['robust/mussv/ss/c1x3/' tag], 'mussv', {P, blk}, 2);
    L{end+1} = ip_ref_eval(['robust/mussv/array_U/c1x3/' tag], 'mussv', {H, blk, 'U'}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_extract()
L = {};
S = mucases();
for i = [1 3 5 6 8 10 11 12 13 22 23 24 25]
    try
        [~, info] = mussv(S{i, 2}, S{i, 3});
        L{end+1} = ip_ref_eval(['robust/mussvextract/' S{i, 1}], 'mussvextract', {info}, 3);
    catch err
        L{end+1} = ip_ref_fail(['robust/mussvextract/' S{i, 1}], err);
    end
end
P = ip_ref_rss(4, 3, 3, 0);
w = logspace(-1, 1, 5);
[~, info] = mussv(freqresp(P, w), [1 1; 1 1; 1 1]);
L{end+1} = ip_ref_eval('robust/mussvextract/array/c1x3', 'mussvextract', {info}, 3);
[~, info] = mussv(frd(freqresp(P, w), w), [1 1; 1 1; 1 1]);
L{end+1} = ip_ref_eval('robust/mussvextract/frd/c1x3', 'mussvextract', {info}, 3);
end

% ------------------------------------------------------------------------
function L = sec_loopsens()
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    P = ip_ref_rss(2, 1, 1, Ts);
    C = ip_ref_rss(1, 1, 1, Ts);
    L{end+1} = ip_ref_eval(['robust/loopsens/siso_ss/' tag], 'loopsens', {P, C});
    L{end+1} = ip_ref_eval(['robust/loopsens/siso_tf/' tag], 'loopsens', {tf(P), tf(C)});
    L{end+1} = ip_ref_eval(['robust/loopsens/siso_zpk_ss/' tag], 'loopsens', {zpk(P), C});
    L{end+1} = ip_ref_eval(['robust/loopsens/siso_static/' tag], 'loopsens', {P, 0.5});
    L{end+1} = ip_ref_eval(['robust/loopsens/siso_unstable/' tag], 'loopsens', {P, -30 * C});
    P2 = ip_ref_rss(3, 2, 2, Ts);
    C2 = ip_ref_rss(2, 2, 2, Ts);
    L{end+1} = ip_ref_eval(['robust/loopsens/mimo_2x2/' tag], 'loopsens', {P2, C2});
    L{end+1} = ip_ref_eval(['robust/loopsens/mimo_tf/' tag], 'loopsens', {tf(P2), C2});
    P23 = ip_ref_rss(3, 2, 3, Ts);
    C32 = ip_ref_rss(2, 3, 2, Ts);
    L{end+1} = ip_ref_eval(['robust/loopsens/mimo_2x3/' tag], 'loopsens', {P23, C32});
    if Ts == 0
        Pi = tf(1, [1 0]) * tf(P);       % integrator in the loop
        L{end+1} = ip_ref_eval(['robust/loopsens/siso_integ/' tag], 'loopsens', {Pi, C});
    end
end
end

function L = sec_loopsens_gen()
% uncertain plant (ultidyn 1x1) and tunable controller
L = {};
d = ultidyn('delta', [1 1]);
P = tf(4, [1 2 4]);
W = tf([1 0.2], [0.1 1]) * 0.3;
Pu = P * (1 + W * d);
C = tf([1 1], [1 0.01]);
L{end+1} = ip_ref_eval('robust/loopsens/uss_plant', 'loopsens', {Pu, C});
K = tunableGain('K', 1, 1);
K.Gain.Value = 2;
L{end+1} = ip_ref_eval('robust/loopsens/genss_ctrl', 'loopsens', {P, K});
end

% ------------------------------------------------------------------------
function L = sec_diskmargin()
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    P = ip_ref_rss(2, 1, 1, Ts);
    C = 0.8 * ip_ref_rss(1, 1, 1, Ts);
    Ls = P * C;
    L{end+1} = ip_ref_eval(['robust/diskmargin/siso_L/' tag], 'diskmargin', {Ls}, 2);
    L{end+1} = ip_ref_eval(['robust/diskmargin/siso_L_1out/' tag], 'diskmargin', {Ls});
    L{end+1} = ip_ref_eval(['robust/diskmargin/siso_L_skew/' tag], 'diskmargin', {Ls, 0.5}, 2);
    L{end+1} = ip_ref_eval(['robust/diskmargin/siso_PC_1out/' tag], 'diskmargin', {P, C});
    L{end+1} = ip_ref_eval(['robust/diskmargin/siso_PC_3out/' tag], 'diskmargin', {P, C}, 3);
    P2 = ip_ref_rss(3, 2, 2, Ts);
    C2 = 0.5 * ip_ref_rss(2, 2, 2, Ts);
    L2 = P2 * C2;
    L{end+1} = ip_ref_eval(['robust/diskmargin/mimo_L/' tag], 'diskmargin', {L2}, 2);
    L{end+1} = ip_ref_eval(['robust/diskmargin/mimo_PC_3out/' tag], 'diskmargin', {P2, C2}, 3);
    L{end+1} = ip_ref_eval(['robust/diskmargin/unstable_L/' tag], 'diskmargin', {-40 * Ls}, 2);
end
% loop with an integrator, classic lag-lead loop (structured)
Li = tf(10, [1 1 0]);
L{end+1} = ip_ref_eval('robust/diskmargin/integ', 'diskmargin', {Li}, 2);
Lt = tf(25, conv([1 1], [1 6 25]));
L{end+1} = ip_ref_eval('robust/diskmargin/third_order', 'diskmargin', {Lt}, 2);
L{end+1} = ip_ref_eval('robust/diskmargin/third_order_tf_zpk', 'diskmargin', {zpk(Lt)}, 2);
end

% ------------------------------------------------------------------------
function L = sec_robstab(Ts)
L = {};
tag = sprintf('Ts%g', Ts);
d1 = ultidyn('d1', [1 1]);
d2 = ultidyn('d2', [1 1]);
P = tf(4, [1 2 4]);
C = tf([2 1], [1 0.01]);
W = tf([1 0.2], [0.1 1]);
if Ts ~= 0
    P = c2d(P, Ts);
    C = c2d(C, Ts);
    W = c2d(W, Ts);
end
for g = [0.1 0.5 2]
    T = feedback(P * (1 + g * W * d1) * C, 1);
    id = sprintf('robust/robstab/siso_g%g/%s', g, tag);
    L{end+1} = ip_ref_eval(id, 'robstab', {T}, 3);
end
T = feedback(P * (1 + 0.5 * W * d1) * C, 1);
L{end+1} = ip_ref_eval(['robust/robstab/siso_1out/' tag], 'robstab', {T});
try
    L{end+1} = ip_ref_eval(['robust/robstab/siso_sens/' tag], 'robstab', ...
        {T, robOptions('Sensitivity', 'on')}, 3);
    L{end+1} = ip_ref_eval(['robust/robstab/siso_varyfreq/' tag], 'robstab', ...
        {T, robOptions('VaryFrequency', 'on')}, 3);
catch err
    L{end+1} = ip_ref_fail(['robust/robstab/options/' tag], err);
end
% two independent ultidyn 1x1 (blkdiag), 2x2 loop
P2 = [P, 0.5 * P; 0.2 * P, P];
C2 = blkdiag(C, C);
for g = [0.2 1]
    Pu = P2 * (eye(2) + g * blkdiag(W * d1, W * d2));
    T2 = feedback(Pu * C2, eye(2));
    id = sprintf('robust/robstab/mimo_g%g/%s', g, tag);
    L{end+1} = ip_ref_eval(id, 'robstab', {T2}, 3);
end
% output-multiplicative uncertainty, sensitivity of the uncertain loop
Pu = (1 + 0.3 * W * d1) * P;
L{end+1} = ip_ref_eval(['robust/robstab/output_mult/' tag], 'robstab', {feedback(1, Pu * C)}, 3);
% nominally unstable loop
L{end+1} = ip_ref_eval(['robust/robstab/nominal_unstable/' tag], 'robstab', ...
    {feedback(P * (1 + 0.2 * W * d1) * (-20 * C), 1)}, 3);
end

% ------------------------------------------------------------------------
function M = cm(r, c)
M = randn(r, c) + 1i * randn(r, c);
end
