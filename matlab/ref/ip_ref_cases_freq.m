function cases = ip_ref_cases_freq()
%IP_REF_CASES_FREQ  Faz0b: frequency-domain analysis.
%   freqresp sigma bandwidth getPeakGain getGainCrossover norm allmargin
%   margin
rng(3102, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    S = ip_ref_sysset(Ts);
    L = ip_ref_section(L, ['freq/resp/' tag], @() sec_resp(S, tag, Ts));
    L = ip_ref_section(L, ['freq/sigma/' tag], @() sec_sigma(S, tag, Ts));
    L = ip_ref_section(L, ['freq/peak/' tag], @() sec_peak(S, tag));
    L = ip_ref_section(L, ['freq/norm/' tag], @() sec_norm(S, tag));
    L = ip_ref_section(L, ['freq/crossover/' tag], @() sec_crossover(S, tag, Ts));
    L = ip_ref_section(L, ['freq/margin/' tag], @() sec_margin(tag, Ts));
end
cases = [L{:}];
end

function w = wgrid(Ts, n)
if Ts == 0
    w = logspace(-2, 2, n);
else
    w = logspace(-2, log10(pi / Ts), n);
end
end

% ------------------------------------------------------------------------
function L = sec_resp(S, tag, Ts)
L = {};
w = wgrid(Ts, 40);
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('freq/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('freqresp_w'), 'freqresp', {sys, w}, 2); %#ok<*AGROW>
    L{end+1} = ip_ref_eval(id('freqresp_1pt'), 'freqresp', {sys, 1.3}, 1);
    L{end+1} = ip_ref_eval(id('freqresp_auto'), 'freqresp', {sys}, 2);
    L{end+1} = ip_ref_eval(id('freqresp_hz'), 'freqresp', {sys, w / (2 * pi), 'Hz'}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_sigma(S, tag, Ts)
L = {};
w = wgrid(Ts, 40);
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('freq/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('sigma_w'), 'sigma', {sys, w}, 2);
    L{end+1} = ip_ref_eval(id('sigma_1pt'), 'sigma', {sys, 1.3}, 1);
    L{end+1} = ip_ref_eval(id('sigma_auto'), 'sigma', {sys}, 2);
    L{end+1} = ip_ref_eval(id('sigma_cell'), 'sigma', {sys, {0.05, 20}}, 2);
    if size(sys, 1) == size(sys, 2)
        for type = 1:3
            L{end+1} = ip_ref_eval(id(sprintf('sigma_type%d', type)), 'sigma', {sys, w, type}, 2);
        end
    end
    L{end+1} = ip_ref_eval(id('bandwidth'), 'bandwidth', {sys});
    L{end+1} = ip_ref_eval(id('bandwidth_6db'), 'bandwidth', {sys, -6});
end
end

% ------------------------------------------------------------------------
function L = sec_peak(S, tag)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('freq/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('getPeakGain'), 'getPeakGain', {sys}, 2);
    L{end+1} = ip_ref_eval(id('getPeakGain_tol'), 'getPeakGain', {sys, 1e-6}, 2);
    L{end+1} = ip_ref_eval(id('getPeakGain_band'), 'getPeakGain', {sys, 1e-2, [0.5 5]}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_norm(S, tag)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('freq/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('norm'), 'norm', {sys});
    L{end+1} = ip_ref_eval(id('norm_2'), 'norm', {sys, 2});
    L{end+1} = ip_ref_eval(id('norm_inf'), 'norm', {sys, Inf}, 2);
    L{end+1} = ip_ref_eval(id('norm_inf_str'), 'norm', {sys, 'inf'});
    L{end+1} = ip_ref_eval(id('norm_inf_tol'), 'norm', {sys, Inf, 1e-6}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_crossover(S, tag, Ts)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    for g = [1 0.5 2]
        L{end+1} = ip_ref_eval(sprintf('freq/getGainCrossover/%s/g%g/%s', nm, g, tag), ...
            'getGainCrossover', {sys, g});
    end
end
% MIMO with several singular-value crossings of the same gain
if Ts == 0
    G = [tf(10, [1 1]), tf(1, [1 2]); tf(0.5, [1 0.5 4]), tf(3, [1 3])];
else
    G = c2d([tf(10, [1 1]), tf(1, [1 2]); tf(0.5, [1 0.5 4]), tf(3, [1 3])], Ts);
end
for g = [0.3 1 3]
    L{end+1} = ip_ref_eval(sprintf('freq/getGainCrossover/mimo_multi/g%g/%s', g, tag), ...
        'getGainCrossover', {G, g});
    L{end+1} = ip_ref_eval(sprintf('freq/sigma/mimo_multi/%s/g%g', tag, g), 'sigma', {G, wgrid(Ts, 200)}, 2);
end
% equal singular values (diag(h, h)): every crossing is one of both
h = tf(1, [1 0.4 1]);
if Ts ~= 0
    h = c2d(h, Ts);
end
L{end+1} = ip_ref_eval(sprintf('freq/getGainCrossover/mimo_rep/g1.5/%s', tag), ...
    'getGainCrossover', {blkdiag(h, h), 1.5});
% genss (current value of its tunable gain)
K = tunableGain('K', 1, 1);
K.Gain.Value = 3;
Gs = tf(10, [1 1 4]);
if Ts ~= 0
    Gs = c2d(Gs, Ts);
end
T = feedback(Gs * K, 1);
for g = [0.5 1]
    L{end+1} = ip_ref_eval(sprintf('freq/getGainCrossover/genss_fb/g%g/%s', g, tag), ...
        'getGainCrossover', {T, g});
end
end

% ------------------------------------------------------------------------
function L = sec_margin(tag, Ts)
L = {};
loops = { ...
    'type1',     zpk([], [0 -1 -5], 8); ...
    'type0',     tf(2.5, [1 2 2 1]); ...
    'type2',     3 * tf([1 0.5], [1 1 0 0]); ...
    'unstab_ol', tf(5, conv([1 -1], [1 4])); ...
    'resonant',  tf(30 * conv([1 0.5], [1 0.5]), conv([1 0.01 0], [1 1 25])); ...
    'no_cross',  tf(0.2, [1 3 2]); ...
    'neg_gain',  tf(-2, [1 2 1])};
for k = 1:4
    loops(end+1, :) = {sprintf('random%d', k), ip_ref_rtf(1, 1, 2 + k, 0, struct('strict', true)) * (1 + 4 * rand)};
end
for i = 1:size(loops, 1)
    Lp = loops{i, 2};
    if Ts ~= 0
        Lp = c2d(Lp, Ts);
    end
    id = @(op) sprintf('freq/%s/%s/%s', op, loops{i, 1}, tag);
    L{end+1} = ip_ref_eval(id('allmargin'), 'allmargin', {Lp});
    L{end+1} = ip_ref_eval(id('margin'), 'margin', {Lp}, 4);
    L{end+1} = ip_ref_eval(id('margin_ss'), 'margin', {ss(Lp)}, 4);
end
% MIMO allmargin (loop-at-a-time)
G = ip_ref_rss(3, 2, 2, Ts);
L{end+1} = ip_ref_eval(['freq/allmargin/mimo/' tag], 'allmargin', {G});
L{end+1} = ip_ref_eval(['freq/margin/mimo/' tag], 'margin', {G}, 4);
end
