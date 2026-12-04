function cases = ip_ref_cases_probe3()
%IP_REF_CASES_PROBE3  Round-8 probes: rules that round 7 left open
%   (structured systems only).
%
%   probe3/timegrid   step(sys) and stepinfo(sys): the automatic horizon
%                     of stable models (first order with a second, faster
%                     pole; a fine damping sweep; lead, lag and
%                     non-minimum-phase zeros; first-order time scales;
%                     gain and class changes of one model)
%   probe3/dfreq      [H, w] = freqresp(sys) and [sv, w] = sigma(sys) of
%                     discrete models without a frequency vector: real
%                     poles on both sides of z = 0, static gains, pure
%                     delays and integrators over many sample times, an
%                     integrator times a first-order lag, second-order
%                     state-space models in three classes
%   probe3/cfreq      the same for continuous models: a fast mode of small
%                     weight, two poles far apart, nearly cancelling
%                     pole-zero pairs away from decade frequencies
rng(3108, 'twister');
L = {};
L = ip_ref_section(L, 'probe3/timegrid', @() sec_timegrid());
L = ip_ref_section(L, 'probe3/dfreq', @() sec_dfreq());
L = ip_ref_section(L, 'probe3/cfreq', @() sec_cfreq());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_timegrid()
L = {};
G = {};
% first order with a second, faster pole (unit DC gain)
for b = [1.5 3 10 30 100]
    G(end+1, :) = {sprintf('fo2_b%g', b), tf(b, conv([1 1], [1 b]))}; %#ok<*AGROW>
end
% first-order time scales
for a = [0.1 0.5 1 1.5 4 7 10 100]
    G(end+1, :) = {sprintf('fo_a%g', a), tf(a, [1 a])};
end
% fine damping sweep (wn = 1)
for z = 0.05:0.05:0.95
    G(end+1, :) = {sprintf('so_z%.2f', z), tf(1, [1 2*z 1])};
end
% one damping, several natural frequencies
for wn = [0.2 5 30]
    G(end+1, :) = {sprintf('so_z0.30_wn%g', wn), tf(wn^2, [1 0.6*wn wn^2])};
end
% lead, lag and non-minimum-phase zeros: (T s + 1)/(s + 1)
for T = [-5 -2 -0.5 0.2 0.5 2 5 20]
    G(end+1, :) = {sprintf('zt_T%g', T), tf([T 1], [1 1])};
end
% gain and class of one model
G(end+1, :) = {'fo_a1_k0.1', tf(0.1, [1 1])};
G(end+1, :) = {'fo_a1_k10', tf(10, [1 1])};
G(end+1, :) = {'fo_a1_k-1', tf(-1, [1 1])};
G(end+1, :) = {'fo_a1_zpk', zpk([], -1, 1)};
G(end+1, :) = {'fo_a1_ss', ss(-1, 1, 1, 0)};
G(end+1, :) = {'fo_a1_ss_b10', ss(-1, 10, 0.1, 0)};
G(end+1, :) = {'so_z0.30_zpk', zpk(tf(1, [1 0.6 1]))};
G(end+1, :) = {'so_z0.30_ss', ss(tf(1, [1 0.6 1]))};
% a slow mode of small weight next to a dominant one
for w = [1e-3 1e-2 0.1]
    G(end+1, :) = {sprintf('slow_w%g', w), tf(1, [1 1]) + w * tf(0.1, [1 0.1])};
end
for i = 1:size(G, 1)
    id = ['probe3/timegrid/' G{i, 1}];
    L{end+1} = ip_ref_eval([id '/step'], 'step', {G{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/stepinfo'], 'stepinfo', {G{i, 2}});
end
end

% ------------------------------------------------------------------------
function L = sec_dfreq()
L = {};
F = {};
% a real pole on either side of z = 0 (unit DC gain), Ts = 0.1
for p = [-0.95 -0.8 -0.7 -0.5 -0.3 -0.1 0.1 0.3 0.5 0.7 0.9]
    F(end+1, :) = {sprintf('fo_p%g', p), tf(1 - p, [1 -p], 0.1)};
end
% the same pole -0.5 in other classes and sample times
F(end+1, :) = {'fo_p-0.5_zpk', zpk([], -0.5, 1.5, 0.1)};
F(end+1, :) = {'fo_p-0.5_ss', ss(-0.5, 1, 1.5, 0, 0.1)};
for Ts = [0.01 1]
    F(end+1, :) = {sprintf('fo_p-0.5_Ts%g', Ts), tf(1.5, [1 0.5], Ts)};
end
% static gains, pure delays and pure integrators over sample times
for Ts = [0.001 0.01 0.05 0.1 0.3 1 3 10 100]
    F(end+1, :) = {sprintf('static/Ts%g', Ts), tf(2, 1, Ts)};
    F(end+1, :) = {sprintf('delay1/Ts%g', Ts), tf(1, [1 0], Ts)};
    F(end+1, :) = {sprintf('int/Ts%g', Ts), tf(Ts, [1 -1], Ts)};
end
% static gain: value and class
for k = [-1 0.5 100]
    F(end+1, :) = {sprintf('static_k%g', k), tf(k, 1, 0.1)};
end
F(end+1, :) = {'static_zpk', zpk([], [], 2, 0.1)};
F(end+1, :) = {'static_ss', ss([], [], [], 2, 0.1)};
F(end+1, :) = {'static_ss_n1', ss(0, 0, 0, 2, 0.1)};
F(end+1, :) = {'static_22', tf({1 2; 3 4}, {1 1; 1 1}, 0.1)};
% longer delays, a delay with a gain, a zero at z = 0
F(end+1, :) = {'delay2', tf(1, [1 0 0], 0.1)};
F(end+1, :) = {'delay3', tf(1, [1 0 0 0], 0.1)};
F(end+1, :) = {'delay1_k3', tf(3, [1 0], 0.1)};
F(end+1, :) = {'delay1_zpk', zpk([], 0, 1, 0.1)};
F(end+1, :) = {'delay1_ss', ss(0, 1, 1, 0, 0.1)};
F(end+1, :) = {'lead_z0', tf([1 0], [1 -0.5], 0.1)};
% integrator: class, gain and a first-order lag behind it
F(end+1, :) = {'int_zpk', zpk([], 1, 0.1, 0.1)};
F(end+1, :) = {'int_ss', ss(1, 1, 0.1, 0, 0.1)};
F(end+1, :) = {'int_k10', tf(1, [1 -1], 0.1)};
F(end+1, :) = {'int2', tf(0.01, [1 -2 1], 0.1)};
for Ts = [0.01 0.1 1]
    F(end+1, :) = {sprintf('int_fo/Ts%g', Ts), tf(Ts, [1 -1], Ts) * c2d(tf(1, [1 1]), Ts)};
    F(end+1, :) = {sprintf('int_fo_zpk/Ts%g', Ts), zpk(tf(Ts, [1 -1], Ts) * c2d(tf(1, [1 1]), Ts))};
end
% second-order models with two real poles, in three classes
P = [0.5 0.9; 0.2 0.95; -0.5 0.9; 0.99 0.999];
for i = 1:size(P, 1)
    A = [P(i, 1) 0.1; 0 P(i, 2)];
    S = ss(A, [0; 1], [1 0], 0, 0.1);
    tag = sprintf('ss2_%g_%g', P(i, 1), P(i, 2));
    F(end+1, :) = {tag, S};
    F(end+1, :) = {[tag '_tf'], tf(S)};
    F(end+1, :) = {[tag '_zpk'], zpk(S)};
end
% a resonant pair and a real pole, state space with a feedthrough
S = ss([0.8 0.5 0; -0.5 0.8 0; 0 0 0.3], [1; 0; 1], [1 0 1], 0.2, 0.1);
F(end+1, :) = {'ss3_res', S};
F(end+1, :) = {'ss3_res_tf', tf(S)};
F(end+1, :) = {'ss3_res_D0', ss(S.A, S.B, S.C, 0, 0.1)};
for i = 1:size(F, 1)
    id = ['probe3/dfreq/' F{i, 1}];
    L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {F{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {F{i, 2}}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_cfreq()
L = {};
F = {};
% a fast mode of small weight: 1/(s+1) + w/(s/R+1)
for R = [1e3 1e4 1e5 1e6]
    for w = [1e-2 1e-4]
        F(end+1, :) = {sprintf('weak_R%g_w%g', R, w), tf(1, [1 1]) + w * tf(1, [1/R 1])};
    end
end
% two poles far apart (unit DC gain)
for p = [30 300 3e3 3e4 1e5 1e6]
    F(end+1, :) = {sprintf('far_p%g', p), zpk([], [-1 -p], p)};
end
F(end+1, :) = {'far_p1e4_tf', tf(1e4, conv([1 1], [1 1e4]))};
F(end+1, :) = {'far_p1e4_ss', ss(zpk([], [-1 -1e4], 1e4))};
% nearly cancelling pole-zero pair at a, next to a pole at -1
for a = [3 7 20 50]
    for rho = [1.01 1.1]
        F(end+1, :) = {sprintf('dip_a%g_r%g', a, rho), zpk(-a * rho, [-a -1], 1 / rho)};
    end
end
F(end+1, :) = {'dip_a0.3_r1.1', zpk(-0.33, [-0.3 -1], 1 / 1.1)};
F(end+1, :) = {'dip_a7_r1.1_tf', tf(zpk(-7.7, [-7 -1], 1 / 1.1))};
for i = 1:size(F, 1)
    id = ['probe3/cfreq/' F{i, 1}];
    L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {F{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {F{i, 2}}, 2);
end
end
