function cases = ip_ref_cases_probe2()
%IP_REF_CASES_PROBE2  Round-7 probes: rules that round 6 left open
%   (structured systems only).
%
%   probe2/freqgrid   [H, w] = freqresp(sys) and [sv, w] = sigma(sys)
%                     without a frequency vector: damping sweeps of a
%                     pole or zero pair, two resonances close together,
%                     a fast mode of small weight, improper models,
%                     undamped and repeated modes, ranges {wmin, wmax},
%                     discrete models (several sample times), MIMO
%                     models, phase extrema
%   probe2/prescale   [scaledsys, info] = prescale(sys) on first- and
%                     second-order models with B, C, A and the band varied
%                     one at a time: the scaling rule
%   probe2/timegrid   step(sys) and stepinfo(sys): the length of the
%                     automatic horizon of stable models (damping, zero
%                     and third-order sweeps)
rng(3107, 'twister');
L = {};
L = ip_ref_section(L, 'probe2/freqgrid', @() sec_freqgrid());
L = ip_ref_section(L, 'probe2/prescale', @() sec_prescale());
L = ip_ref_section(L, 'probe2/timegrid', @() sec_timegrid());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_freqgrid()
L = {};
F = {};
% damping sweep of a pole pair and of a zero pair (wn = 1)
for z = [0.001 0.01 0.1 0.2 0.3 0.4 0.45 0.49 0.5 0.51 0.55 0.6 0.7 0.71 0.8 0.9]
    F(end+1, :) = {sprintf('pole_z%g', z), tf(1, [1 2*z 1])}; %#ok<*AGROW>
end
for z = [0.01 0.1 0.3 0.49 0.51 0.7]
    F(end+1, :) = {sprintf('zero_z%g', z), tf([1 2*z 1], [1 3 2])};
end
% two resonances close together (wn ratio r, dampings z1/z2)
for r = [1.05 1.2 1.5 2 3 5]
    for zz = [0.05 0.05; 0.05 0.2; 0.2 0.05]'
        d = conv([1 2*zz(1) 1], [1 2*zz(2)*r r^2]);
        F(end+1, :) = {sprintf('two_res_r%g_z%g_%g', r, zz(1), zz(2)), tf(r^2, d)};
    end
end
% a resonant pole pair next to a resonant zero pair
for r = [1.05 1.5 3]
    F(end+1, :) = {sprintf('pz_res_r%g', r), tf([1 0.2*r r^2], conv([1 0.1 1], [1 2]))};
end
% a fast (or slow) mode of small weight
for p = [10 100 1e3 1e4]
    F(end+1, :) = {sprintf('far_p%g', p), zpk([], [-1 -p], p)};
end
for k = [1e-4 1e-2 1 100]
    F(end+1, :) = {sprintf('par_k%g', k), tf(1, [1 1]) + k * tf(100, [1 100])};
end
F(end+1, :) = {'far_slow', zpk([], [-1 -0.001], 0.001)};
% improper models
F(end+1, :) = {'imp_a0.1', tf([1 0.1], 1)};
F(end+1, :) = {'imp_a10', tf([1 10], 1)};
F(end+1, :) = {'imp_rd2', tf([1 3 2], 1)};
F(end+1, :) = {'imp_cz', tf([1 2 3], [1 2])};
F(end+1, :) = {'imp_cz_zpk', zpk(tf([1 2 3], [1 2]))};
F(end+1, :) = {'imp_r10', tf([1 1 0], [1 10])};
F(end+1, :) = {'imp_z0.5', tf([1 1 1], [1 10])};
F(end+1, :) = {'imp_z0.1', tf([1 0.2 1], [1 1])};
F(end+1, :) = {'prop_ref', tf([1 2 3], [1 2 10])};
% undamped and repeated modes
F(end+1, :) = {'osc2', tf(1, [1 0 4])};
F(end+1, :) = {'osc_lag', tf(1, conv([1 0 1], [1 1]))};
F(end+1, :) = {'osc_zpk', zpk([], [2i -2i -1], 1)};
F(end+1, :) = {'osc_zero', tf([1 0 4], [1 2 1])};
F(end+1, :) = {'rep2_zpk', zpk([], [-1 -1], 1)};
F(end+1, :) = {'rep3_zpk', zpk([], [-1 -1 -1], 1)};
F(end+1, :) = {'rep3_tf', tf(1, poly([-1 -1 -1]))};
F(end+1, :) = {'rep3_ss', ss(zpk([], [-1 -1 -1], 1))};
F(end+1, :) = {'rep_cplx', zpk([], [-1+1i -1-1i -1+1i -1-1i], 4)};
% several phase extrema, non-minimum phase
F(end+1, :) = {'leadlag2', tf(conv([1 1], [1 100]), conv([1 10], [1 1000]))};
F(end+1, :) = {'allpass', tf([-1 1], [1 1])};
F(end+1, :) = {'nmp', tf([1 -1], conv([1 1], [1 10]))};
F(end+1, :) = {'lead_res', tf([1 1], conv([1 0.1 1], [1 10]))};
% MIMO: channel zeros, freqresp versus sigma
A = [-1 0.5 0; -0.5 -2 1; 0 -1 -5];
F(end+1, :) = {'mimo_ss22', ss(A, [1 0; 0 1; 1 1], [1 0 1; 0 1 0], 0)};
F(end+1, :) = {'mimo_ss12', ss(A, [1; 0; 1], [1 0 1; 0 1 0], 0)};
F(end+1, :) = {'mimo_ss21', ss(A, [1 0; 0 1; 1 1], [1 0 1], 0)};
F(end+1, :) = {'mimo_tf22', [tf(1, [1 1]) tf([1 0.01], [1 3 2]); tf(2, [1 5]) tf([1 0.2 1], [1 1 10])]};
F(end+1, :) = {'mimo_zpk12', zpk({[], -0.05}, {-1, [-2 -30]}, [1 1])};
for i = 1:size(F, 1)
    id = ['probe2/freqgrid/' F{i, 1}];
    L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {F{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {F{i, 2}}, 2);
end
% ranges {wmin, wmax}
G1 = tf(1, [1 1]);
G2 = tf(1, [1 0.1 1]);
R = {1, 10; 1, 100; 0.3, 30; 0.05, 20; 1e-5, 1e5; 0.2, 0.7; 2, 3; 0.1, 1; 1e-3, 1e3; 0.5, 2};
for i = 1:size(R, 1)
    id = sprintf('probe2/freqgrid/range_%g_%g', R{i, 1}, R{i, 2});
    L{end+1} = ip_ref_eval([id '/fo'], 'sigma', {G1, R(i, :)}, 2);
    L{end+1} = ip_ref_eval([id '/so'], 'sigma', {G2, R(i, :)}, 2);
end
% discrete models
for Ts = [0.01 0.1 1 10]
    for a = [0.1 1 10]
        Gd = c2d(tf(a, [1 a]), Ts);
        id = sprintf('probe2/freqgrid/d_fo_a%g/Ts%g', a, Ts);
        L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {Gd}, 2);
        L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {Gd}, 2);
    end
    S = {'static', tf(2, 1, Ts); 'int', tf(Ts, [1 -1], Ts); 'delay', tf(1, [1 0], Ts)};
    for i = 1:size(S, 1)
        id = sprintf('probe2/freqgrid/d_%s/Ts%g', S{i, 1}, Ts);
        L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {S{i, 2}}, 2);
        L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {S{i, 2}}, 2);
    end
end
for r = [0.5 0.95]
    for th = [0.1 0.5 1.5 2.8]
        d = [1 -2*r*cos(th) r^2];
        Gd = tf(sum(d), d, 0.1);
        id = sprintf('probe2/freqgrid/d_so_r%g_th%g', r, th);
        L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {Gd}, 2);
        L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {Gd}, 2);
    end
end
for p = [-0.5 -0.9 0.999]
    Gd = tf(1 - abs(p), [1 -p], 0.1);
    id = sprintf('probe2/freqgrid/d_fo_p%g', p);
    L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {Gd}, 2);
    L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {Gd}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_prescale()
% one change at a time from ss(-1, 1, 1, 0)
L = {};
P = {};
for b = [1e-6 1e-3 0.1 1 10 1e3 1e6]
    P(end+1, :) = {sprintf('n1_b%g', b), ss(-1, b, 1, 0)};
end
for c = [1e-3 0.1 10 1e3]
    P(end+1, :) = {sprintf('n1_c%g', c), ss(-1, 1, c, 0)};
end
for a = [-1e-3 -0.1 -10 -1e3 0.5]
    P(end+1, :) = {sprintf('n1_a%g', a), ss(a, 1, 1, 0)};
end
P(end+1, :) = {'n1_b100_a-100', ss(-100, 100, 1, 0)};
P(end+1, :) = {'n1_b100_c0.01', ss(-1, 100, 0.01, 0)};
P(end+1, :) = {'n1_D', ss(-1, 100, 1, 5)};
P(end+1, :) = {'n1_disc', ss(0.5, 100, 1, 0, 0.1)};
% second order, diagonal A: does each state follow the first-order rule?
for p = [1.5 10 100]
    P(end+1, :) = {sprintf('n2_diag_p%g', p), ss(diag([-1 -p]), [1; 1], [1 1], 0)};
    P(end+1, :) = {sprintf('n2_diag_p%g_b1e3', p), ss(diag([-1 -p]), [1; 1e3], [1 1], 0)};
end
P(end+1, :) = {'n2_diag_b1e3_c1e-3', ss(diag([-1 -10]), [1e3; 1], [1e-3 1], 0)};
% second order, one coupling term
for a12 = [1e-2 1 1e2]
    P(end+1, :) = {sprintf('n2_tri_a%g', a12), ss([-1 a12; 0 -2], [0; 1], [1 0], 0)};
    P(end+1, :) = {sprintf('n2_tril_a%g', a12), ss([-1 0; a12 -2], [1; 0], [0 1], 0)};
end
for i = 1:size(P, 1)
    L{end+1} = ip_ref_eval(['probe2/prescale/' P{i, 1}], 'prescale', {P{i, 2}}, 2);
end
% focus band
k1 = find(strcmp(P(:, 1), 'n1_b1000'), 1);
k2 = find(strcmp(P(:, 1), 'n2_diag_p100_b1e3'), 1);
B = {1e-3, 1e-2; 1e-2, 1; 0.1, 10; 10, 1e3; 1e2, 1e4};
for i = 1:size(B, 1)
    L{end+1} = ip_ref_eval(sprintf('probe2/prescale/n1_b1000/band_%g_%g', B{i, :}), ...
        'prescale', {P{k1, 2}, B(i, :)}, 2);
    L{end+1} = ip_ref_eval(sprintf('probe2/prescale/n2_diag_p100_b1e3/band_%g_%g', B{i, :}), ...
        'prescale', {P{k2, 2}, B(i, :)}, 2);
end
end

% ------------------------------------------------------------------------
function L = sec_timegrid()
L = {};
G = {};
for a = [0.3 2 3 5]
    G(end+1, :) = {sprintf('fo_a%g', a), tf(a, [1 a])};
end
for z = [0.2 0.4 0.7 1 1.5 3]
    G(end+1, :) = {sprintf('so_z%g', z), tf(1, [1 2*z 1])};
end
for z = [0.2 0.5 2 5]
    G(end+1, :) = {sprintf('zero_z%g', z), tf([1/z 1], [1 3 2]) * 2};
end
G(end+1, :) = {'third', tf(6, poly([-1 -2 -3]))};
G(end+1, :) = {'third_slow', tf(0.6, poly([-0.1 -2 -3]))};
G(end+1, :) = {'lead', tf([10 1], [1 1])};
for i = 1:size(G, 1)
    id = ['probe2/timegrid/' G{i, 1}];
    L{end+1} = ip_ref_eval([id '/step'], 'step', {G{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/stepinfo'], 'stepinfo', {G{i, 2}});
end
end
