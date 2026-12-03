function cases = ip_ref_cases_probe()
%IP_REF_CASES_PROBE  Round-6 probes: MATLAB rules that the earlier
%   reference data left open (random and structured systems only).
%
%   probe/dss_explicit  explicit form of descriptor models with a
%                       singular E (ss(sys,'explicit'), ssdata, ctrb,
%                       obsv): which basis MATLAB keeps
%   probe/improper_ss   ss realization of improper tf models (dssdata):
%                       the scaling of the polynomial part
%   probe/minreal_rule  minreal decisions for weakly controllable modes at
%                       several orders (the tolerance rule's dependence on
%                       the model size)
%   probe/pade          pade(T, N) with one output, and its product with a
%                       model (as used in your code)
%   probe/matched       c2d/d2c 'matched' with a root at s = 0 (z = 1) at
%                       several sample times: the frequency where the
%                       gain is matched
%   probe/margin        allmargin rules left open by round 5: the extra
%                       delay margin entries of discrete loops, roots at
%                       s = 0, non-square MIMO, bandwidth with zero DC gain
%   probe/timegrid      step(sys) and stepinfo(sys) on simple structured
%                       models: MATLAB's automatic time step and horizon
%                       (scale, gain, mode weights, damping, repeated
%                       poles, integrators, Tfinal, sample time)
%   probe/freqgrid      [H, w] = freqresp(sys) and [sv, w] = sigma(sys)
%                       without a frequency vector on simple models:
%                       MATLAB's automatic frequency grid
%   probe/prescale      [scaledsys, info] = prescale(sys) on random badly
%                       scaled models (orders 2-8, MIMO, discrete,
%                       descriptor), with B and C scaled separately: the
%                       scaling rule and the default accuracy grid
rng(3106, 'twister');
L = {};
L = ip_ref_section(L, 'probe/dss_explicit', @() sec_dss());
L = ip_ref_section(L, 'probe/improper_ss', @() sec_improper());
L = ip_ref_section(L, 'probe/minreal_rule', @() sec_minreal());
L = ip_ref_section(L, 'probe/pade', @() sec_pade());
L = ip_ref_section(L, 'probe/matched', @() sec_matched());
L = ip_ref_section(L, 'probe/margin', @() sec_margin());
L = ip_ref_section(L, 'probe/timegrid', @() sec_timegrid());
L = ip_ref_section(L, 'probe/freqgrid', @() sec_freqgrid());
L = ip_ref_section(L, 'probe/prescale', @() sec_prescale());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_dss()
L = {};
% structured singular E (index 1): position of the zero, scaling,
% orthogonal mixing; A with a nonsingular algebraic block
[Q1, ~] = qr(randn(3));
[Q2, ~] = qr(randn(3));
A0 = randn(3) - 2 * eye(3);
A0(3, 3) = 1.5;
Es = {'diag110', diag([1 1 0]); ...
      'diag230', diag([2 3 0]); ...
      'diag101', diag([1 0 1]); ...
      'diag011', diag([0 1 1]); ...
      'rot_left', Q1 * diag([1 1 0]); ...
      'rot_right', diag([1 1 0]) * Q2; ...
      'rot_both', Q1 * diag([1 1 0]) * Q2; ...
      'upper', [1 2 0; 0 1 0; 0 0 0]};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    for i = 1:size(Es, 1)
        E = Es{i, 2};
        A = A0;
        if strcmp(Es{i, 1}, 'diag101')
            A = A0([1 3 2], [1 3 2]);      % algebraic state in the middle
        elseif strcmp(Es{i, 1}, 'diag011')
            A = A0([3 1 2], [3 1 2]);
        end
        if Ts ~= 0
            A = 0.3 * A;
        end
        sys = dss(A, randn(3, 1), randn(1, 3), randn, E, Ts);
        add(sprintf('probe/dss_explicit/%s/%s', Es{i, 1}, tag), sys);
        % same model, A scaled by 10 (and E by 10): explicit form unchanged
        add(sprintf('probe/dss_explicit/%s_x10/%s', Es{i, 1}, tag), ...
            dss(10 * sys.A, sys.B, sys.C, sys.D, 10 * sys.E, Ts));
    end
    % MIMO, two algebraic states
    E = blkdiag(eye(2), zeros(2));
    A = randn(4) - 2 * eye(4);
    A(3:4, 3:4) = [1 0.5; -0.3 2];
    if Ts ~= 0
        A = 0.3 * A;
    end
    add(['probe/dss_explicit/mimo22/' tag], dss(A, randn(4, 2), randn(2, 4), randn(2), E, Ts));
    % random index-1 models, and an ill-conditioned but invertible E
    for k = 1:3
        add(sprintf('probe/dss_explicit/rdss%d/%s', k, tag), ip_ref_rdss(2 + k, 1, 1, 1, Ts, 'zero'));
    end
    add(['probe/dss_explicit/illcond/' tag], dss(A0, randn(3, 1), randn(1, 3), 0, ...
        diag([1 1 1e-9]), Ts));
end

    function add(id, sys)
        L{end+1} = ip_ref_eval([id '/explicit'], 'ss', {sys, 'explicit'});
        L{end+1} = ip_ref_eval([id '/ssdata'], 'ssdata', {sys}, 4);
        L{end+1} = ip_ref_eval([id '/ctrb'], 'ctrb', {sys});
        L{end+1} = ip_ref_eval([id '/obsv'], 'obsv', {sys});
    end
end

% ------------------------------------------------------------------------
function L = sec_improper()
L = {};
% SISO: numerator degree above the denominator degree by 1..3, random and
% badly scaled coefficients, pure polynomials
for k = 1:12
    nd = mod(k - 1, 3) + 1;          % denominator degree 1..3
    r = mod(k - 1, 3) + 1;           % excess degree 1..3
    sc = 10 ^ (2 * randn);
    num = sc * randn(1, nd + r + 1);
    den = [1, randn(1, nd) + 1];
    G = tf(num, den);
    L{end+1} = ip_ref_eval(sprintf('probe/improper_ss/siso%d', k), 'ss', {G}); %#ok<*AGROW>
end
for k = 1:4
    L{end+1} = ip_ref_eval(sprintf('probe/improper_ss/poly%d', k), 'ss', {tf(randn(1, k + 1), 1)});
end
L{end+1} = ip_ref_eval('probe/improper_ss/lead', 'ss', {tf([2 3 1], [0.5 1])});
L{end+1} = ip_ref_eval('probe/improper_ss/nonmonic', 'ss', {tf([1 0 0 4], [3 2])});
% SIMO and MISO
G = [tf(randn(1, 3), [1 2]); tf(randn(1, 2), [1 1 3])];
L{end+1} = ip_ref_eval('probe/improper_ss/simo', 'ss', {G});
G = [tf(randn(1, 4), [1 2 5]), tf(1, [1 3])];
L{end+1} = ip_ref_eval('probe/improper_ss/miso', 'ss', {G});
% zpk form of an improper model
L{end+1} = ip_ref_eval('probe/improper_ss/zpk', 'ss', {zpk([-1 -2 -3], -4, 2.5)});
% discrete improper (z - 0.5)^2 / (z - 0.2)
L{end+1} = ip_ref_eval('probe/improper_ss/discrete', 'ss', {tf([1 -1 0.25], [1 -0.2], 0.1)});
end

% ------------------------------------------------------------------------
function L = sec_minreal()
% one state driven only through B(n) = e, all other couplings random;
% e near the default threshold, several orders and two input counts
L = {};
for Ts = [0 0.1]
    for n = [2 3 6 8]
        for m = [1 2]
            [A, B, C, D] = ip_ref_rabcd(n, 1, m, Ts);
            A(n, 1:n-1) = 0;
            for e = 10 .^ (-5.5:-0.5:-8.5)
                Be = B;
                Be(n, :) = e;
                S = ss(A, Be, C, D, Ts);
                id = sprintf('probe/minreal_rule/n%d_m%d/e%.1f/Ts%g', n, m, log10(e), Ts);
                L{end+1} = ip_ref_eval(id, 'minreal', {S});
            end
        end
    end
    % and an unobservable-side version (C(n) = e, A(1:n-1, n) = 0)
    [A, B, C, D] = ip_ref_rabcd(5, 1, 1, Ts);
    A(1:4, 5) = 0;
    for e = 10 .^ (-5.5:-0.5:-8.5)
        Ce = C;
        Ce(5) = e;
        id = sprintf('probe/minreal_rule/unobsv_n5/e%.1f/Ts%g', log10(e), Ts);
        L{end+1} = ip_ref_eval(id, 'minreal', {ss(A, B, Ce, D, Ts)});
    end
end
end

% ------------------------------------------------------------------------
function L = sec_pade()
L = {};
G = tf(2, [1 3]);
for T = [0.1 0.7]
    for N = [1 2 4]
        id = sprintf('probe/pade/T%g/N%d', T, N);
        % one output, as in  G * pade(T, N)
        L{end+1} = ip_ref_eval([id '/1out'], 'pade', {T, N});
        L{end+1} = ip_ref_eval([id '/product'], 'mtimes', {G, pade(T, N)});
        [num, den] = pade(T, N);
        L{end+1} = ip_ref_eval([id '/tf_product'], 'mtimes', {G, tf(num, den)});
    end
end
end

% ------------------------------------------------------------------------
function L = sec_matched()
L = {};
% the gain is matched at s = 0 unless a root is there; the shifted point
% (s0 = 0.01 at Ts = 0.1 in the round-5 data) is measured at other Ts
for Ts = [0.02 0.5 2]
    id = sprintf('probe/matched/Ts%g', Ts);
    L{end+1} = ip_ref_eval([id '/integ'], 'c2d', {zpk([], 0, 3), Ts, 'matched'});
    L{end+1} = ip_ref_eval([id '/integ_lag'], 'c2d', {zpk(-2, [0 -1 -5], 4), Ts, 'matched'});
    L{end+1} = ip_ref_eval([id '/diff'], 'c2d', {zpk(0, [-1 -3], 2), Ts, 'matched'});
    L{end+1} = ip_ref_eval([id '/d2c_integ'], 'd2c', {zpk(0.5, [1 0.3], 2, Ts), 'matched'});
    L{end+1} = ip_ref_eval([id '/plain'], 'c2d', {zpk(-2, [-1 -4], 3), Ts, 'matched'});
end
end

% ------------------------------------------------------------------------
function L = sec_margin()
L = {};
% discrete loops: one sample of delay destabilizes (or not) with fractional
% delay margins below and above 1, Nyquist gain of either sign
G = {'lowpm',   tf(2.5, [1 2 2 1]); ...
     'midpm',   tf(1.2, [1 1.2 0.5]); ...
     'highpm',  tf(0.8, [1 1]); ...
     'negnyq',  tf([-0.9 0.4], [1 0.5 0.3]); ...
     'bigD',    tf([1.5 0.2 1], [1 0.8 1]); ...
     'bigDneg', tf([-1.4 0 1], [1 1.1 0.6])};
for i = 1:size(G, 1)
    for Ts = [0.1 0.5]
        Gd = c2d(G{i, 2}, Ts);
        id = sprintf('probe/margin/%s/Ts%g', G{i, 1}, Ts);
        L{end+1} = ip_ref_eval([id '/allmargin'], 'allmargin', {Gd});
        L{end+1} = ip_ref_eval([id '/delay1'], 'isstable', {feedback(Gd * tf(1, [1 0], Ts), 1)});
    end
    L{end+1} = ip_ref_eval(sprintf('probe/margin/%s/Ts0/allmargin', G{i, 1}), 'allmargin', {G{i, 2}});
end
% roots at s = 0: differentiator, integrator with a zero at 0, -1/s^2
L{end+1} = ip_ref_eval('probe/margin/diff/allmargin', 'allmargin', {tf([-2 0], [1 3 2])});
L{end+1} = ip_ref_eval('probe/margin/negint2/allmargin', 'allmargin', {tf(-1, [1 1 0 0])});
L{end+1} = ip_ref_eval('probe/margin/improper/allmargin', 'allmargin', {tf([-1 2 1], [1 3])});
L{end+1} = ip_ref_eval('probe/margin/improper/margin', 'margin', {tf([-1 2 1], [1 3])}, 4);
% non-square and 3x3 MIMO
L{end+1} = ip_ref_eval('probe/margin/mimo23/allmargin', 'allmargin', {rss(3, 2, 3)});
L{end+1} = ip_ref_eval('probe/margin/mimo33/allmargin', 'allmargin', {0.5 * rss(4, 3, 3)});
% bandwidth with zero DC gain, getGainCrossover of an improper model
L{end+1} = ip_ref_eval('probe/margin/bw_dc0', 'bandwidth', {tf([1 0], [1 2])});
L{end+1} = ip_ref_eval('probe/margin/gc_improper', 'getGainCrossover', {tf([1 2 3], [1 2]), 4});
end

% ------------------------------------------------------------------------
function L = sec_timegrid()
L = {};
G = timegrid_models();
for i = 1:size(G, 1)
    id = ['probe/timegrid/' G{i, 1}];
    L{end+1} = ip_ref_eval([id '/step'], 'step', {G{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/stepinfo'], 'stepinfo', {G{i, 2}});
end
% discrete versions (ZOH) at two sample times
names = {'fo_a1', 'fo_a10', 'two_r10', 'fast_w0.03', 'fast_w0.3', 'so_z0.1', ...
         'so_z0.5', 'so_z0.9', 'rep2', 'unst1', 'static2', 'mimo_diag'};
for Ts = [0.1 1]
    for i = 1:numel(names)
        k = find(strcmp(G(:, 1), names{i}), 1);
        Gd = c2d(G{k, 2}, Ts);
        id = sprintf('probe/timegrid/%s/Ts%g', names{i}, Ts);
        L{end+1} = ip_ref_eval([id '/step'], 'step', {Gd}, 2);
        L{end+1} = ip_ref_eval([id '/stepinfo'], 'stepinfo', {Gd});
    end
end
% discrete first-order models given directly in z
for p = [0.5 0.9 0.99]
    Gd = tf(1 - p, [1 -p], 1);
    id = sprintf('probe/timegrid/zfo_p%g', p);
    L{end+1} = ip_ref_eval([id '/step'], 'step', {Gd}, 2);
    L{end+1} = ip_ref_eval([id '/stepinfo'], 'stepinfo', {Gd});
end
L{end+1} = ip_ref_eval('probe/timegrid/zint/step', 'step', {tf(1, [1 -1], 1)}, 2);
% Tfinal given: time step and the point limit
k1 = find(strcmp(G(:, 1), 'fo_a1'), 1);
k10 = find(strcmp(G(:, 1), 'fo_a10'), 1);
kz = find(strcmp(G(:, 1), 'so_z0.1'), 1);
for Tf = [0.5 10 100 1000]
    L{end+1} = ip_ref_eval(sprintf('probe/timegrid/fo_a1/Tf%g', Tf), 'step', {G{k1, 2}, Tf}, 2);
end
L{end+1} = ip_ref_eval('probe/timegrid/fo_a10/Tf1000', 'step', {G{k10, 2}, 1000}, 2);
L{end+1} = ip_ref_eval('probe/timegrid/so_z0.1/Tf3', 'step', {G{kz, 2}, 3}, 2);
L{end+1} = ip_ref_eval('probe/timegrid/fo_a1/Ts0.1/Tf1000', 'step', {c2d(G{k1, 2}, 0.1), 1000}, 2);
end

function G = timegrid_models()
G = {};
% first order: time scale, gain, sign, feedthrough
for a = [0.1 1 10]
    G(end+1, :) = {sprintf('fo_a%g', a), tf(a, [1 a])}; %#ok<*AGROW>
end
G(end+1, :) = {'fo_k0.01', tf(0.01, [1 1])};
G(end+1, :) = {'fo_k100', tf(100, [1 1])};
G(end+1, :) = {'fo_neg', tf(-1, [1 1])};
G(end+1, :) = {'fo_D', tf([1 2], [1 1])};
% two real poles with unit DC gain; a fast mode with a varying weight
for r = [1.5 3 10 100]
    G(end+1, :) = {sprintf('two_r%g', r), tf(r, conv([1 1], [1 r]))};
end
for c = [0.001 0.01 0.03 0.1 0.3 1]
    G(end+1, :) = {sprintf('fast_w%g', c), tf(1, [1 1]) + c * tf(10, [1 10])};
end
% second order, wn = 1
for z = [0.05 0.1 0.3 0.5 0.6 0.8 0.9]
    G(end+1, :) = {sprintf('so_z%g', z), tf(1, [1 2*z 1])};
end
% repeated and nearly repeated poles
G(end+1, :) = {'rep2', tf(1, [1 2 1])};
G(end+1, :) = {'rep3', zpk([], [-1 -1 -1], 1)};
G(end+1, :) = {'near_rep', zpk([], [-1 -1.001], 1.001)};
G(end+1, :) = {'near_rep10', zpk([], [-1 -1.1], 1.1)};
G(end+1, :) = {'jordan', ss([-1 1; 0 -1], [0; 1], [1 0], 0)};
% integrators, undamped modes, unstable poles
G(end+1, :) = {'int1', tf(1, [1 0])};
G(end+1, :) = {'int2', tf(1, [1 0 0])};
G(end+1, :) = {'int_lag', tf(1, [1 1 0])};
G(end+1, :) = {'int_fast', tf(10, [1 10 0])};
G(end+1, :) = {'osc', tf(1, [1 0 1])};
G(end+1, :) = {'osc_lag', tf(1, conv([1 0 1], [1 1]))};
G(end+1, :) = {'unst1', tf(1, [1 -1])};
G(end+1, :) = {'unst0.1', tf(1, [1 -0.1])};
G(end+1, :) = {'unst_fast', tf(1, conv([1 -1], [1 10]))};
% static gains
G(end+1, :) = {'static2', tf(2)};
G(end+1, :) = {'static0', tf(0)};
% MIMO: one grid for all channels, weak channel
G(end+1, :) = {'mimo_diag', blkdiag(tf(1, [1 1]), tf(10, [1 10]))};
G(end+1, :) = {'mimo_weak', [tf(1, [1 1]); 0.001 * tf(10, [1 10])]};
end

% ------------------------------------------------------------------------
function L = sec_freqgrid()
L = {};
F = {'fo_a1',      tf(1, [1 1]); ...
     'fo_a0.01',   tf(0.01, [1 0.01]); ...
     'fo_a100',    tf(100, [1 100]); ...
     'so_z0.05',   tf(1, [1 0.1 1]); ...
     'so_z0.5',    tf(1, [1 1 1]); ...
     'so_wn100',   tf(1e4, [1 20 1e4]); ...
     'leadlag',    tf([1 1], [1 100]); ...
     'two_far',    zpk([], [-0.01 -100], 1); ...
     'cplx_zero',  tf([1 0.04 4], [1 3 2]); ...
     'int1',       tf(1, [1 0]); ...
     'int2',       tf(1, [1 0 0]); ...
     'int_lag',    tf(1, [1 1 0]); ...
     'diff',       tf([1 0], [1 1]); ...
     'improper',   tf([1 1], 1); ...
     'static',     tf(2); ...
     'mimo',       blkdiag(tf(1, [1 1]), tf(1, [1 100]))};
for i = 1:size(F, 1)
    id = ['probe/freqgrid/' F{i, 1}];
    L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {F{i, 2}}, 2);
    L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {F{i, 2}}, 2);
end
names = {'fo_a1', 'fo_a100', 'so_z0.05', 'so_z0.5', 'two_far', 'int1', 'static', 'mimo'};
for Ts = [0.1 1]
    for i = 1:numel(names)
        k = find(strcmp(F(:, 1), names{i}), 1);
        Gd = c2d(F{k, 2}, Ts);
        id = sprintf('probe/freqgrid/%s/Ts%g', names{i}, Ts);
        L{end+1} = ip_ref_eval([id '/freqresp'], 'freqresp', {Gd}, 2);
        L{end+1} = ip_ref_eval([id '/sigma'], 'sigma', {Gd}, 2);
    end
end
% sigma with a frequency range {wmin, wmax}
L{end+1} = ip_ref_eval('probe/freqgrid/so_z0.05/range', 'sigma', {F{4, 2}, {0.1, 10}}, 2);
L{end+1} = ip_ref_eval('probe/freqgrid/fo_a1/range', 'sigma', {F{1, 2}, {1e-3, 1e3}}, 2);
end

% ------------------------------------------------------------------------
function L = sec_prescale()
% random models with a badly scaled state basis; the same model with B or
% C multiplied by a power of 10 (weighting of B and C); 2-by-2 structured
% models; discrete and descriptor models; focus bands
L = {};
k = 0;
for n = [2 3 4 5 6 8]
    for io = [1 1; 2 1; 1 2; 2 3]'
        k = k + 1;
        G = ip_ref_rss(n, io(1), io(2), 0);
        G = ss2ss(G, diag(10 .^ (2 * randn(n, 1))));
        id = sprintf('probe/prescale/r%d_n%d_%dx%d', k, n, io(1), io(2));
        L{end+1} = ip_ref_eval(id, 'prescale', {G}, 2);
    end
end
G0 = ss2ss(ip_ref_rss(4, 1, 1, 0), diag(10 .^ [-2 0 1 3]));
for e = [-6 -3 -1 1 3 6]
    Gb = ss(G0.A, G0.B * 10^e, G0.C, G0.D);
    Gc = ss(G0.A, G0.B, G0.C * 10^e, G0.D);
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/Bx1e%d', e), 'prescale', {Gb}, 2);
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/Cx1e%d', e), 'prescale', {Gc}, 2);
end
L{end+1} = ip_ref_eval('probe/prescale/Ascale1e3', 'prescale', ...
    {ss(1e3 * G0.A, G0.B, G0.C, G0.D)}, 2);
L{end+1} = ip_ref_eval('probe/prescale/Ascale1e-3', 'prescale', ...
    {ss(1e-3 * G0.A, G0.B, G0.C, G0.D)}, 2);
for a12 = [1e-4 1e-2 1 1e2 1e4]
    A = [-1 a12; -1 / a12 -2];
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/two_a12_%g', a12), 'prescale', ...
        {ss(A, [1; 0], [0 1], 0)}, 2);
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/two_b_%g', a12), 'prescale', ...
        {ss([-1 1; -1 -2], [a12; 1], [1 1], 0)}, 2);
end
for i = 1:4
    Gd = ss2ss(ip_ref_rss(3 + i, 1, 1, 0.1 * i), diag(10 .^ (2 * randn(3 + i, 1))));
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/disc%d', i), 'prescale', {Gd}, 2);
    Ge = ip_ref_rdss(2 + i, 0, 1, 1, 0, 'zero');
    L{end+1} = ip_ref_eval(sprintf('probe/prescale/dss%d', i), 'prescale', {Ge}, 2);
end
L{end+1} = ip_ref_eval('probe/prescale/band_low', 'prescale', {G0, {1e-3, 1e-1}}, 2);
L{end+1} = ip_ref_eval('probe/prescale/band_high', 'prescale', {G0, {10, 1e4}}, 2);
L{end+1} = ip_ref_eval('probe/prescale/band_odd', 'prescale', {G0, {0.3, 70}}, 2);
L{end+1} = ip_ref_eval('probe/prescale/static', 'prescale', {ss(2)}, 2);
end
