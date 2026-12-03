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
rng(3106, 'twister');
L = {};
L = ip_ref_section(L, 'probe/dss_explicit', @() sec_dss());
L = ip_ref_section(L, 'probe/improper_ss', @() sec_improper());
L = ip_ref_section(L, 'probe/minreal_rule', @() sec_minreal());
L = ip_ref_section(L, 'probe/pade', @() sec_pade());
L = ip_ref_section(L, 'probe/matched', @() sec_matched());
L = ip_ref_section(L, 'probe/margin', @() sec_margin());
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
