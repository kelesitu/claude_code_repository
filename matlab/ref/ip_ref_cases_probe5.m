function cases = ip_ref_cases_probe5()
%IP_REF_CASES_PROBE5  Round-16 probes: which phase crossings allmargin
%   lists for continuous models with time delays.
%
%   With a delay the phase of L(jw) falls without bound, so there are
%   infinitely many phase crossings; MATLAB lists only those up to some
%   frequency. In ref_delay.mat no single frequency, gain or phase limit
%   explains the lists (G2 = (s+4)/(s^2+2s+5) with InputDelay 0.4 stops
%   before 428.0, with OutputDelay 0.15 it lists 429.35). These sweeps
%   show how the limit depends on the delay, the gain, the dynamics and
%   their frequency scale:
%
%   probe5/margin/static_*   k*exp(-tau*s)
%   probe5/margin/lag_*      a/(s+a)*exp(-tau*s)
%   probe5/margin/g1_*       2/(s^2+3s+2)*exp(-tau*s), tau from 0.05 to 1
%   probe5/margin/g2_*       (s+4)/(s^2+2s+5)*exp(-tau*s), same taus
%   probe5/margin/g2gain_*   c*G2 with InputDelay 0.4
%   probe5/margin/g2scale_*  G2(s/a) with InputDelay 0.4/a (the G2 case
%                            with every frequency multiplied by a)
%   probe5/margin/g2where_*  G2 with the delay 0.3 as InputDelay,
%                            OutputDelay, IODelay and on an ss model
%   probe5/margin/other_*    integrator, third-order lag, biproper model
%                            (|L| -> 1), internal delay
%
%   Only allmargin(L) is recorded.
L = {};
L = ip_ref_section(L, 'probe5/margin', @() sec_margin());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_margin()
s = tf('s');
G1 = tf(2, [1 3 2]);
G2 = tf([1 4], [1 2 5]);
G = {};
L = {};
for tau = [0.03 0.1 0.3 1 3]
    for k = [0.5 1 2]
        G(end+1, :) = {sprintf('static_t%g_k%g', tau, k), k * exp(-tau * s)}; %#ok<*AGROW>
    end
end
for a = [0.1 1 10]
    for tau = [0.1 0.3 1]
        G(end+1, :) = {sprintf('lag_a%g_t%g', a, tau), tf(a, [1 a]) * exp(-tau * s)};
    end
end
taus = [0.05 0.1 0.15 0.2 0.25 0.3 0.35 0.4 0.5 0.7 1];
for tau = taus
    G(end+1, :) = {sprintf('g1_t%g', tau), G1 * exp(-tau * s)};
end
for tau = taus
    G(end+1, :) = {sprintf('g2_t%g', tau), G2 * exp(-tau * s)};
end
for c = [0.01 0.1 10 100]
    G(end+1, :) = {sprintf('g2gain_c%g', c), setp(c * G2, 'InputDelay', 0.4)};
end
for a = [0.01 0.1 10 100]
    Ga = tf([1 4 * a], [1 2 * a 5 * a^2]);       % G2(s/a) up to the gain a
    G(end+1, :) = {sprintf('g2scale_a%g', a), setp(Ga / a, 'InputDelay', 0.4 / a)};
end
G(end+1, :) = {'g2where_in', setp(G2, 'InputDelay', 0.3)};
G(end+1, :) = {'g2where_out', setp(G2, 'OutputDelay', 0.3)};
G(end+1, :) = {'g2where_io', setp(G2, 'IODelay', 0.3)};
G(end+1, :) = {'g2where_ss', setp(ss(G2), 'InputDelay', 0.3)};
G(end+1, :) = {'g2where_split', setp(setp(G2, 'InputDelay', 0.1), 'OutputDelay', 0.2)};
G(end+1, :) = {'other_int', tf(1, [1 0]) * exp(-0.3 * s)};
G(end+1, :) = {'other_lag3', tf(1, [1 3 3 1]) * exp(-0.3 * s)};
G(end+1, :) = {'other_biprop', tf([0.5 2], [1 1]) * exp(-0.3 * s)};
G(end+1, :) = {'other_internal', feedback(ss(G1) * exp(-0.3 * s), 1)};
G(end+1, :) = {'other_internal2', ss(G1) * exp(-0.3 * s) + 0.5 * ss(G2) * exp(-0.1 * s)};
for i = 1:size(G, 1)
    id = ['probe5/margin/' G{i, 1}];
    L{end+1} = ip_ref_eval([id '/allmargin'], 'allmargin', {G{i, 2}});
end
end

function x = setp(x, name, v)
x.(name) = v;
end
