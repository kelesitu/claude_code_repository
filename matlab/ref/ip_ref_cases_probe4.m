function cases = ip_ref_cases_probe4()
%IP_REF_CASES_PROBE4  Round-9 probes: the settling test behind the
%   automatic step horizon of stable models (structured systems only).
%
%   Round 8 fixed the structure of the horizon (blocks of 10 samples up
%   to the settled block k; step returns floor(1.15*10k) steps), but no
%   single error tolerance explains k: a first-order lag needs k = 17, a
%   lag with a second, faster pole only k = 11, and a weak fast mode
%   moves a lag from k = 17 to 19 and then down to 10. These
%   one-parameter sweeps show where k jumps:
%
%   probe4/timegrid/fast_w*   1/(s+1) + c*10/(s+10), weight c of the fast
%                             mode from 0.002 to 0.15
%   probe4/timegrid/zero_z*   2*(s/z+1)/((s+1)(s+2)), the zero moving
%                             through and away from the cancellation at 2
%   probe4/timegrid/fo2_b*    b/((s+1)(s+b)), the second pole from 1.2
%                             to 80
%   probe4/timegrid/slow_w*   1/(s+1) + w*0.1/(s+0.1), weight w of a slow
%                             mode
%   probe4/timegrid/so_z*     1/(s^2+2 zeta s+1), zeta from 0.55 to 0.72
%                             in steps of 0.01
%   probe4/timegrid/real2_*   the same lag as a 2-state ss model with the
%                             slow and fast states scaled differently
%
%   Only [y, t] = step(sys) is recorded.
L = {};
L = ip_ref_section(L, 'probe4/timegrid', @() sec_timegrid());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_timegrid()
L = {};
G = {};
for c = [0.002 0.005 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09 0.1 0.12 0.15]
    G(end+1, :) = {sprintf('fast_w%g', c), tf(1, [1 1]) + c * tf(10, [1 10])}; %#ok<*AGROW>
end
for z = [1.2 1.5 1.8 1.9 1.95 1.99 2.01 2.05 2.1 2.2 2.5 3 4 7 10 20 50]
    G(end+1, :) = {sprintf('zero_z%g', z), tf([1/z 1], [1 3 2]) * 2};
end
for b = [1.2 2 2.5 4 6 8 12 15 20 25 35 40 50 60 80]
    G(end+1, :) = {sprintf('fo2_b%g', b), tf(b, conv([1 1], [1 b]))};
end
for w = [0.002 0.003 0.005 0.007 0.02 0.03 0.05 0.2]
    G(end+1, :) = {sprintf('slow_w%g', w), tf(1, [1 1]) + w * tf(0.1, [1 0.1])};
end
for z = 0.55:0.01:0.72
    G(end+1, :) = {sprintf('so_z%.2f', z), tf(1, [1 2*z 1])};
end
% one transfer function 10/((s+1)(s+10)) as modal ss models whose states
% are scaled differently (same output, different state trajectories)
for d = [1e-3 1 1e3]
    G(end+1, :) = {sprintf('real2_d%g', d), ss(diag([-1 -10]), [10/9; -10/9 * d], [1 1/d], 0)};
end
for i = 1:size(G, 1)
    id = ['probe4/timegrid/' G{i, 1}];
    L{end+1} = ip_ref_eval([id '/step'], 'step', {G{i, 2}}, 2);
end
end
