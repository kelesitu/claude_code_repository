function cases = ip_ref_cases_probe6()
%IP_REF_CASES_PROBE6  Round-17 probes: c2d / d2c / d2d of models with
%   time delays that are not multiples of the sample time.
%
%   ref_delay.mat settled zoh and foh for input / output delays and zoh for
%   internal delays. Open points:
%
%   probe6/c2d/tie_*     tustin and matched round fractional delays; a
%                        delay of exactly half a sample rounds up for SISO
%                        tf and ss, but the IODelay 0.05 (Ts = 0.1) of a
%                        2x2 tf rounded down. Ties and near-ties on every
%                        kind of delay and model size.
%   probe6/c2d/int_*     fractional internal delays with foh, zoh and
%                        tustin, also with feedthrough on the delay loop
%   probe6/c2d/imp_*     impulse with integer and fractional delays
%   probe6/c2d/thiran_*  FractDelayApproxOrder 1 and 2 (Thiran filters)
%   probe6/c2d/prewarp_* tustin with prewarping and delays
%   probe6/d2x/*         d2d to a sample time that makes delays
%                        fractional (zoh, tustin), d2c tustin / matched
%
%   Every model is a fixed textbook example. MATLAB's warnings are kept
%   (field warn).
L = {};
L = ip_ref_section(L, 'probe6/c2d', @sec_c2d);
L = ip_ref_section(L, 'probe6/d2x', @sec_d2x);
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_c2d()
s = tf('s');
G1 = tf(2, [1 3 2]);
G2 = tf([1 4], [1 2 5]);
Gb = tf([1 2], [1 3]);              % biproper: feedthrough on the loop
M2 = tf({1, [1 2]; 3, 1}, {[1 1], [1 3 2]; [1 4], [2 1]});
M = {};
% ties and near-ties (Ts = 0.1)
for T = [0.05 0.15 0.25 0.35 0.04 0.06]
    M(end+1, :) = {sprintf('tie_siso_io_%g', T), setp(G1, 'IODelay', T)}; %#ok<*AGROW>
end
M(end+1, :) = {'tie_siso_in', setp(G1, 'InputDelay', 0.05)};
M(end+1, :) = {'tie_siso_out', setp(G1, 'OutputDelay', 0.05)};
M(end+1, :) = {'tie_siso_inout', setp(setp(G1, 'InputDelay', 0.05), 'OutputDelay', 0.05)};
M(end+1, :) = {'tie_siso_zpk', setp(zpk(G1), 'IODelay', 0.05)};
M(end+1, :) = {'tie_mimo_io', setp(M2, 'IODelay', [0.05 0.15; 0.25 0.35])};
M(end+1, :) = {'tie_mimo_io_near', setp(M2, 'IODelay', [0.04 0.06; 0.14 0.16])};
M(end+1, :) = {'tie_mimo_in', setp(M2, 'InputDelay', [0.05; 0.15])};
M(end+1, :) = {'tie_mimo_out', setp(M2, 'OutputDelay', [0.05; 0.15])};
M(end+1, :) = {'tie_mimo_mixed', setp(setp(M2, 'InputDelay', [0.05; 0]), 'IODelay', [0 0.05; 0.05 0])};
M(end+1, :) = {'tie_row_io', setp(M2(1, :), 'IODelay', [0.05 0.05])};
M(end+1, :) = {'tie_col_io', setp(M2(:, 1), 'IODelay', [0.05; 0.05])};
M(end+1, :) = {'tie_mimo_zpk', setp(zpk(M2), 'IODelay', [0.05 0; 0 0.05])};
M(end+1, :) = {'tie_ss_in', setp(ss(G1), 'InputDelay', 0.05)};
M(end+1, :) = {'tie_ss_out', setp(ss(G1), 'OutputDelay', 0.15)};
M(end+1, :) = {'tie_ss_mimo', setp(setp(ss(M2), 'InputDelay', [0.05; 0.15]), 'OutputDelay', [0.25; 0])};
M(end+1, :) = {'tie_ss_int', feedback(ss(G1) * exp(-0.05 * s), 1)};
M(end+1, :) = {'tie_ss_int2', feedback(ss(G1) * exp(-0.25 * s), 1)};
% fractional internal delays
M(end+1, :) = {'int_g1', feedback(ss(G1) * exp(-0.33 * s), 1)};
M(end+1, :) = {'int_g1_io', setp(setp(feedback(ss(G1) * exp(-0.33 * s), 1), 'InputDelay', 0.07), 'OutputDelay', 0.02)};
M(end+1, :) = {'int_feedthrough', feedback(ss(Gb) * exp(-0.33 * s), 0.5)};
M(end+1, :) = {'int_two', feedback(ss(G1) * exp(-0.33 * s) * (1 + ss(G2) * exp(-0.17 * s)), 1)};
M(end+1, :) = {'int_tf_mimo', feedback(M2 * exp(-0.12 * s), eye(2))};
meths = {'zoh', 'foh', 'tustin', 'matched'};
L = {};
for i = 1:size(M, 1)
    x = M{i, 2};
    for k = 1:numel(meths)
        m = meths{k};
        if strncmp(M{i, 1}, 'tie_', 4) && strcmp(m, 'foh')
            continue;           % zoh / foh are exact (round 16); zoh kept as a check
        end
        if strcmp(m, 'matched') && ~isequal(size(x), [1 1])
            continue;
        end
        L{end+1} = ip_ref_eval(sprintf('probe6/c2d/%s/%s', M{i, 1}, m), 'c2d', {x, 0.1, m});
    end
end
% impulse
for T = [0.3 0.33]
    L{end+1} = ip_ref_eval(sprintf('probe6/c2d/imp_tf_%g/impulse', T), 'c2d', ...
        {setp(G1, 'InputDelay', T), 0.1, 'impulse'});
    L{end+1} = ip_ref_eval(sprintf('probe6/c2d/imp_ss_%g/impulse', T), 'c2d', ...
        {setp(ss(G1), 'OutputDelay', T), 0.1, 'impulse'});
end
L{end+1} = ip_ref_eval('probe6/c2d/imp_int/impulse', 'c2d', ...
    {feedback(ss(G1) * exp(-0.33 * s), 1), 0.1, 'impulse'});
% Thiran filters
for N = [1 2]
    for m = {'tustin', 'matched'}
        o = c2dOptions('Method', m{1}, 'FractDelayApproxOrder', N);
        L{end+1} = ip_ref_eval(sprintf('probe6/c2d/thiran_tf_n%d/%s', N, m{1}), 'c2d', ...
            {setp(G1, 'InputDelay', 0.33), 0.1, o});
        L{end+1} = ip_ref_eval(sprintf('probe6/c2d/thiran_io_n%d/%s', N, m{1}), 'c2d', ...
            {setp(G1, 'IODelay', 0.27), 0.1, o});
        if strcmp(m{1}, 'tustin')
            L{end+1} = ip_ref_eval(sprintf('probe6/c2d/thiran_ss_n%d/%s', N, m{1}), 'c2d', ...
                {setp(setp(ss(G1), 'InputDelay', 0.33), 'OutputDelay', 0.12), 0.1, o});
            L{end+1} = ip_ref_eval(sprintf('probe6/c2d/thiran_int_n%d/%s', N, m{1}), 'c2d', ...
                {feedback(ss(G1) * exp(-0.33 * s), 1), 0.1, o});
        end
    end
end
o = c2dOptions('Method', 'zoh', 'FractDelayApproxOrder', 2);
L{end+1} = ip_ref_eval('probe6/c2d/thiran_zoh_n2/zoh', 'c2d', {setp(G1, 'InputDelay', 0.33), 0.1, o});
L{end+1} = ip_ref_eval('probe6/c2d/thiran_zohint_n2/zoh', 'c2d', ...
    {feedback(ss(G1) * exp(-0.33 * s), 1), 0.1, o});
% prewarp
o = c2dOptions('Method', 'tustin', 'PrewarpFrequency', 3);
L{end+1} = ip_ref_eval('probe6/c2d/prewarp_tf/tustin', 'c2d', {setp(G1, 'InputDelay', 0.33), 0.1, o});
L{end+1} = ip_ref_eval('probe6/c2d/prewarp_int/tustin', 'c2d', ...
    {feedback(ss(G1) * exp(-0.33 * s), 1), 0.1, o});
end

% ------------------------------------------------------------------------
function L = sec_d2x()
Gd = tf([0.5 0.1], [1 -0.9], 0.1);
Sd = ss(Gd);
M = {};
M(end+1, :) = {'tf_in3', setp(Gd, 'InputDelay', 3)};
M(end+1, :) = {'tf_io5', setp(Gd, 'IODelay', 5)};
M(end+1, :) = {'ss_in3_out1', setp(setp(Sd, 'InputDelay', 3), 'OutputDelay', 1)};
M(end+1, :) = {'ss_int3', feedback(setp(Sd, 'InputDelay', 3), 1)};
L = {};
for i = 1:size(M, 1)
    x = M{i, 2};
    for Ts = [0.2 0.25 0.05]
        for m = {'zoh', 'tustin'}
            L{end+1} = ip_ref_eval(sprintf('probe6/d2x/%s/d2d_%g_%s', M{i, 1}, Ts, m{1}), ...
                'd2d', {x, Ts, m{1}});
        end
    end
    for m = {'zoh', 'tustin', 'matched'}
        if strcmp(m{1}, 'matched') && strncmp(M{i, 1}, 'ss_int', 6)
            continue;
        end
        L{end+1} = ip_ref_eval(sprintf('probe6/d2x/%s/d2c_%s', M{i, 1}, m{1}), 'd2c', {x, m{1}});
    end
end
end

function x = setp(x, name, v)
x.(name) = v;
end
