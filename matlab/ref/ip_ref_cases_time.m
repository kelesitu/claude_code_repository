function cases = ip_ref_cases_time()
%IP_REF_CASES_TIME  Faz0b: step response and stepinfo.
rng(3103, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    S = ip_ref_sysset(Ts, {'ss1', 'ss22', 'ss_D0', 'static', 'tf1', 'tf22', ...
        'zpk1', 'dss1', 'genss', 'integ', 'unstable', 'marginal', 'repeated'});
    L = ip_ref_section(L, ['time/step/' tag], @() sec_step(S, tag, Ts));
    L = ip_ref_section(L, ['time/stepinfo/' tag], @() sec_stepinfo(S, tag, Ts));
end
L = ip_ref_section(L, 'time/stepinfo_data', @() sec_stepinfo_data());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_step(S, tag, Ts)
L = {};
if Ts == 0
    t = (0:0.01:6)';
else
    t = (0:Ts:6)';
end
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('time/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('step_auto'), 'step', {sys}, 2); %#ok<*AGROW>
    L{end+1} = ip_ref_eval(id('step_tfinal'), 'step', {sys, 4}, 2);
    L{end+1} = ip_ref_eval(id('step_t'), 'step', {sys, t}, 2);
    if isa(sys, 'ss')
        L{end+1} = ip_ref_eval(id('step_x'), 'step', {sys, t}, 3);
    end
end
end

% ------------------------------------------------------------------------
function L = sec_stepinfo(S, tag, Ts)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('time/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('stepinfo'), 'stepinfo', {sys});
    L{end+1} = ip_ref_eval(id('stepinfo_st5'), 'stepinfo', {sys, 'SettlingTimeThreshold', 0.05});
    L{end+1} = ip_ref_eval(id('stepinfo_rt'), 'stepinfo', {sys, 'RiseTimeLimits', [0.05 0.95]});
end
% second-order systems with known overshoot / damping
for zeta = [0.2 0.5 0.7 1 1.5]
    H = tf(4, [1 4 * zeta 4]);
    if Ts ~= 0
        H = c2d(H, Ts);
    end
    L{end+1} = ip_ref_eval(sprintf('time/stepinfo/second_order_z%g/%s', zeta, tag), 'stepinfo', {H});
    L{end+1} = ip_ref_eval(sprintf('time/step/second_order_z%g/%s', zeta, tag), 'step', {H}, 2);
end
% non-minimum phase (undershoot)
H = tf([-1 2], [1 3 2]);
if Ts ~= 0
    H = c2d(H, Ts);
end
L{end+1} = ip_ref_eval(['time/stepinfo/nonminphase/' tag], 'stepinfo', {H});
end

% ------------------------------------------------------------------------
function L = sec_stepinfo_data()
L = {};
t = (0:0.01:8)';
H = tf(4, [1 1.6 4]);
y = step(H, t);
L{end+1} = ip_ref_eval('time/stepinfo_data/yt', 'stepinfo', {y, t});
L{end+1} = ip_ref_eval('time/stepinfo_data/yt_yfinal', 'stepinfo', {y, t, 1});
L{end+1} = ip_ref_eval('time/stepinfo_data/yt_yfinal_st', 'stepinfo', {y, t, 1, 'SettlingTimeThreshold', 0.05});
L{end+1} = ip_ref_eval('time/stepinfo_data/y_only', 'stepinfo', {y});
y2 = [y, 0.5 * step(tf(1, [1 1]), t)];
L{end+1} = ip_ref_eval('time/stepinfo_data/two_columns', 'stepinfo', {y2, t});
% coarse sampling: interpolation inside stepinfo
tc = (0:0.25:8)';
L{end+1} = ip_ref_eval('time/stepinfo_data/coarse', 'stepinfo', {step(H, tc), tc});
end
