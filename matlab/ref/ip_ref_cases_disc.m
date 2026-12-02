function cases = ip_ref_cases_disc()
%IP_REF_CASES_DISC  Faz0b: c2d, d2c, d2d, pade, prescale.
rng(3104, 'twister');
L = {};
L = ip_ref_section(L, 'disc/c2d', @() sec_c2d());
L = ip_ref_section(L, 'disc/d2c', @() sec_d2c());
L = ip_ref_section(L, 'disc/d2d', @() sec_d2d());
L = ip_ref_section(L, 'disc/pade', @() sec_pade());
L = ip_ref_section(L, 'disc/prescale', @() sec_prescale());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_c2d()
L = {};
S = ip_ref_sysset(0, {'ss1', 'ss22', 'ss_D0', 'static', 'tf1', 'tf22', 'zpk1', ...
    'zpk21', 'dss1', 'genss', 'integ', 'unstable', 'marginal', 'improper', 'repeated'});
methods = {'zoh', 'foh', 'impulse', 'tustin', 'matched'};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('disc/%s/%s', op, nm);
    L{end+1} = ip_ref_eval(id('c2d'), 'c2d', {sys, 0.1}); %#ok<*AGROW>
    L{end+1} = ip_ref_eval(id('c2d_Ts0.5'), 'c2d', {sys, 0.5});
    for m = methods
        L{end+1} = ip_ref_eval(id(['c2d_' m{1}]), 'c2d', {sys, 0.1, m{1}});
    end
    L{end+1} = ip_ref_eval(id('c2d_prewarp'), 'c2d', {sys, 0.1, ...
        c2dOptions('Method', 'tustin', 'PrewarpFrequency', 3)});
    if isa(sys, 'ss')
        L{end+1} = ip_ref_eval(id('c2d_G'), 'c2d', {sys, 0.1}, 2);
    end
end
end

% ------------------------------------------------------------------------
function L = sec_d2c()
L = {};
S = ip_ref_sysset(0.1, {'ss1', 'ss22', 'ss_D0', 'static', 'tf1', 'tf22', 'zpk1', ...
    'zpk21', 'dss1', 'genss', 'integ', 'unstable', 'marginal', 'repeated'});
% a pole on the negative real axis: no real zoh logarithm
S(end+1, :) = {'neg_real_pole', tf(1, [1 0.5], 0.1)};
S(end+1, :) = {'pole_at_zero', tf(1, [1 0], 0.1)};
methods = {'zoh', 'tustin', 'matched'};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('disc/%s/%s', op, nm);
    L{end+1} = ip_ref_eval(id('d2c'), 'd2c', {sys});
    for m = methods
        L{end+1} = ip_ref_eval(id(['d2c_' m{1}]), 'd2c', {sys, m{1}});
    end
    L{end+1} = ip_ref_eval(id('d2c_prewarp'), 'd2c', {sys, ...
        d2cOptions('Method', 'tustin', 'PrewarpFrequency', 3)});
end
% round trip
G = ip_ref_rss(4, 2, 2, 0);
L{end+1} = ip_ref_eval('disc/d2c/roundtrip_zoh', 'd2c', {c2d(G, 0.05)});
L{end+1} = ip_ref_eval('disc/d2c/roundtrip_tustin', 'd2c', {c2d(G, 0.05, 'tustin'), 'tustin'});
end

% ------------------------------------------------------------------------
function L = sec_d2d()
L = {};
S = ip_ref_sysset(0.1, {'ss1', 'ss22', 'tf1', 'tf22', 'zpk1', 'dss1', 'genss', ...
    'integ', 'repeated'});
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('disc/%s/%s', op, nm);
    L{end+1} = ip_ref_eval(id('d2d_0.05'), 'd2d', {sys, 0.05});
    L{end+1} = ip_ref_eval(id('d2d_0.3'), 'd2d', {sys, 0.3});
    L{end+1} = ip_ref_eval(id('d2d_tustin'), 'd2d', {sys, 0.05, 'tustin'});
end
end

% ------------------------------------------------------------------------
function L = sec_pade()
L = {};
for T = [0.05 0.3 1.7]
    for N = [1 2 3 5 8]
        id = sprintf('disc/pade/T%g/N%d', T, N);
        L{end+1} = ip_ref_eval([id '/numden'], 'pade', {T, N}, 2);
        L{end+1} = ip_ref_eval([id '/abcd'], 'pade', {T, N}, 4);
    end
end
% models with time delays (delays are not in the object scope yet; these
% show what pade returns, so it can be added if you use it this way)
G = tf(2, [1 3]);
G.InputDelay = 0.2;
L{end+1} = ip_ref_eval('disc/pade/tf_inputdelay/N3', 'pade', {G, 3});
L{end+1} = ip_ref_eval('disc/pade/tf_inputdelay/default', 'pade', {G});
H = ss(ip_ref_rss(3, 2, 2, 0));
H.OutputDelay = [0.1; 0.4];
L{end+1} = ip_ref_eval('disc/pade/ss_outputdelay/N2', 'pade', {H, 2});
M = [tf(1, [1 1]), tf(2, [1 2])];
M.IODelay = [0.3 0.1];
L{end+1} = ip_ref_eval('disc/pade/tf_iodelay/N4', 'pade', {M, 4});
L{end+1} = ip_ref_eval('disc/pade/tf_iodelay/perchannel', 'pade', {M, [2 3]});
F = feedback(G, 1);   % internal delay
L{end+1} = ip_ref_eval('disc/pade/internal/N3', 'pade', {F, 3});
end

% ------------------------------------------------------------------------
function L = sec_prescale()
L = {};
for k = 1:4
    G = ip_ref_rss(3 + k, 1 + mod(k, 2), 1, 0);
    % badly scaled realization
    Tsc = diag(10 .^ (3 * randn(order(G), 1)));
    G = ss2ss(G, Tsc);
    id = sprintf('disc/prescale/r%d', k);
    L{end+1} = ip_ref_eval(id, 'prescale', {G}, 2);
    L{end+1} = ip_ref_eval([id '/band'], 'prescale', {G, {0.1, 100}}, 2);
end
Gd = ss2ss(ip_ref_rss(4, 1, 1, 0.1), diag([1e-3 1 1e3 10]));
L{end+1} = ip_ref_eval('disc/prescale/discrete', 'prescale', {Gd}, 2);
L{end+1} = ip_ref_eval('disc/prescale/dss', 'prescale', {ip_ref_rdss(3, 1, 1, 1, 0, 'zero')}, 2);
end
