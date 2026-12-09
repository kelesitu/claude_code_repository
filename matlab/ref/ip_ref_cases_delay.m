function cases = ip_ref_cases_delay()
%IP_REF_CASES_DELAY  Round 14: models with time delays (exp(-T*s), the
%   InputDelay / OutputDelay / IODelay / InternalDelay properties) through
%   every function of the list, so that ctrl can follow MATLAB's rules:
%   where delays end up (I/O or internal), the class of the result, the
%   state order, and the values of the analysis functions.
%
%   delay/make/...     construction: exp(-T*s) alone, times models, on both
%                      sides, in concatenations; delay properties set
%   delay/query/<m>/<op>   pole zero tzero damp dcgain evalfr isstable
%                      hasdelay totaldelay order size getDelayModel ...
%   delay/freq/<m>/<op>    freqresp sigma norm getPeakGain bandwidth
%                      getGainCrossover allmargin margin
%   delay/time/<m>/<op>    step (Tfinal and t) and stepinfo
%   delay/conv/<m>/<op>    ss tf zpk pade absorbDelay c2d (zoh, foh,
%                      tustin, matched) d2c d2d minreal sminreal inv
%   delay/ic/<pair>/<op>   mtimes plus minus series parallel feedback
%                      append horzcat vertcat lft, and connect
%   delay/robust/...   loopsens diskmargin robstab mussv; genss and uss
%                      with delays
%
%   Every model here is random (fixed seed) or a fixed textbook example.
rng(1414, 'twister');
L = {};
L = ip_ref_section(L, 'delay/make', @sec_make);
L = ip_ref_section(L, 'delay/query', @() sec_ops('query'));
L = ip_ref_section(L, 'delay/freq', @() sec_ops('freq'));
L = ip_ref_section(L, 'delay/time', @() sec_ops('time'));
L = ip_ref_section(L, 'delay/conv', @() sec_ops('conv'));
L = ip_ref_section(L, 'delay/ic', @sec_ic);
L = ip_ref_section(L, 'delay/connect', @sec_connect);
L = ip_ref_section(L, 'delay/robust', @sec_robust);
cases = [L{:}];
end

% ------------------------------------------------------------------------
function M = models()
% {name, model}: continuous and discrete, every delay property
s = tf('s');
rng(1414, 'twister');
G1 = tf(2, [1 3 2]);
G2 = tf([1 4], [1 2 5]);
Gd = tf([0.5 0.1], [1 -0.9], 0.1);
P2 = ip_ref_rss(3, 2, 2);
M = {};
M(end+1, :) = {'exp_only', exp(-0.3 * s)};
M(end+1, :) = {'tf_exp_left', exp(-0.3 * s) * G1};
M(end+1, :) = {'tf_exp_right', G1 * exp(-0.25 * s)};
M(end+1, :) = {'tf_in', setp(G2, 'InputDelay', 0.4)};
M(end+1, :) = {'tf_out', setp(G2, 'OutputDelay', 0.15)};
M(end+1, :) = {'tf_io_all', setp(setp(setp(G1, 'InputDelay', 0.1), 'OutputDelay', 0.2), 'IODelay', 0.05)};
M(end+1, :) = {'zpk_in', setp(zpk(G2), 'InputDelay', 0.4)};
M(end+1, :) = {'tf_2x2_io', setp(tf({1, [1 2]; 3, 1}, {[1 1], [1 3 2]; [1 4], [2 1]}), ...
    'IODelay', [0 0.2; 0.05 0.3])};
M(end+1, :) = {'tf_2x2_inout', setp(setp(tf({1, [1 2]; 3, 1}, {[1 1], [1 3 2]; [1 4], [2 1]}), ...
    'InputDelay', [0.1; 0]), 'OutputDelay', [0; 0.3])};
M(end+1, :) = {'ss_in', setp(ss(G2), 'InputDelay', 0.4)};
M(end+1, :) = {'ss_2x2_inout', setp(setp(P2, 'InputDelay', [0.2; 0.1]), 'OutputDelay', [0; 0.05])};
M(end+1, :) = {'ss_int', feedback(ss(G1) * exp(-0.3 * s), 1)};
M(end+1, :) = {'ss_int_io', setp(feedback(ss(G2) * exp(-0.2 * s), 0.5), 'InputDelay', 0.1)};
M(end+1, :) = {'ss_int2', feedback(ss(G1) * exp(-0.3 * s) * (1 + ss(G2) * exp(-0.1 * s)), 1)};
M(end+1, :) = {'tf_fb_int', feedback(exp(-0.3 * s) * G1, 1)};
M(end+1, :) = {'disc_out', setp(Gd, 'OutputDelay', 2)};
M(end+1, :) = {'disc_in', setp(Gd, 'InputDelay', 3)};
M(end+1, :) = {'disc_ss_int', feedback(setp(ss(Gd), 'InputDelay', 2), 1)};
M(end+1, :) = {'plain_tf', G1};
end

function x = setp(x, name, v)
x.(name) = v;
end

% ------------------------------------------------------------------------
function L = sec_make()
s = tf('s');
G = tf(2, [1 3 2]);
K = ss(-1, 1, 1, 0.5);
L = {};
L{end+1} = ip_ref_eval('delay/make/exp', 'exp', {-0.3 * s});
L{end+1} = ip_ref_eval('delay/make/exp_scaled', 'mtimes', {2, exp(-0.3 * s)});
L{end+1} = ip_ref_eval('delay/make/exp_tf', 'mtimes', {exp(-0.3 * s), G});
L{end+1} = ip_ref_eval('delay/make/tf_exp', 'mtimes', {G, exp(-0.3 * s)});
L{end+1} = ip_ref_eval('delay/make/exp_ss', 'mtimes', {exp(-0.3 * s), K});
L{end+1} = ip_ref_eval('delay/make/ss_exp', 'mtimes', {K, exp(-0.3 * s)});
L{end+1} = ip_ref_eval('delay/make/exp_exp', 'mtimes', {exp(-0.3 * s), exp(-0.2 * s)});
L{end+1} = ip_ref_eval('delay/make/exp_plus', 'plus', {exp(-0.3 * s), exp(-0.2 * s)});
L{end+1} = ip_ref_eval('delay/make/exp_plus_1', 'plus', {exp(-0.3 * s), 1});
L{end+1} = ip_ref_eval('delay/make/horz', 'horzcat', {exp(-0.3 * s) * G, G});
L{end+1} = ip_ref_eval('delay/make/vert', 'vertcat', {exp(-0.3 * s) * G, exp(-0.1 * s) * G});
L{end+1} = ip_ref_eval('delay/make/diag', 'append', {exp(-0.3 * s) * G, exp(-0.1 * s)});
L{end+1} = ip_ref_eval('delay/make/tf_ctor', 'tf', {2, [1 3], 'InputDelay', 0.2});
L{end+1} = ip_ref_eval('delay/make/ss_ctor', 'ss', {-1, 1, 1, 0, 'OutputDelay', 0.2});
L{end+1} = ip_ref_eval('delay/make/exp_pos', 'exp', {0.3 * s});
L{end+1} = ip_ref_eval('delay/make/exp_s2', 'exp', {-s * s});
L{end+1} = ip_ref_eval('delay/make/exp_z', 'exp', {-0.3 * tf('z', 0.1)});
end

% ------------------------------------------------------------------------
function L = sec_ops(kind)
M = models();
w = [0.05 0.3 1 3 10];
switch kind
    case 'query'
        O = {'pole', {}, 1; 'zero', {}, 1; 'tzero', {}, 1; 'damp', {}, 3; ...
            'dcgain', {}, 1; 'evalfr', {0.7i}, 1; 'isstable', {}, 1; ...
            'hasdelay', {}, 1; 'hasInternalDelay', {}, 1; 'totaldelay', {}, 1; ...
            'order', {}, 1; 'size', {}, 1; 'isproper', {}, 1; 'isreal', {}, 1; ...
            'isfinite', {}, 1; 'ssdata', {}, 4; 'tfdata', {}, 2; 'zpkdata', {}, 3; ...
            'getDelayModel', {}, 2; 'ctrb', {}, 1; 'obsv', {}, 1; 'uminus', {}, 1; ...
            'index11', {}, 1};
    case 'freq'
        O = {'freqresp', {w}, 1; 'sigma', {w}, 1; 'norm', {Inf}, 1; 'norm', {2}, 1; ...
            'getPeakGain', {}, 1; 'bandwidth', {}, 1; 'getGainCrossover', {1}, 1; ...
            'allmargin', {}, 1; 'margin', {}, 4; 'freqresp_auto', {}, 2};
    case 'time'
        O = {'step', {3}, 2; 'step', {0:0.05:3}, 2; 'step_x', {3}, 3; 'stepinfo', {}, 1; ...
            'step_auto', {}, 2};
    case 'conv'
        O = {'ss', {}, 1; 'tf', {}, 1; 'zpk', {}, 1; 'pade', {2}, 1; 'pade', {[]}, 1; ...
            'absorbDelay', {}, 1; 'c2d', {0.1}, 1; 'c2d_foh', {0.1}, 1; ...
            'c2d_tustin', {0.1}, 1; 'c2d_matched', {0.1}, 1; 'c2d_frac', {0.07}, 1; ...
            'd2c', {}, 1; 'd2d', {0.2}, 1; 'minreal', {}, 1; 'sminreal', {}, 1; ...
            'inv', {}, 1; 'getValue', {}, 1; 'genss', {}, 1};
end
L = {};
for i = 1:size(O, 1)
    op = O{i, 1};
    ex = O{i, 2};
    nm = op;
    if strcmp(op, 'norm')
        nm = sprintf('norm%g', ex{1});
    elseif strcmp(op, 'step') && numel(ex{1}) > 1
        nm = 'step_t';
    elseif strcmp(op, 'pade') && isempty(ex{1})
        nm = 'pade_default';
    end
    for j = 1:size(M, 1)
        x = M{j, 2};
        [aop, args] = adapt(op, x, ex);
        if isempty(aop)
            continue;
        end
        L{end+1} = ip_ref_eval(sprintf('delay/%s/%s/%s', kind, M{j, 1}, nm), aop, ...
            args, O{i, 3}); %#ok<AGROW>
    end
end
end

function [op, args] = adapt(op, x, ex)
% the call for one model (some operations need a variant)
args = [{x}, ex];
disc = x.Ts ~= 0;
switch op
    case 'index11'
        op = 'index';
        args = {x, 1, 1};
    case 'freqresp_auto'
        op = 'freqresp';
        args = {x};
    case 'step_x'
        op = 'step';
        if ~isa(x, 'ss')
            op = '';
        end
    case 'step_auto'
        op = 'step';
        args = {x};
    case 'pade'
        if isempty(ex{1})
            args = {x};
        end
    case 'absorbDelay'
        if ~disc
            op = '';        % continuous: the same call errors, recorded once
        end
    case {'c2d', 'c2d_foh', 'c2d_tustin', 'c2d_matched', 'c2d_frac'}
        if disc
            op = '';
            return;
        end
        m = strrep(op, 'c2d_', '');
        if strcmp(m, 'c2d')
            m = 'zoh';
        elseif strcmp(m, 'frac')
            m = 'zoh';      % Ts = 0.07: delays are not multiples of Ts
        end
        args = {x, ex{1}, m};
        op = 'c2d';
        if ~any(strcmp(m, {'zoh', 'foh', 'tustin'})) && ~isequal(size(x), [1 1])
            op = '';
        end
    case {'d2c', 'd2d'}
        if ~disc
            op = '';
        end
    case {'margin', 'allmargin', 'bandwidth', 'getGainCrossover'}
        if ~isequal(size(x), [1 1]) && any(strcmp(op, {'margin', 'bandwidth'}))
            op = '';
        end
    case 'inv'
        if size(x, 1) ~= size(x, 2)
            op = '';
        end
end
end

% ------------------------------------------------------------------------
function L = sec_ic()
s = tf('s');
G1 = tf(2, [1 3 2]);
G2 = tf([1 4], [1 2 5]);
D1 = exp(-0.3 * s) * G1;            % tf, InputDelay (or IODelay)
D2 = setp(G2, 'OutputDelay', 0.2);
S1 = ss(D1);
S2 = setp(ss(G2), 'InputDelay', 0.1);
Sint = feedback(ss(G1) * exp(-0.3 * s), 1);
Z1 = setp(zpk(G2), 'InputDelay', 0.15);
M2 = setp(tf({1, [1 2]; 3, 1}, {[1 1], [1 3 2]; [1 4], [2 1]}), 'IODelay', [0 0.2; 0.05 0.3]);
N2 = setp(ss(ip_ref_rss(2, 2, 2)), 'InputDelay', [0.1; 0.2]);
P = {'tf_tf', D1, D2; 'tf_plain', D1, G2; 'plain_tf', G2, D1; 'ss_ss', S1, S2; ...
    'ss_tf', S2, D1; 'tf_ss', D2, S2; 'int_tf', Sint, D1; 'int_int', Sint, Sint; ...
    'zpk_tf', Z1, D1; 'tf_zpk', D2, Z1; 'mimo_tf', M2, M2; 'mimo_ss', N2, N2; ...
    'mimo_tf_ss', M2, N2; 'tf_1', D1, 1; 'same_delay', D1, exp(-0.3 * s) * G2};
O = {'mtimes', 1; 'plus', 1; 'minus', 1; 'series', 1; 'parallel', 1; 'feedback', 1; ...
    'feedback_pos', 1; 'append', 1; 'horzcat', 1; 'vertcat', 1; 'lft', 1};
L = {};
for i = 1:size(P, 1)
    for k = 1:size(O, 1)
        op = O{k, 1};
        args = {P{i, 2}, P{i, 3}};
        if strcmp(op, 'feedback_pos')
            op = 'feedback';
            args{end+1} = +1; %#ok<AGROW>
        end
        if any(strcmp(op, {'mtimes', 'series', 'feedback', 'lft'})) && ...
                size(args{1}, 2) ~= size(args{2}, 1) && ~isscalar(args{2})
            continue;
        end
        if any(strcmp(op, {'plus', 'minus', 'parallel'})) && ~isequal(size(args{1}), size(args{2})) ...
                && ~isscalar(args{2})
            continue;
        end
        if strcmp(op, 'lft') && (size(args{1}, 1) < 2 || size(args{1}, 2) < 2)
            continue;
        end
        L{end+1} = ip_ref_eval(sprintf('delay/ic/%s/%s', P{i, 1}, O{k, 1}), op, args); %#ok<AGROW>
    end
end
% three-way products and closed loops as users build them
C = tf([1 1], [1 0]);
L{end+1} = ip_ref_eval('delay/ic/loop/C_G_fb', 'feedback', {C * D1, 1});
L{end+1} = ip_ref_eval('delay/ic/loop/fb_C_G', 'feedback', {D1, C});
L{end+1} = ip_ref_eval('delay/ic/loop/fb_ss', 'feedback', {ss(C) * S1, 1});
L{end+1} = ip_ref_eval('delay/ic/loop/fb_mimo', 'feedback', {N2, eye(2)});
L{end+1} = ip_ref_eval('delay/ic/loop/fb_tf_mimo', 'feedback', {M2, eye(2)});
L{end+1} = ip_ref_eval('delay/ic/loop/mtimes3', 'mtimes', {C * D1, D2});
end

% ------------------------------------------------------------------------
function L = sec_connect()
s = tf('s');
G = tf(2, [1 3 2]);
G.InputName = 'u'; G.OutputName = 'y';
Gd = exp(-0.3 * s) * tf(2, [1 3 2]);
Gd.InputName = 'u'; Gd.OutputName = 'y';
C = tf([1 1], [1 0]);
C.InputName = 'e'; C.OutputName = 'u';
Cd = setp(C, 'InputDelay', 0.05);
S = sumblk('e = r - y');
L = {};
L{end+1} = ip_ref_eval('delay/connect/plant_delay', 'connect', {Gd, C, S, 'r', 'y'});
L{end+1} = ip_ref_eval('delay/connect/ctrl_delay', 'connect', {G, Cd, S, 'r', 'y'});
L{end+1} = ip_ref_eval('delay/connect/both', 'connect', {Gd, Cd, S, 'r', {'y', 'u'}});
L{end+1} = ip_ref_eval('delay/connect/ss_delay', 'connect', {ss(Gd), C, S, 'r', 'y'});
L{end+1} = ip_ref_eval('delay/connect/ap', 'connect', {Gd, C, S, 'r', 'y', 'u'});
K = tunableGain('K', 0.8);
K.InputName = 'e'; K.OutputName = 'u';
L{end+1} = ip_ref_eval('delay/connect/tunable', 'connect', {Gd, K, S, 'r', 'y'});
end

% ------------------------------------------------------------------------
function L = sec_robust()
s = tf('s');
G1 = tf(2, [1 3 2]);
Ld = exp(-0.2 * s) * G1 * tf([1 1], [1 0]);
P2 = setp(ss(ip_ref_rss(3, 2, 2)), 'InputDelay', [0.05; 0.1]);
K = tunableGain('K', 0.8);
d = ultidyn('d', [1 1], 'Bound', 0.3);
L = {};
L{end+1} = ip_ref_eval('delay/robust/loopsens/siso', 'loopsens', {exp(-0.2 * s) * G1, tf([1 1], [1 0])});
L{end+1} = ip_ref_eval('delay/robust/loopsens/mimo', 'loopsens', {P2, eye(2)});
L{end+1} = ip_ref_eval('delay/robust/diskmargin/siso', 'diskmargin', {Ld}, 2);
L{end+1} = ip_ref_eval('delay/robust/diskmargin/mimo', 'diskmargin', {P2 * 0.5}, 2);
L{end+1} = ip_ref_eval('delay/robust/diskmargin/pc', 'diskmargin', {P2, 0.5 * eye(2)});
L{end+1} = ip_ref_eval('delay/robust/allmargin/loop', 'allmargin', {Ld});
Gu = exp(-0.2 * s) * G1 * (1 + d);
L{end+1} = ip_ref_eval('delay/robust/uss/make', 'mtimes', {exp(-0.2 * s) * G1, 1 + d});
L{end+1} = ip_ref_eval('delay/robust/uss/robstab', 'robstab', {feedback(Gu, 1)}, 2);
L{end+1} = ip_ref_eval('delay/robust/uss/robstab_genss', 'robstab', {feedback(Gu * K, 1)}, 2);
T = feedback(exp(-0.2 * s) * G1 * K, 1);
L{end+1} = ip_ref_eval('delay/robust/genss/make', 'feedback', {exp(-0.2 * s) * G1 * K, 1});
L{end+1} = ip_ref_eval('delay/robust/genss/getValue', 'getValue', {T});
L{end+1} = ip_ref_eval('delay/robust/genss/setgain', 'setgain', {T, 'K', 1.5});
L{end+1} = ip_ref_eval('delay/robust/genss/freqresp', 'freqresp', {T, [0.1 1 10]});
L{end+1} = ip_ref_eval('delay/robust/genss/step', 'step', {T, 3}, 2);
L{end+1} = ip_ref_eval('delay/robust/mussv/sys', 'mussv', {setp(ss(ip_ref_rss(2, 2, 2)), ...
    'InputDelay', [0.1; 0.2]), [1 1; 1 1]}, 1);
end
