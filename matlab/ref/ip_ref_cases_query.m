function cases = ip_ref_cases_query()
%IP_REF_CASES_QUERY  Faz0b: data access and model queries.
%   ssdata tfdata zpkdata pole zero tzero damp dcgain evalfr isstable
%   isreal isfinite isempty order ctrb obsv gram lqr dlqr db2mag mag2db
%   eig(sys). (min/max/svd/isinf/isnan/any/all on matrices are plain
%   MATLAB functions; the converter handles those.)
rng(3101, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    S = ip_ref_sysset(Ts);
    L = ip_ref_section(L, ['query/data/' tag], @() sec_data(S, tag));
    L = ip_ref_section(L, ['query/roots/' tag], @() sec_roots(S, tag, Ts));
    L = ip_ref_section(L, ['query/flags/' tag], @() sec_flags(S, tag));
    L = ip_ref_section(L, ['query/matrices/' tag], @() sec_matrices(S, tag));
    L = ip_ref_section(L, ['query/lqr/' tag], @() sec_lqr(tag, Ts));
end
L = ip_ref_section(L, 'query/numeric', @() sec_numeric());
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_data(S, tag)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('query/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('ssdata'), 'ssdata', {sys}, 4); %#ok<*AGROW>
    L{end+1} = ip_ref_eval(id('ssdata5'), 'ssdata', {sys}, 5);
    L{end+1} = ip_ref_eval(id('dssdata'), 'dssdata', {sys}, 5);
    L{end+1} = ip_ref_eval(id('tfdata'), 'tfdata', {sys}, 2);
    L{end+1} = ip_ref_eval(id('tfdata3'), 'tfdata', {sys}, 3);
    L{end+1} = ip_ref_eval(id('zpkdata'), 'zpkdata', {sys}, 3);
    L{end+1} = ip_ref_eval(id('zpkdata4'), 'zpkdata', {sys}, 4);
    if all(size(sys) == 1)
        L{end+1} = ip_ref_eval(id('tfdata_v'), 'tfdata', {sys, 'v'}, 2);
        L{end+1} = ip_ref_eval(id('zpkdata_v'), 'zpkdata', {sys, 'v'}, 3);
    end
end
end

% ------------------------------------------------------------------------
function L = sec_roots(S, tag, Ts)
L = {};
if Ts == 0
    s0 = [0.7i, 2, -0.3 + 1.1i];
else
    s0 = [exp(0.7i * Ts), 1.5, 0.4 - 0.2i];
end
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('query/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('pole'), 'pole', {sys});
    L{end+1} = ip_ref_eval(id('zero'), 'zero', {sys});
    L{end+1} = ip_ref_eval(id('zero2'), 'zero', {sys}, 2);
    L{end+1} = ip_ref_eval(id('tzero'), 'tzero', {sys});
    L{end+1} = ip_ref_eval(id('tzero2'), 'tzero', {sys}, 2);
    L{end+1} = ip_ref_eval(id('damp'), 'damp', {sys}, 3);
    L{end+1} = ip_ref_eval(id('dcgain'), 'dcgain', {sys});
    L{end+1} = ip_ref_eval(id('eig'), 'eig', {sys});
    for k = 1:numel(s0)
        L{end+1} = ip_ref_eval(sprintf('query/evalfr/%s/s%d/%s', nm, k, tag), 'evalfr', {sys, s0(k)});
    end
end
% numeric forms
[A, B, C, D] = ip_ref_rabcd(4, 2, 2, Ts);
L{end+1} = ip_ref_eval(['query/tzero/ABCD/' tag], 'tzero', {A, B, C, D});
L{end+1} = ip_ref_eval(['query/tzero/ABCD_nonsquare/' tag], 'tzero', {A, B(:, 1), C, D(:, 1)});
E = eye(4) + 0.1 * randn(4);
L{end+1} = ip_ref_eval(['query/tzero/ABCDE/' tag], 'tzero', {A, B, C, D, E});
% a pole exactly at s = 0 / z = 1 and a zero there (dcgain Inf / 0)
if Ts == 0
    H0 = tf([1 0], [1 3 2]);
else
    H0 = tf([1 -1], [1 -0.3 0.02], Ts);
end
L{end+1} = ip_ref_eval(['query/dcgain/zero_at_dc/' tag], 'dcgain', {H0});
L{end+1} = ip_ref_eval(['query/dcgain/pole_at_dc/' tag], 'dcgain', {1 / H0});
end

% ------------------------------------------------------------------------
function L = sec_flags(S, tag)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('query/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('isstable'), 'isstable', {sys});
    L{end+1} = ip_ref_eval(id('isreal'), 'isreal', {sys});
    L{end+1} = ip_ref_eval(id('isfinite'), 'isfinite', {sys});
    L{end+1} = ip_ref_eval(id('isempty'), 'isempty', {sys});
    L{end+1} = ip_ref_eval(id('order'), 'order', {sys});
    L{end+1} = ip_ref_eval(id('size'), 'size', {sys});
    L{end+1} = ip_ref_eval(id('size2'), 'size', {sys}, 2);
end
% non-finite and complex data: MATLAB rejects some of these models when
% they are created, so the construction itself is the measured operation
L{end+1} = ip_ref_eval(['query/isfinite/nan/' tag], 'ss', {-1, 1, NaN, 0});
L{end+1} = ip_ref_eval(['query/isfinite/inf/' tag], 'tf', {1, [1 Inf]});
L{end+1} = ip_ref_eval(['query/isreal/complex_ss/' tag], 'ss', {-1 + 1i, 1, 1, 0});
Sc = trymodel(@() ss(-1 + 1i, 1, 1, 0));
if ~isempty(Sc)
    L{end+1} = ip_ref_eval(['query/isreal/complex/' tag], 'isreal', {Sc});
end
L{end+1} = ip_ref_eval(['query/isempty/empty_ss/' tag], 'isempty', {ss([], zeros(0, 2), zeros(0, 0), zeros(0, 2))});
end

% ------------------------------------------------------------------------
function L = sec_matrices(S, tag)
L = {};
for i = 1:size(S, 1)
    nm = S{i, 1};  sys = S{i, 2};
    id = @(op) sprintf('query/%s/%s/%s', op, nm, tag);
    L{end+1} = ip_ref_eval(id('ctrb'), 'ctrb', {sys});
    L{end+1} = ip_ref_eval(id('obsv'), 'obsv', {sys});
    L{end+1} = ip_ref_eval(id('gram_c'), 'gram', {sys, 'c'});
    L{end+1} = ip_ref_eval(id('gram_o'), 'gram', {sys, 'o'});
    L{end+1} = ip_ref_eval(id('gram_cf'), 'gram', {sys, 'cf'});
    L{end+1} = ip_ref_eval(id('gram_of'), 'gram', {sys, 'of'});
end
[A, B, C] = ip_ref_rabcd(4, 2, 3, 0);
L{end+1} = ip_ref_eval(['query/ctrb/AB/' tag], 'ctrb', {A, B});
L{end+1} = ip_ref_eval(['query/obsv/AC/' tag], 'obsv', {A, C});
end

% ------------------------------------------------------------------------
function L = sec_lqr(tag, Ts)
L = {};
for k = 1:4
    nx = 2 + k;  nu = 1 + mod(k, 2);
    [A, B, C, D] = ip_ref_rabcd(nx, 2, nu, Ts);
    if k == 2
        A(1, 1) = A(1, 1) + 1.5;    % open-loop unstable
    end
    sys = ss(A, B, C, D, Ts);
    Q = C' * C + 0.1 * eye(nx);
    R = eye(nu) + 0.2 * diag(rand(nu, 1));
    N = 0.05 * randn(nx, nu);
    id = sprintf('query/lqr/n%d_m%d', nx, nu);
    L{end+1} = ip_ref_eval([id '/sys/' tag], 'lqr', {sys, Q, R}, 3);
    L{end+1} = ip_ref_eval([id '/sysN/' tag], 'lqr', {sys, Q, R, N}, 3);
    if Ts == 0
        L{end+1} = ip_ref_eval([id '/AB/' tag], 'lqr', {A, B, Q, R}, 3);
        L{end+1} = ip_ref_eval([id '/ABN/' tag], 'lqr', {A, B, Q, R, N}, 3);
    else
        L{end+1} = ip_ref_eval([id '/dlqr/' tag], 'dlqr', {A, B, Q, R}, 3);
        L{end+1} = ip_ref_eval([id '/dlqrN/' tag], 'dlqr', {A, B, Q, R, N}, 3);
    end
end
% lqr of a tf (uses the ss realization), and a non-stabilizable case
H = ip_ref_rtf(1, 1, 3, Ts);
L{end+1} = ip_ref_eval(['query/lqr/tf/' tag], 'lqr', {H, eye(3), 1}, 3);
if Ts == 0
    A = diag([1 -2]);
else
    A = diag([1.5 0.3]);
end
L{end+1} = ip_ref_eval(['query/lqr/unstabilizable/' tag], 'lqr', {ss(A, [0; 1], eye(2), 0, Ts), eye(2), 1}, 3);
end

% ------------------------------------------------------------------------
function L = sec_numeric()
L = {};
x = [-20 -3 0 1.5 40];
L{end+1} = ip_ref_eval('query/db2mag', 'db2mag', {x});
L{end+1} = ip_ref_eval('query/mag2db', 'mag2db', {[0 1e-3 0.5 1 10]});
L{end+1} = ip_ref_eval('query/mag2db/negative', 'mag2db', {-1});
end

% ------------------------------------------------------------------------
function S = trymodel(f)
% the model f() or [] when MATLAB refuses to create it
try
    S = f();
catch
    S = [];
end
end
