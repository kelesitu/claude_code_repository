function S = ip_ref_sysset(Ts, which)
%IP_REF_SYSSET  Named set of random test systems for the Faz0b categories.
%
%   S = ip_ref_sysset(Ts)          all systems, n-by-2 cell {name, sys}
%   S = ip_ref_sysset(Ts, names)   only the named ones (cellstr)
%
%   Only random or textbook systems; nothing from the user's models.
%   Names:
%     ss1 ss22 ss23 ss_D0 static tf1 tf22 zpk1 zpk21 dss1 genss
%     integ unstable marginal improper repeated
if nargin < 2
    which = {};
end
S = {};
S = add(S, which, 'ss1', @() ip_ref_rss(3, 1, 1, Ts));
S = add(S, which, 'ss22', @() ip_ref_rss(4, 2, 2, Ts));
S = add(S, which, 'ss23', @() ip_ref_rss(5, 2, 3, Ts));
S = add(S, which, 'ss_D0', @() ip_ref_rss(3, 1, 1, Ts, struct('D0', true)));
S = add(S, which, 'static', @() ss(randn(2, 2), 'Ts', Ts));
S = add(S, which, 'tf1', @() ip_ref_rtf(1, 1, 3, Ts));
S = add(S, which, 'tf22', @() ip_ref_rtf(2, 2, 2, Ts));
S = add(S, which, 'zpk1', @() ip_ref_rzpk(1, 1, 4, 2, Ts));
S = add(S, which, 'zpk21', @() ip_ref_rzpk(2, 1, 3, 1, Ts));
S = add(S, which, 'dss1', @() ip_ref_rdss(3, 1, 1, 1, Ts, 'zero'));
S = add(S, which, 'genss', @() mkgenss(Ts));
S = add(S, which, 'integ', @() mkinteg(Ts));
S = add(S, which, 'unstable', @() mkunstable(Ts));
S = add(S, which, 'marginal', @() mkmarginal(Ts));
S = add(S, which, 'improper', @() mkimproper(Ts));
S = add(S, which, 'repeated', @() mkrepeated(Ts));
S = reshape(S, 2, []).';
end

function S = add(S, which, name, fn)
% the generator always runs (keeps the random stream independent of the
% selection); only selected systems are kept. A system that cannot be
% built is left out with a warning (the other systems still run).
try
    sys = fn();
catch err
    warning('ip:ref:sysset', 'ip_ref_sysset: %s left out: %s', name, err.message);
    return;
end
if isempty(which) || any(strcmp(which, name))
    S(end+1:end+2) = {name, sys};
end
end

function T = mkgenss(Ts)
G = ip_ref_rss(2, 1, 1, Ts);
G.InputName = 'u';  G.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = 0.4 + rand;
K.InputName = 'e';  K.OutputName = 'u';
S = sumblk('e = r - y');
if Ts ~= 0
    S.Ts = Ts;
end
T = connect(G, K, S, 'r', 'y');
end

function H = mkinteg(Ts)
% type-1 plant: integrator times a random stable part
if Ts == 0
    H = tf(1, [1 0]) * ip_ref_rtf(1, 1, 2, 0, struct('strict', true));
else
    H = tf(Ts, [1 -1], Ts) * ip_ref_rtf(1, 1, 2, Ts, struct('strict', true));
end
end

function H = mkunstable(Ts)
[A, B, C, D] = ip_ref_rabcd(3, 1, 1, Ts);
if Ts == 0
    A(1, 1) = A(1, 1) + 2 + max(abs(eig(A)));
else
    A = 1.6 * A / max(abs(eig(A)));
end
H = ss(A, B, C, D, Ts);
end

function H = mkmarginal(Ts)
% poles on the stability boundary (imaginary axis / unit circle)
if Ts == 0
    H = tf([1 0.5], conv([1 0 4], [1 1]));
else
    H = tf([1 0.5], conv([1 -2 * cos(0.6) 1], [1 -0.4]), Ts);
end
end

function H = mkimproper(Ts)
if Ts == 0
    H = tf([1 2 3], [1 2]);
else
    H = tf([1 0.2 0.3], [1 0.5], Ts);   % non-causal: deg num = deg den + 1
end
end

function H = mkrepeated(Ts)
if Ts == 0
    H = zpk(-0.5, [-1 -1 -1], 2);
else
    H = zpk(0.2, [0.5 0.5 0.5], 0.3, Ts);
end
end
