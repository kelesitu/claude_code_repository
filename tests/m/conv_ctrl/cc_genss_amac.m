function [f, g, v] = cc_genss_amac(x)
%CC_GENSS_AMAC  Test objective (Control, tunable blocks): a loop built with
%   connect from a tunableGain, a filter and analysis points; sensitivity,
%   loop transfer and block values set in three ways.
G = ss([-1 2; -3 -4], [1; 0.5], [1 0], 0);
G.InputName = 'u';
G.OutputName = 'y';
K = tunableGain('K', 1, 1);
K.Gain.Value = x(1);
K.InputName = 'e';
K.OutputName = 'uk';
F = tf(x(2), [1 x(2)]);
F.InputName = 'uk';
F.OutputName = 'u';
Sum = sumblk('e = r - y');
T = connect(G, K, F, Sum, 'r', 'y', {'u', 'e'});
S = getSensitivity(T, 'e');
L = getLoopTransfer(T, 'u', -1);
[gm, pm] = margin(ss(L));
T.Blocks.K.Gain.Value = 2 * x(1);
T2 = setBlockValue(T, 'K', x(1) / 2);
v = getBlockValue(T2, 'K');
f = getPeakGain(S) + 0.1 * norm(ss(T2), Inf);
g = [gm; pm; max(real(pole(T))); getPeakGain(getIOTransfer(T, 'r', 'u'))];
end
