function [c, LS] = cc_robust_kisit(x)
%CC_ROBUST_KISIT  Test constraints (Robust Control): robust stability
%   margin of an uncertain loop, disk margin and loop sensitivities.
D = ultidyn('D', [1 1]);
W = tf([0.3 0.1], [0.05 1]);
P = tf(2, [1 3 2]) * (1 + W * D);
C = tf([x(1) x(2)], [1 0]);
T = feedback(P * C, 1);
sm = robstab(T);
Pn = P.NominalValue;
dm = diskmargin(Pn * C);
LS = loopsens(Pn, C);
c = [1.2 - sm.LowerBound; 0.3 - dm.DiskMargin; max(real(pole(T.NominalValue))); ...
    getPeakGain(LS.So) - 2];
end
