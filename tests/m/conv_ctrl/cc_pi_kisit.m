function [c, ceq] = cc_pi_kisit(x)
%CC_PI_KISIT  Test constraints (Control): gain and phase margins, pole
%   placement and peak gain of a PI loop on a zpk plant.
G = zpk([], [-1 -2 -5], 10);
C = tf([x(1) x(2)], [1 0]);
L = series(C, G);
[Gm, Pm, Wcg, Wcp] = margin(L);
T = feedback(L, 1);
p = pole(T);
c = [6 - 20 * log10(Gm); 45 - Pm; max(real(p)) + 0.2; getPeakGain(T) - 1.3; Wcp - Wcg];
ceq = [];
end
