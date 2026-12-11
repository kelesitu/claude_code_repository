function [f, d] = cc_pi_amac(x)
%CC_PI_AMAC  Test objective (Control): PI control of a second-order plant;
%   settling time, overshoot and peak sensitivity of the loop.
kp = x(1);
ki = x(2);
s = tf('s');
G = 4 / (s^2 + 1.2 * s + 2);
C = kp + ki / s;
L = G * C;
T = feedback(L, 1);
S = feedback(1, L);
info = stepinfo(T);
Ms = getPeakGain(S);
[Gm, Pm] = margin(L);
f = info.SettlingTime + 0.05 * info.Overshoot + 2 * max(Ms - 1.4, 0)^2;
d = [info.RiseTime; info.Overshoot; Ms; Gm; Pm; dcgain(T)];
end
