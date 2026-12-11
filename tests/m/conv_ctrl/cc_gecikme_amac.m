function [f, d] = cc_gecikme_amac(x)
%CC_GECIKME_AMAC  Test objective (Control, time delay): margins of a loop
%   with an input delay, Pade approximation and the step response.
G = tf(1, [1 1], 'InputDelay', x(1));
C = tf([x(2) 1], [1 0]);
L = G * C;
[Gm, Pm] = margin(L);
T = feedback(pade(L, 3), 1);
y = step(T, 0:0.5:5);
f = sum((y - 1).^2);
d = [Gm; Pm; totaldelay(G); hasdelay(T)];
end
