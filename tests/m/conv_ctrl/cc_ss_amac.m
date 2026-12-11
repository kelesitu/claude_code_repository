function [f, K, info] = cc_ss_amac(q)
%CC_SS_AMAC  Test objective (Control, state space): LQR design, closed
%   loop norms, discretization and Gramians.
A = [0 1 0; 0 0 1; -1 -3 -3];
B = [0; 0; 1];
C = [1 0 0];
sys = ss(A, B, C, 0);
Q = diag([q(1), q(2), 1]);
R = q(3);
[K, P] = lqr(sys, Q, R);
cl = ss(A - B * K, B, C, 0);
sysd = c2d(cl, 0.1, 'zoh');
Wc = gram(cl, 'c');
H = freqresp(cl, logspace(-1, 1, 5));
f = trace(P) + norm(cl, 2) + max(abs(H(:)));
info = {sort(abs(pole(sysd))), dcgain(sysd), rank(ctrb(sys)), trace(Wc), isstable(cl), ...
    sigma(cl, [0.5 2])};
end
