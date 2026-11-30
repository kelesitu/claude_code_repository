function sys = ip_ref_rdss(nf, ninf, ny, nu, Ts, kind)
%IP_REF_RDSS  Random regular descriptor model (dss).
%   nf finite modes, ninf infinite modes, hidden by random similarities.
%   kind 'nilpotent': E has a nilpotent shift block (improper if ninf>=2)
%   kind 'zero'     : E has a zero block (index 1, proper)
if nargin < 6, kind = 'nilpotent'; end
Af = ip_ref_rabcd(nf, 1, 1, Ts);
N = zeros(ninf);
if strcmp(kind, 'nilpotent') && ninf > 1
    N = diag(ones(ninf - 1, 1), 1);
end
n = nf + ninf;
Ew = blkdiag(eye(nf), N);
Aw = blkdiag(Af, eye(ninf));
T = randn(n) + 3 * eye(n);
S = randn(n) + 3 * eye(n);
E = T * Ew * S;
A = T * Aw * S;
B = T * randn(n, nu);
C = randn(ny, n) * S;
D = randn(ny, nu);
if Ts == 0
    sys = dss(A, B, C, D, E);
else
    sys = dss(A, B, C, D, E, Ts);
end
end
