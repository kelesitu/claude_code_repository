function o = km_ozdeger(A) %#codegen
%KM_OZDEGER  Code-generation test: Mathematics > Linear Algebra >
%   generalized eigenvalue problems and the QZ factorization (apart from
%   km_ayristir so that a code-generation failure here does not stop the
%   other factorizations). Left eigenvectors, 'chol', 'nobalance' and
%   balance are not supported by Coder R2019b.
%   A : square double matrix (n x n, variable size, n >= 2)

n = size(A, 1);
S = A' * A + eye(n);            % symmetric positive definite

o.eig_gen    = eig(A, S);
[V1, D1]     = eig(A, S);
o.eigg_V     = V1;
o.eigg_D     = D1;
[V2, D2]     = eig(S, eye(n) + S / 10);
o.eigs_V     = V2;
o.eigs_D     = D2;
o.eig_qz     = eig(A, S, 'qz');
[AA, BB, Q6, Z6] = qz(A, S);
o.qz_AA      = AA;
o.qz_BB      = BB;
o.qz_Q       = Q6;
o.qz_Z       = Z6;
[AC, BC, QC, ZC] = qz(A, S, 'complex');
o.qzc_AA     = AC;
o.qzc_BB     = BC;
o.qzc_Q      = QC;
o.qzc_Z      = ZC;
end
