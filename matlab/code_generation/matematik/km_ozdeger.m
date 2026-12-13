function o = km_ozdeger(A) %#codegen
%KM_OZDEGER  Code-generation test: Mathematics > Linear Algebra >
%   generalized eigenvalue problems (apart from km_ayristir so that a
%   code-generation failure here does not stop the other factorizations).
%   Left eigenvectors, 'chol', 'nobalance', balance and qz are not
%   supported by Coder R2019b.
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
end
