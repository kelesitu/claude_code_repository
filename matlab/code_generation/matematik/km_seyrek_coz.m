function o = km_seyrek_coz(i, j, v, n, b) %#codegen
%KM_SEYREK_COZ  Code-generation test: Mathematics > Sparse Matrices >
%   linear equations with sparse matrices (kept apart from km_seyrek so
%   that a code-generation failure here does not stop the other tests).
%   i, j, v : triplets of an n x n sparse matrix (row vectors, same length)
%   n       : matrix size, double scalar
%   b       : right-hand side, double column vector with n elements

S  = sparse(i, j, v, n, n);
K  = S' * S + speye(n);             % symmetric positive definite
T  = tril(S) + n * speye(n);        % lower triangular, nonsingular

o.mldiv_K    = K \ b;
o.mldiv_T    = T \ b;
o.mldiv_full = full(K \ [b, 2 * b]);
o.mrdiv_K    = (K.' \ b).';
o.mldiv_SD   = full(K) \ b;
end
