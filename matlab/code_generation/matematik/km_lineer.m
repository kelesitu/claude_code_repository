function o = km_lineer(A, b, B) %#codegen
%KM_LINEER  Code-generation test: Mathematics > Linear Algebra > Linear
%   Equations, Matrix Operations and Transformations, Norms and Condition.
%   (Factorizations and eigenvalues are in km_ayristir.)
%   A : square double matrix (n x n, variable size, nonsingular)
%   b : double column vector with n elements
%   B : rectangular double matrix (m x k, variable size, m > k)

n  = size(A, 1);
S  = A' * A + eye(n);                 % symmetric positive definite
L  = tril(A) + n * eye(n);            % lower triangular, nonsingular
c  = B * (1:size(B, 2))' + 0.25;      % right-hand side for least squares

% --- linear equations -------------------------------------------------------
o.mldivide   = A \ b;
o.mrdivide   = b' / A;
o.mldiv_mat  = A \ [b, 2 * b];
o.mldiv_ls   = B \ c;
o.mldiv_un   = B' \ (1:size(B, 2))';
o.mldiv_spd  = S \ b;
o.mldiv_tri  = L \ b;
o.inv_A      = inv(A);
o.inv_S      = inv(S);
o.pinv_B     = pinv(B);
o.pinv_tol   = pinv(B, 0.5);
o.linsolve_L = linsolve(L, b, struct('LT', true));   % options must be constant
o.linsolve_A = linsolve(A, b);

% --- matrix operations ------------------------------------------------------
o.det_A      = det(A);
o.det_S      = det(S);
o.rank_A     = rank(A);
o.rank_B     = rank(B);
o.rank_def   = rank([1 2; 2 4; 3 6]);
o.rank_tol   = rank(B, 0.5);
o.trace_A    = trace(A);
o.null_B     = null(B');
o.orth_B     = orth(B);
o.kron_A     = kron(A(1:2, 1:2), [1 2; 0 1]);
o.mpow_A2    = A ^ 2;
o.mpow_Am1   = A ^ -1;
o.mpow_Sh    = S ^ 0.5;
o.expm_A     = expm(A / (1 + norm(A, 1)));
o.logm_S     = logm(S);
o.sqrtm_S    = sqrtm(S);
o.transp     = A.';
o.ctransp    = (A + 1i * L)';

% --- norms and condition ----------------------------------------------------
o.norm_2     = norm(A);
o.norm_1     = norm(A, 1);
o.norm_inf   = norm(A, Inf);
o.norm_fro   = norm(A, 'fro');
o.norm_v2    = norm(b);
o.norm_v1    = norm(b, 1);
o.norm_vinf  = norm(b, Inf);
o.norm_vmi   = norm(b, -Inf);
o.norm_v3    = norm(b, 3);
o.vecnorm_A  = vecnorm(A);
o.vecnorm_A1 = vecnorm(A, 1, 2);
o.cond_A     = cond(A);
o.cond_A1    = cond(A, 1);
o.cond_Afro  = cond(A, 'fro');
o.rcond_A    = rcond(A);
o.rcond_S    = rcond(S);

% --- structure tests --------------------------------------------------------
o.issym      = [issymmetric(S), issymmetric(A), issymmetric(A, 1e10)];
o.isherm     = [ishermitian(S), ishermitian(A + 1i * A')];
o.isdiag     = [isdiag(eye(3)), isdiag(A)];
o.istri      = [istriu(triu(A)), istril(L), istriu(A)];
o.isbanded   = [isbanded(A, 1, 1), isbanded(L, n, 0)];
[lo, up]     = bandwidth(A);
o.bandwidth  = [lo, up];
end
