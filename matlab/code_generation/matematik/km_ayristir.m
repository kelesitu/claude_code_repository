function o = km_ayristir(A, M) %#codegen
%KM_AYRISTIR  Code-generation test: Mathematics > Linear Algebra >
%   Factorizations, Eigenvalues and Singular Values (generalized problems,
%   left eigenvectors, balancing and QZ are in km_ozdeger).
%   A : square double matrix (n x n, variable size, n >= 2)
%   M : rectangular double matrix (m x k, variable size, m > k)
%   Note: signs and phases of computed vectors (eigenvectors, singular
%   vectors, Q factors) are not unique; MATLAB's own choice is recorded.

n = size(A, 1);
S = A' * A + eye(n);            % symmetric positive definite
N = A - A';                     % skew-symmetric (eigenvalues on the axis)

% --- LU -------------------------------------------------------------------
[L1, U1, P1] = lu(A);
o.lu3_L      = L1;
o.lu3_U      = U1;
o.lu3_P      = P1;
[L2, U2]     = lu(A);
o.lu2_L      = L2;
o.lu2_U      = U2;
[L3, U3, p3] = lu(A, 'vector');
o.luv_L      = L3;
o.luv_U      = U3;
o.luv_p      = p3;
[L4, U4, P4] = lu(M);
o.lur_L      = L4;
o.lur_U      = U4;
o.lur_P      = P4;

% --- QR ---------------------------------------------------------------------
[Q1, R1]     = qr(M);
o.qr_Q       = Q1;
o.qr_R       = R1;
[Q2, R2]     = qr(M, 0);
o.qr0_Q      = Q2;
o.qr0_R      = R2;
[Q3, R3, E3] = qr(M);
o.qrp_Q      = Q3;
o.qrp_R      = R3;
o.qrp_E      = E3;
[Q4, R4, e4] = qr(M, 0);
o.qr0p_Q     = Q4;
o.qr0p_R     = R4;
o.qr0p_e     = e4;
[Q5, R5]     = qr(A);
o.qrA_Q      = Q5;
o.qrA_R      = R5;

% --- Cholesky ---------------------------------------------------------------
o.chol_S     = chol(S);
o.chol_low   = chol(S, 'lower');
[R6, f6]     = chol(N + eye(n) * 0.5);
o.chol_fail  = R6;
o.chol_flag  = f6;

% --- eigenvalues ------------------------------------------------------------
o.eig_S      = eig(S);
[V1, D1]     = eig(S);
o.eigv_S_V   = V1;
o.eigv_S_D   = D1;
o.eig_A      = eig(A);
[V2, D2]     = eig(A);
o.eigv_A_V   = V2;
o.eigv_A_D   = D2;
o.eig_N      = eig(N);
o.eig_herm   = eig(S + 1i * N);

% --- singular values --------------------------------------------------------
o.svd_M      = svd(M);
[U1, S1, W1] = svd(M);
o.svd_U      = U1;
o.svd_S      = S1;
o.svd_V      = W1;
[U2, S2, W2] = svd(M, 0);
o.svd0_U     = U2;
o.svd0_S     = S2;
o.svd0_V     = W2;
[U3, S3, W3] = svd(M, 'econ');
o.svde_U     = U3;
o.svde_S     = S3;
o.svde_V     = W3;
o.svd_A      = svd(A);
o.svd_cplx   = svd(A + 1i * N);

% --- Schur, Hessenberg ------------------------------------------------------
[U5, T5]     = schur(A);
o.schur_U    = U5;
o.schur_T    = T5;
[U6, T6]     = schur(A, 'complex');
o.schurc_U   = U6;
o.schurc_T   = T6;
o.schur_T1   = schur(S);
[P7, H7]     = hess(A);
o.hess_P     = P7;
o.hess_H     = H7;
end
