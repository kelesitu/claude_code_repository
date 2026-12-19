function o = km_kucukcoz(A, b) %#codegen
%KM_KUCUKCOZ  Code-generation test: small linear solves (A\b, b'/A,
%   inv(A)*b) on n x n systems, n = 3 ... 20. Measures the cost of the
%   LAPACK calls at small sizes against MATLAB and Coder.
%   A : square double matrix (n x n, variable size, nonsingular)
%   b : double column vector with n elements

o.mldivide = A \ b;
o.mrdivide = b' / A;
o.inv_b    = inv(A) * b;
o.mtimes   = A * b;
