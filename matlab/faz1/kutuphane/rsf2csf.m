function [U, T] = rsf2csf(U, T)
%RSF2CSF  Real block diagonal Schur form to complex Schur form (mrt library;
%   same operations as MATLAB).
if nargin ~= 2
    error('MATLAB:rsf2csf:NotEnoughInputs', 'Not enough input arguments.');
end
if ~isreal(T) || ~isreal(U)
    error('MATLAB:rsf2csf:ComplexInput', 'Inputs must be real.');
end
n = size(T, 2);
for m = n:-1:2
    if T(m, m - 1) ~= 0
        k = m - 1:m;
        mu = eig(T(k, k)) - T(m, m);
        r = hypot(mu(1), T(m, m - 1));
        c = mu(1) / r;
        s = T(m, m - 1) / r;
        G = [c' s; -s c];
        T(k, m - 1:n) = G * T(k, m - 1:n);
        T(1:m, k) = T(1:m, k) * G';
        U(:, k) = U(:, k) * G';
        T(m, m - 1) = 0;
    end
end
end
