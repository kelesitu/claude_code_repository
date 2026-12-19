function z = b_ridge(A, b, lam)
% ridge regression normal equations
n = size(A, 2);
K = A' * A + lam * eye(n);
z = K \ (A' * b);
end
