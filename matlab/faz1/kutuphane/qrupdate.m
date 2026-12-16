function [Q, R] = qrupdate(Q, R, u, v)
%QRUPDATE  Rank-1 update of a QR factorization (mrt library; Givens
%   rotations): Q1*R1 = Q*R + u*v'.
[m, n] = size(R);
w = Q' * u(:);
v = v(:);
for k = m - 1:-1:1
    [G, w(k:k + 1)] = planerot(w(k:k + 1));
    R(k:k + 1, :) = G * R(k:k + 1, :);
    Q(:, k:k + 1) = Q(:, k:k + 1) * G';
end
R(1, :) = R(1, :) + w(1) * v';
for k = 1:min(m - 1, n)
    [G, R(k:k + 1, k)] = planerot(R(k:k + 1, k));
    R(k:k + 1, k + 1:n) = G * R(k:k + 1, k + 1:n);
    Q(:, k:k + 1) = Q(:, k:k + 1) * G';
end
end
