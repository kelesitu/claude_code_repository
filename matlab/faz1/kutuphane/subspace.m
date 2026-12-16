function theta = subspace(A, B)
%SUBSPACE  Angle between subspaces (mrt library; same operations as MATLAB).
A = orth(A);
B = orth(B);
if size(A, 2) < size(B, 2)
    tmp = A;
    A = B;
    B = tmp;
end
for k = 1:size(A, 2)
    B = B - A(:, k) * (A(:, k)' * B);
end
theta = asin(min(1, norm(B)));
end
