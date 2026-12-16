function A = vander(c)
%VANDER  Vandermonde matrix (mrt library).
c = c(:);
n = length(c);
if n == 0
    A = reshape(c, 0, 0);
    return;
end
A = repmat(c, 1, n);
A(:, n) = 1;
A = cumprod(A, 2, 'reverse');
end
