function t = toeplitz(c, r)
%TOEPLITZ  Toeplitz matrix (mrt library).
if nargin < 2
    c(1) = conj(c(1));
    r = c;
    c = conj(c);
else
    if r(1) ~= c(1)
        warning('MATLAB:toeplitz:DiagonalConflict', 'First element of input column does not match first element of input row. \n         Column wins diagonal conflict.');
    end
end
r = r(:);
p = length(r);
m = length(c);
x = [r(p:-1:2); c(:)];
ij = (0:m - 1)' + (p:-1:1);
t = x(ij);
if isrow(ij) || iscolumn(ij)
    t = reshape(t, size(ij));
end
end
