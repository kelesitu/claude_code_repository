function H = hankel(c, r)
%HANKEL  Hankel matrix (mrt library).
c = c(:);
nc = length(c);
if nargin < 2
    r = zeros(size(c), 'like', c);
elseif c(nc) ~= r(1)
    warning('MATLAB:hankel:AntiDiagonalConflict', 'Last element of input column does not match first element of input row. \n         Column wins anti-diagonal conflict.');
end
r = r(:);
nr = length(r);
x = [c; r(2:nr, 1)];
cidx = (1:nc)';
ridx = 0:(nr - 1);
H = cidx + ridx;
H(:) = x(H);
end
