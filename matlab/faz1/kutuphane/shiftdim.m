function [b, nshifts] = shiftdim(x, n)
%SHIFTDIM  Shift dimensions (mrt library; same rules as MATLAB).
siz = size(x);
if nargin == 1
    n = find(siz ~= 1, 1, 'first') - 1;
    if isempty(n)
        n = 0;
    end
end
if n > 0
    n = rem(n, ndims(x));
    if n > 0
        b = permute(x, [n + 1:ndims(x), 1:n]);
    else
        b = x;
    end
elseif n < 0
    b = reshape(x, [ones(1, -n), siz]);
else
    b = x;
end
nshifts = n;
end
