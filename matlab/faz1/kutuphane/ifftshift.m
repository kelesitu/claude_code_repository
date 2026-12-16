function y = ifftshift(x, dim)
%IFFTSHIFT  Inverse of fftshift (mrt library).
if nargin > 1
    y = circshift(x, ceil(size(x, dim) / 2), dim);
else
    sz = size(x);
    y = x;
    for d = 1:numel(sz)
        y = circshift(y, ceil(sz(d) / 2), d);
    end
end
end
