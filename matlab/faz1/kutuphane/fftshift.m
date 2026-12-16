function y = fftshift(x, dim)
%FFTSHIFT  Shift zero-frequency component to the center (mrt library).
if nargin > 1
    y = circshift(x, floor(size(x, dim) / 2), dim);
else
    sz = size(x);
    y = x;
    for d = 1:numel(sz)
        y = circshift(y, floor(sz(d) / 2), d);
    end
end
end
