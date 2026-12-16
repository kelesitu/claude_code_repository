function s = ipcl_taban_yaz(d, b, n)
%IPCL_TABAN_YAZ  (mrt library helper) dec2bin/dec2hex: one row per
%   element, width max(n, digits of the largest element). Exact for every
%   integer-valued double (b is a power of two).
symbols = '0123456789ABCDEF';
mx = max([d; 0]);
w = 0;
while mx >= 1
    mx = floor(mx / b);
    w = w + 1;
end
w = max(w, n);
nd = numel(d);
v = zeros(nd, w);
for i = 1:nd
    x = d(i);
    for k = w:-1:1
        v(i, k) = rem(x, b);
        x = floor(x / b);
    end
end
s = reshape(symbols(v + 1), nd, w);
end
