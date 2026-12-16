function s = ipcl_taban_yaz(d, b, n)
%IPCL_TABAN_YAZ  (mrt library helper) dec2bin/dec2hex/dec2base digits: one
%   row per element of the column d, width max(n, digits of the largest
%   element), as MATLAB's dec2base: the last column is rem(d, b), then
%   d = floor(d / b) column by column (exact for every integer-valued
%   double when b is a power of two).
symbols = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ';
mx = max([d; 0]);
w = 0;
while mx >= 1
    mx = floor(mx / b);
    w = w + 1;
end
w = max(w, n);
nd = numel(d);
v = zeros(nd, w);
x = d;
for k = w:-1:1
    v(:, k) = rem(x, b);
    x = floor(x / b);
end
s = reshape(symbols(v + 1), nd, w);
end
