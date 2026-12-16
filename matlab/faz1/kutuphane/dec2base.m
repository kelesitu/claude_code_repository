function s = dec2base(d, b, n)
%DEC2BASE  Nonnegative integers to text in base b (mrt library; MATLAB's
%   rules): b is an integer 2..36; the width is at least n. One row per
%   element of d.
if iscell(d)
    d = cell2mat(d);
end
d = double(d(:));
if any(d < 0) || any(d ~= floor(d)) || any(~isfinite(d)) || any(d > flintmax)
    error('MATLAB:dec2base:FirstArg', 'First argument must be an array of integers, 0 <= D <= flintmax.');
end
symbols = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ';
% R2019b takes only a numeric base (no symbol set)
if ~(isnumeric(b) && isscalar(b) && b == floor(b) && b >= 2 && b <= 36)
    error('MATLAB:dec2base:SecondArg', 'Second argument must be an integer, 2 <= B <= 36.');
end
b = double(b);
mx = max([d; 0]);
w = max(1, round(log2(mx + 1) / log2(b)));
while any(b .^ w <= d)
    w = w + 1;
end
if nargin == 3
    w = max(w, n);
end
s = ipcl_taban_yaz(d, b, w);
end
