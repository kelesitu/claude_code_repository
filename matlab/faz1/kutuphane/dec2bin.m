function s = dec2bin(d, n)
%DEC2BIN  Nonnegative integers to binary text (mrt library).
if iscell(d)
    d = cell2mat(d);
end
d = double(d(:));
if any(d < 0) || any(d ~= floor(d)) || any(~isfinite(d))
    error('MATLAB:dec2bin:InputMustBeNonNegativeInteger', 'D must be a nonnegative integer.');
end
if nargin < 2
    n = 1;
elseif ~isscalar(n) || n < 0
    error('MATLAB:dec2bin:InvalidBitArg', 'N must be a nonnegative integer.');
else
    n = round(double(n));
end
s = ipcl_taban_yaz(d, 2, n);
end
