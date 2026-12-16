function s = dec2hex(d, n)
%DEC2HEX  Nonnegative integers to hexadecimal text (mrt library).
if iscell(d)
    d = cell2mat(d);
end
d = double(d(:));
if any(d < 0) || any(d ~= floor(d)) || any(~isfinite(d))
    error('MATLAB:dec2hex:FirstArgIsInvalid', 'First argument must contain finite non-negative integers.');
end
if nargin < 2
    n = 1;
elseif ~isscalar(n) || n < 0
    error('MATLAB:dec2hex:InvalidSecondArg', 'N must be a nonnegative integer.');
else
    n = round(double(n));
end
s = ipcl_taban_yaz(d, 16, n);
end
