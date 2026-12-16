function s = dec2base(d, b, n)
%DEC2BASE  Nonnegative integers to text in base b (mrt library; MATLAB's
%   rules): b is 2..36 or a character vector of digit symbols; the width
%   is at least n. One row per element of d.
if iscell(d)
    d = cell2mat(d);
end
d = double(d(:));
if any(d < 0) || any(d ~= floor(d)) || any(~isfinite(d))
    error('MATLAB:dec2base:FirstArg', 'D must be a nonnegative integer.');
end
symbols = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ';
if ischar(b)
    symbols = b(:).';
    b = numel(symbols);
    if b < 2 || numel(unique(symbols)) ~= b || any(isspace(symbols))
        error('MATLAB:dec2base:SymbolSet', 'Symbol set must contain unique, non-blank characters.');
    end
else
    if ~isscalar(b) || b < 2 || b > 36 || b ~= floor(b)
        error('MATLAB:dec2base:SecondArg', 'Base must be an integer between 2 and 36.');
    end
end
mx = max([d; 0]);
w = max(1, round(log2(mx + 1) / log2(b)));
while any(b .^ w <= d)
    w = w + 1;
end
if nargin == 3
    w = max(w, n);
end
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
