function x = hex2num(s)
%HEX2NUM  IEEE hexadecimal bit pattern to double (mrt library): rows
%   shorter than 16 characters are padded on the right with zeros.
if iscell(s)
    s = char(s);
end
if ~ischar(s)
    error('MATLAB:hex2num:InputMustBeText', 'Input must be a character vector, string array, or cell array of character vectors.');
end
[m, n] = size(s);
if n > 16
    error('MATLAB:hex2num:OutOfRange', 'Input character vector must have no more than 16 characters.');
end
r = lower(s);
r(r == ' ' | r == char(0)) = '0';
r = [r, repmat('0', m, 16 - n)];
tbl = 99 * ones(1, 128);
tbl(double('0') + 1:double('9') + 1) = 0:9;
tbl(double('a') + 1:double('f') + 1) = 10:15;
code = double(r);
V = 99 * ones(m, 16);
ok = code < 128;
V(ok) = tbl(code(ok) + 1);
if any(V(:) > 15)
    error('MATLAB:hex2num:InvalidInput', 'Input contains characters that are not hexadecimal digits.');
end
by = V(:, 1:2:end) * 16 + V(:, 2:2:end);           % m-by-8, most significant first
by = uint8(reshape(fliplr(by).', [], 1));
x = reshape(typecast(by, 'double'), m, 1);
if m == 0
    x = zeros(0, 1);
end
end
