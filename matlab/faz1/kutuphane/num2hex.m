function s = num2hex(x)
%NUM2HEX  IEEE bit pattern of double or single values as hexadecimal text
%   (mrt library): one row per element, lower case, 16 (double) or 8
%   (single) characters.
if ~isfloat(x)
    error('MATLAB:num2hex:InvalidInput', 'Input must be a double or single array.');
end
if ~isreal(x)
    error('MATLAB:num2hex:complexInput', 'Input must be real.');
end
x = x(:);
if isa(x, 'single')
    nb = 4;
else
    nb = 8;
end
symbols = '0123456789abcdef';
s = repmat(' ', numel(x), 2 * nb);
for i = 1:numel(x)
    by = double(typecast(x(i), 'uint8'));
    for k = 1:nb
        v = by(nb + 1 - k);
        s(i, 2 * k - 1) = symbols(floor(v / 16) + 1);
        s(i, 2 * k) = symbols(rem(v, 16) + 1);
    end
end
end
