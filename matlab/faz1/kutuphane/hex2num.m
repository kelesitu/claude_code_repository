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
x = zeros(m, 1);
for i = 1:m
    r = lower(s(i, :));
    r(r == ' ' | r == char(0)) = '0';
    r = [r, repmat('0', 1, 16 - n)];
    v = zeros(1, 16);
    for k = 1:16
        ch = r(k);
        if ch >= '0' && ch <= '9'
            v(k) = double(ch) - 48;
        elseif ch >= 'a' && ch <= 'f'
            v(k) = double(ch) - 87;
        else
            error('MATLAB:hex2num:InvalidInput', 'Input contains characters that are not hexadecimal digits.');
        end
    end
    by = uint8(v(15:-2:1) * 16 + v(16:-2:2));
    x(i) = typecast(by, 'double');
end
end
