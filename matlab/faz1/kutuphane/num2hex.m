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
nx = numel(x);
B = double(typecast(x, 'uint8'));
B = flipud(reshape(B, nb, nx));      % bytes of each element, most significant first
H = symbols(floor(B / 16) + 1);
L = symbols(rem(B, 16) + 1);
T = [reshape(H, 1, []); reshape(L, 1, [])];
s = reshape(T, 2 * nb, nx).';
if nx == 0
    s = repmat(' ', 0, 2 * nb);
end
end
