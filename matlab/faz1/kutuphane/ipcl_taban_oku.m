function d = ipcl_taban_oku(s, taban, ad, hataid)
%IPCL_TABAN_OKU  (mrt library helper) bin2dec/hex2dec: each row of a char
%   array (or each cell) read as a number in base 2 or 16. Blanks and
%   nulls are removed and the row is right-justified (leading positions
%   count as zeros), as MATLAB does.
if iscell(s)
    if isempty(s)
        d = zeros(0, 1);
        return;
    end
    s = char(s);
end
if ~ischar(s)
    error(['MATLAB:' ad ':InvalidInputClass'], 'Input must be a character vector, string array, or cell array of character vectors.');
end
if isempty(s)
    d = [];
    return;
end
s = upper(s);
[m, n] = size(s);
d = zeros(m, 1);
for i = 1:m
    r = s(i, :);
    r = r(r ~= ' ' & r ~= char(0));
    v = zeros(1, numel(r));
    for k = 1:numel(r)
        ch = r(k);
        if ch >= '0' && ch <= '9'
            v(k) = double(ch) - 48;
        elseif ch >= 'A' && ch <= 'Z'
            v(k) = double(ch) - 55;
        else
            v(k) = 99;
        end
    end
    if any(v >= taban)
        error(['MATLAB:' ad ':' hataid], 'Input contains characters that are not valid digits.');
    end
    t = 0;
    for k = 1:numel(v)
        t = t * taban + v(k);
    end
    d(i) = t;
end
if n == 0
    d = zeros(m, 1);
end
end
