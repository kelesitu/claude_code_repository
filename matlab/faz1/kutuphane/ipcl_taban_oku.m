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
[m, n] = size(s);
% digit values through a table of the character codes (99: not a digit)
tbl = 99 * ones(1, 128);
tbl(double('0') + 1:double('9') + 1) = 0:9;
tbl(double('A') + 1:double('Z') + 1) = 10:35;
tbl(double('a') + 1:double('z') + 1) = 10:35;
code = double(s);
V = 99 * ones(m, n);
ok = code < 128;
V(ok) = tbl(code(ok) + 1);
blank = (s == ' ' | s == char(0));
if any(blank(:))
    % blanks are removed and the row is right-justified: the digits move
    % to the end of the row, the free positions count as zeros
    W = zeros(m, n);
    for i = 1:m
        r = V(i, ~blank(i, :));
        W(i, n - numel(r) + 1:n) = r;
    end
    V = W;
end
if any(V(:) >= taban)
    error(['MATLAB:' ad ':' hataid], 'Input contains characters that are not valid digits.');
end
p = taban .^ (n - 1:-1:0);
d = sum(V .* p, 2);
if n == 0
    d = zeros(m, 1);
end
end
