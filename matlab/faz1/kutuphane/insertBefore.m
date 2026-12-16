function s = insertBefore(str, pat, newText)
%INSERTBEFORE  Insert text before a position or before every occurrence
%   of a pattern (mrt library).
ipcl_metin_kontrol(str, 'insertBefore');
s = ipcl_uygula(str, @ekle, pat, newText);
end

function t = ekle(s, pat, nt)
nt = nt(:).';
if isnumeric(pat)
    if ~isscalar(pat) || pat ~= fix(pat) || pat < 1 || pat > numel(s) + 1
        error('MATLAB:insertBefore:OutOfRange', 'Position must be an integer between 1 and the text length plus 1.');
    end
    t = [s(1:pat - 1), nt, s(pat:end)];
    return;
end
[b, ~] = ipcl_desen_bul(s, pat, false);
t = '';
p = 1;
for k = 1:numel(b)
    t = [t, s(p:b(k) - 1), nt]; %#ok<AGROW>
    p = b(k);
end
t = [t, s(p:end)];
end
