function s = insertAfter(str, pat, newText)
%INSERTAFTER  Insert text after a position or after every occurrence of a
%   pattern (mrt library).
ipcl_metin_kontrol(str, 'insertAfter');
s = ipcl_uygula(str, @ekle, pat, newText);
end

function t = ekle(s, pat, nt)
nt = nt(:).';
if isnumeric(pat)
    if ~isscalar(pat) || pat ~= fix(pat) || pat < 0 || pat > numel(s)
        error('MATLAB:insertAfter:OutOfRange', 'Position must be an integer between 0 and the text length.');
    end
    t = [s(1:pat), nt, s(pat + 1:end)];
    return;
end
[b, L] = ipcl_desen_bul(s, pat, false);
t = '';
p = 1;
for k = 1:numel(b)
    e = b(k) + L(k) - 1;
    t = [t, s(p:e), nt]; %#ok<AGROW>
    p = e + 1;
end
t = [t, s(p:end)];
end
