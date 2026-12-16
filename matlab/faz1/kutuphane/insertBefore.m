function s = insertBefore(str, pat, newText)
%INSERTBEFORE  Insert text before a position or before every occurrence
%   of a pattern (mrt library).
ipcl_metin_kontrol(str, 'insertBefore');
s = ipcl_uygula(str, @ekle, pat, newText);
end

function t = ekle(s, pat, nt)
nt = nt(:).';
if isnumeric(pat)
    ipcl_konum(pat, 1, numel(s) + 1);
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
