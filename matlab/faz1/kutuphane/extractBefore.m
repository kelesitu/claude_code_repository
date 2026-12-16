function s = extractBefore(str, pat)
%EXTRACTBEFORE  Text before a position or before the first occurrence of a
%   pattern (mrt library).
ipcl_metin_kontrol(str, 'extractBefore');
s = ipcl_uygula(str, @ayir, pat);
end

function t = ayir(s, pat)
if isnumeric(pat)
    ipcl_konum(pat, 1, numel(s) + 1);
    t = s(1:pat - 1);
else
    [b, ~] = ipcl_desen_bul(s, pat, false);
    if isempty(b)
        t = '';
        return;
    end
    t = s(1:b(1) - 1);
end
if isempty(t)
    t = reshape(t, 1, 0);
end
end
