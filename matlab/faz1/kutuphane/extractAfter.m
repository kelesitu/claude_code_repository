function s = extractAfter(str, pat)
%EXTRACTAFTER  Text after a position or after the first occurrence of a
%   pattern (mrt library).
ipcl_metin_kontrol(str, 'extractAfter');
s = ipcl_uygula(str, @ayir, pat);
end

function t = ayir(s, pat)
if isnumeric(pat)
    ipcl_konum(pat, 0, numel(s));
    t = s(pat + 1:end);
else
    [b, L] = ipcl_desen_bul(s, pat, false);
    if isempty(b)
        t = '';
        return;
    end
    t = s(b(1) + L(1):end);
end
if isempty(t)
    t = reshape(t, 1, 0);
end
end
