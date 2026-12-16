function s = erase(str, pat)
%ERASE  Delete every occurrence of a pattern (mrt library).
ipcl_metin_kontrol(str, 'erase');
if ischar(str)
    s = sil(str, pat);
else
    s = str;
    for k = 1:numel(str)
        s{k} = sil(str{k}, pat);
    end
end
end

function t = sil(s, pat)
[b, L] = ipcl_desen_bul(s, pat, false);
keep = true(1, numel(s));
for k = 1:numel(b)
    keep(b(k):b(k) + L(k) - 1) = false;
end
t = s(keep);
if isempty(t)
    t = reshape(t, 1, 0);
end
end
