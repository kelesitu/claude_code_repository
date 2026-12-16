function s = extractBefore(str, pat)
%EXTRACTBEFORE  Text before a position or before the first occurrence of a
%   pattern (mrt library).
ipcl_metin_kontrol(str, 'extractBefore');
s = ipcl_uygula(str, @ayir, pat);
end

function t = ayir(s, pat)
if isnumeric(pat)
    if ~isscalar(pat) || pat ~= fix(pat) || pat < 1 || pat > numel(s) + 1
        error('MATLAB:extractBefore:OutOfRange', 'Position must be an integer between 1 and the text length plus 1.');
    end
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
