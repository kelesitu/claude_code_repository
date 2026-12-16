function n = count(str, pat, varargin)
%COUNT  Number of non-overlapping occurrences of a pattern (mrt library):
%   count(str, pat[, 'IgnoreCase', tf]); pat may be a cell array of
%   patterns (their counts are added).
ipcl_metin_kontrol(str, 'count');
ic = ipcl_secenek_ic(varargin, 'count');
if ischar(str)
    [b, ~] = ipcl_desen_bul(str, pat, ic);
    n = numel(b);
else
    n = zeros(size(str));
    for k = 1:numel(str)
        [b, ~] = ipcl_desen_bul(str{k}, pat, ic);
        n(k) = numel(b);
    end
end
end
