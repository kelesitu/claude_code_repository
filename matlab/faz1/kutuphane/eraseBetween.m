function s = eraseBetween(str, bas, son, varargin)
%ERASEBETWEEN  Delete text between start and end markers (mrt library):
%   positions (inclusive by default) or texts (exclusive by default),
%   option 'Boundaries', 'inclusive' | 'exclusive'.
ipcl_metin_kontrol(str, 'eraseBetween');
s = ipcl_uygula(str, @sil, bas, son, varargin);
end

function t = sil(s, bas, son, args)
[a, b] = ipcl_arasi(s, bas, son, args, 'eraseBetween');
keep = true(1, numel(s));
for k = 1:numel(a)
    keep(a(k):b(k)) = false;
end
t = s(keep);
if isempty(t)
    t = reshape(t, 1, 0);
end
end
