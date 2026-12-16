function s = replaceBetween(str, bas, son, newText, varargin)
%REPLACEBETWEEN  Replace text between start and end markers (mrt library):
%   positions (inclusive by default) or texts (exclusive by default),
%   option 'Boundaries', 'inclusive' | 'exclusive'.
ipcl_metin_kontrol(str, 'replaceBetween');
s = ipcl_uygula(str, @degis, bas, son, newText, varargin);
end

function t = degis(s, bas, son, nt, args)
[a, b] = ipcl_arasi(s, bas, son, args, 'replaceBetween');
t = '';
p = 1;
for k = 1:numel(a)
    t = [t, s(p:a(k) - 1), nt(:).']; %#ok<AGROW>
    p = b(k) + 1;
end
t = [t, s(p:end)];
if isempty(t)
    t = reshape(t, 1, 0);
end
end
