function s = replace(str, old, new)
%REPLACE  Replace every occurrence of old by new (mrt library); old may be
%   a cell array, new then a single text or one per pattern.
ipcl_metin_kontrol(str, 'replace');
if ischar(old)
    old = {old};
end
if ischar(new)
    new = {new};
end
if numel(new) ~= 1 && numel(new) ~= numel(old)
    error('MATLAB:string:ReplaceMustBeSameSizeOrScalar', 'Replacement text must be either scalar or the same size as the match text.');
end
if ischar(str)
    s = degis(str, old, new);
else
    s = str;
    for k = 1:numel(str)
        s{k} = degis(str{k}, old, new);
    end
end
end

function t = degis(s, old, new)
[b, L] = ipcl_desen_bul(s, old, false);
t = '';
p = 1;
for k = 1:numel(b)
    pat = s(b(k):b(k) + L(k) - 1);
    j = 1;
    if numel(new) > 1
        % the longest-matching pattern; first of equal ones
        for q = 1:numel(old)
            if isequal(old{q}(:).', pat)
                j = q;
                break;
            end
        end
    end
    t = [t, s(p:b(k) - 1), new{j}(:).']; %#ok<AGROW>
    p = b(k) + L(k);
end
t = [t, s(p:end)];
if isempty(t)
    t = reshape(t, 1, 0);
end
end
