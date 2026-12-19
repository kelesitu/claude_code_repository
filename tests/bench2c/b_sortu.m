function f = b_sortu(x)
% sort with index, unique, ismember
[s, i] = sort(x, 'descend');
u = unique(round(x));
tf = ismember(round(x), [1 2 3]);
f = s(1) + i(1) + numel(u) + sum(tf);
end
