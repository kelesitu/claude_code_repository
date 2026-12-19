function f = b_mask(x, t)
% relational masks, logical indexing, find, any/all
m = x > t;
s = sum(x(m));
c = sum(m);
k = find(x > 2 * t, 1);
if isempty(k)
    k = 0;
end
if any(x < 0) || all(m)
    f = -1;
else
    f = s + c + k;
end
end
