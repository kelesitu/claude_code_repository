function yi = interp1q(x, y, xi)
%INTERP1Q  Quick 1-D linear interpolation (mrt library). x: monotonically
%   increasing column, y: rows matching x, xi: column of query points;
%   NaN outside [x(1), x(end)].
n = numel(x);
x = x(:);
if isvector(y)
    y = y(:);
end
xi = xi(:);
r = sum(bsxfun(@le, x.', xi), 2);
r(xi == x(n)) = n - 1;
ind = find(r > 0 & r < n);
yi = NaN(numel(xi), size(y, 2), class(y));
if ~isempty(ind)
    rind = r(ind);
    xrind = x(rind);
    u = (xi(ind) - xrind) ./ (x(rind + 1) - xrind);
    yrind = y(rind, :);
    yi(ind, :) = yrind + bsxfun(@times, y(rind + 1, :) - yrind, u);
end
end
