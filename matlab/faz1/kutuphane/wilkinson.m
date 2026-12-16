function W = wilkinson(n, classname)
%WILKINSON  Wilkinson's eigenvalue test matrix (mrt library).
if nargin < 2
    classname = 'double';
end
m = (n - 1) / 2;
e = ones(n - 1, 1, classname);
W = diag(abs(-m:m)) + diag(e, 1) + diag(e, -1);
W = cast(W, classname);
end
