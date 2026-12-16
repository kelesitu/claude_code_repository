function P = pascal(n, k, classname)
%PASCAL  Pascal matrix (mrt library; k = 0 only).
if nargin < 3
    classname = 'double';
end
if nargin < 2 || isempty(k)
    k = 0;
end
P = diag((-1) .^ (0:n - 1));
P(:, 1) = ones(n, 1);
for j = 2:n - 1
    for i = j + 1:n
        P(i, j) = P(i - 1, j) - P(i - 1, j - 1);
    end
end
if k == 0
    P = P * P';
elseif k == 2
    P = rot90(P, 3);
    if rem(n, 2) == 0
        P = -P;
    end
end
P = cast(P, classname);
end
