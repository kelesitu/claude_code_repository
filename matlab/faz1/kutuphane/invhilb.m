function H = invhilb(n, classname)
%INVHILB  Inverse Hilbert matrix (mrt library).
if nargin < 2
    classname = 'double';
end
H = zeros(n, classname);
p = cast(n, classname);
for i = 1:n
    if i > 1
        p = ((n - i + 1) * p * (n + i - 1)) / (i - 1)^2;
    end
    r = p * p;
    H(i, i) = r / (2 * i - 1);
    for j = i + 1:n
        r = -((n - j + 1) * r * (n + j - 1)) / (j - 1)^2;
        H(i, j) = r / (i + j - 1);
        H(j, i) = r / (i + j - 1);
    end
end
end
