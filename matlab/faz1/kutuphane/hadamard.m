function H = hadamard(n, classname)
%HADAMARD  Hadamard matrix, n a power of 2 (mrt library; also 12 * 2^k, 20 * 2^k).
if nargin < 2
    classname = 'double';
end
[f, e] = log2([n n / 12 n / 20]);
k = find(f == 1 / 2 & e > 0);
if isempty(k)
    error('MATLAB:hadamard:InvalidInput', 'N must be 2^k, 12*2^k or 20*2^k for some integer k.');
end
e = e(k) - 1;
if k == 1
    H = ones(1, classname);
elseif k == 2
    H = [ones(1, 12, classname); ones(11, 1, classname), ...
         toeplitz([-1 -1 1 -1 -1 -1 1 1 1 -1 1], [-1 1 -1 1 1 1 -1 -1 -1 1 -1])];
else
    H = [ones(1, 20, classname); ones(19, 1, classname), ...
         hankel([-1 -1 1 1 -1 -1 -1 -1 1 -1 1 -1 1 1 1 1 -1 -1 1], ...
                [1 -1 -1 1 1 -1 -1 -1 -1 1 -1 1 -1 1 1 1 1 -1 -1])];
end
for i = 1:e
    H = [H H; H -H];
end
end
