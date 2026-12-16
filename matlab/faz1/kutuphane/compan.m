function A = compan(c)
%COMPAN  Companion matrix (mrt library).
if min(size(c)) > 1
    error('MATLAB:compan:NeedVectorInput', 'Input argument must be a vector.');
end
n = length(c);
if n <= 1
    A = zeros(0, 'like', c);
elseif n == 2
    A = -c(2) / c(1);
else
    c = c(:).';
    A = diag(ones(1, n - 2, 'like', c), -1);
    A(1, :) = -c(2:n) ./ c(1);
end
end
