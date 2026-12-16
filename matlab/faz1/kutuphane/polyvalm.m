function Y = polyvalm(p, X)
%POLYVALM  Evaluate polynomial with matrix argument (mrt library).
[m, n] = size(X);
if m ~= n
    error('MATLAB:polyvalm:NonSquareMatrix', 'Input matrix must be square.');
end
np = length(p);
Y = diag(p(1) * ones(m, 1));
for i = 2:np
    Y = X * Y + diag(p(i) * ones(m, 1));
end
end
