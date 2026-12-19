function s = b_matloop(A)
% nested loops over a matrix
[m, n] = size(A);
s = 0;
for j = 1:n
    for i = 1:m
        s = s + A(i, j) * i / j;
    end
end
end
