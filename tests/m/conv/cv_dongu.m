function [r, M] = cv_dongu(n)
%CV_DONGU  Converter test: nested loops, matrix columns, growing arrays.
M = zeros(n);
for i = 1:n
    for j = 1:n
        if j > i
            break;
        end
        M(i, j) = i * 10 + j;
    end
end
r = [];
for col = M
    r(end + 1) = sum(col); %#ok<AGROW>
end
k = 0;
acc = 0;
while k < 100
    k = k + 1;
    if mod(k, 3) == 0
        continue;
    end
    acc = acc + k;
    if acc > 50
        break;
    end
end
r = [r, k, acc];
for v = {1, 'ab', [1 2 3]}
    r(end + 1) = numel(v{1}); %#ok<AGROW>
end
for x = [1 2; 3 4]
    r(end + 1) = x(1) * x(2); %#ok<AGROW>
end
t = 0;
for q = 10:-3:1
    t = t * 10 + q;
end
r(end + 1) = t;
for q = 0.1:0.1:0.5
    t = q;
end
r(end + 1) = t;
end
