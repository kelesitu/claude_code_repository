function r = cv_mantik(x)
%CV_MANTIK  Converter test: logical indexing, short-circuit, deletion.
r = [];
m = x > 0;
r = [r, sum(m), numel(x(m))];
x(~m) = 0;
r = [r, x];
if isempty(x) | x(1) > 0 %#ok<OR2>
    r(end + 1) = 1;
end
if ~isempty(x) && x(end) == 0
    r(end + 1) = 2;
end
idx = find(x == 0, 1);
if isempty(idx)
    idx = -1;
end
r(end + 1) = idx;
A = reshape(1:16, 4, 4);
A(2, :) = [];
A(:, [1 3]) = 0;
r = [r, A(:)'];
B = A(end, end - 1:end);
r = [r, B];
C = A;
C(C > 10) = -1;
r = [r, C(:)'];
r(end + 1) = any(x < 0) || all(x >= 0);
t = true;
t(3) = true;
r = [r, double(t)];
end
