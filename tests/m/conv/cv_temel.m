function [y, z] = cv_temel(x, n)
%CV_TEMEL  Converter test: arithmetic, loops, if, indexing, end.
if nargin < 2
    n = 3;
end
y = zeros(1, n);
for k = 1:n
    y(k) = x(min(k, end)) * k + 0.5;
end
s = 0;
k = 0;
while k < numel(x) && s < 100
    k = k + 1;
    s = s + x(k)^2;
end
if s > 10 || isempty(x)
    z = -s;
elseif s == 0
    z = 0;
else
    z = s / 2;
end
y(end + 1) = z;
y([1 end]) = [];
end
