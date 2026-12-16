function f = factor(n)
%FACTOR  Prime factors (mrt library).
if ~isscalar(n) || ~isreal(n) || n < 0 || floor(n) ~= n
    error('MATLAB:factor:InputNotPosInt', 'Input must be a scalar, non-negative integer.');
end
cls = class(n);
x = double(n);
if x < 4
    f = cast(x, cls);
    return;
end
f = zeros(1, 0);
d = 2;
while d * d <= x
    while mod(x, d) == 0
        f(end + 1) = d; %#ok<AGROW>
        x = x / d;
    end
    d = d + 1;
end
if x > 1
    f(end + 1) = x;
end
f = cast(f, cls);
end
