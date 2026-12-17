function out = cv_ewfn(n)
%CV_EWFN  Converter test: element-wise builtins (abs, max, mod, hypot, ...)
%   fused into one loop with the operators, on every class and size.
x = linspace(-3.5, 3.5, 2 * n + 1);
y = [x(2:end), NaN];
z = reshape(1:12, 3, 4) - 6.5;
out = {};
for m = 0:7
    a = pickv(m, x);
    b = pickv(m, y);
    out{end + 1} = tryit(@() abs(a) + 1); %#ok<*AGROW>
    out{end + 1} = tryit(@() max(a, 0) .* b);
    out{end + 1} = tryit(@() min(a, b) - max(a, b));
    out{end + 1} = tryit(@() mod(a, 3) + rem(b, 2));
    out{end + 1} = tryit(@() mod(a, -2.5) .* rem(a, 0));
    out{end + 1} = tryit(@() hypot(a, b) + atan2(a, b));
    out{end + 1} = tryit(@() round(a * 2) / 2 + fix(b) - floor(a) + ceil(b));
    out{end + 1} = tryit(@() sign(a) .* exp(-abs(b)));
    out{end + 1} = tryit(@() sin(a) + cos(b) .* tan(a / 4));
    out{end + 1} = tryit(@() atan(a) + sinh(b / 2) - cosh(a / 3) + tanh(b) + asinh(a));
    out{end + 1} = tryit(@() max(a, z(1)) + min(2, b));
    out{end + 1} = tryit(@() abs(z) .* max(z, -1));
    out{end + 1} = tryit(@() max(a', b));
    out{end + 1} = tryit(@() 2 * abs(a(1)) * b);
    out{end + 1} = tryit(@() abs(a) * b);
    out{end + 1} = tryit(@() mod(a, b));
    out{end + 1} = tryit(@() max(abs(a), [], 2));
end
r = x;
r = max(r, 0);
out{end + 1} = r;
r = abs(r - 1) + r;
out{end + 1} = r;
s = z;
s = mod(s, 4);
out{end + 1} = s;
t = 0;
for k = 1:n
    t = t + max(abs(x - k), 1);
end
out{end + 1} = t;
q = -0;
out{end + 1} = 1 ./ abs(q);
out{end + 1} = 1 ./ sign([-0, 0]);
out{end + 1} = max([NaN 1 NaN], [2 NaN NaN]);
out{end + 1} = min([NaN 1 NaN], [2 NaN NaN]);
out{end + 1} = round([-2.5 -1.5 -0.5 0.5 1.5 2.5]);
out{end + 1} = mod([5 -5 5 -5 0 Inf], [3 3 -3 -3 0 2]);
out{end + 1} = rem([5 -5 5 -5 0 Inf], [3 3 -3 -3 0 2]);
end

function v = pickv(m, x)
switch m
    case 0
        v = x;
    case 1
        v = int16(round(x));
    case 2
        v = single(x);
    case 3
        v = x > 0;
    case 4
        v = x + 1i;
    case 5
        v = x(1);
    case 6
        v = zeros(1, 0);
    otherwise
        v = 'abcdefghijklmnop';
        v = v(1:numel(x));
end
end

function r = tryit(f)
try
    r = f();
catch e
    r = e.message;
end
end
