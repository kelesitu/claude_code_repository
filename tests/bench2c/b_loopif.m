function f = b_loopif(x, t)
% loop with if/elseif, mod, rem, floor, and a while bisection
f = 0;
for k = 1:numel(x)
    v = x(k);
    if v > t && mod(k, 2) == 0
        f = f + floor(v);
    elseif v < t / 2
        f = f - v;
    else
        f = f + rem(k, 3);
    end
end
lo = 0;
hi = 10;
while hi - lo > 1e-9
    mid = (lo + hi) / 2;
    if mid * mid > t + abs(f) / 100
        hi = mid;
    else
        lo = mid;
    end
end
f = f + lo;
end
