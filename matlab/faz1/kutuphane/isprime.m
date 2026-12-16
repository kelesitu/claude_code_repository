function isp = isprime(X)
%ISPRIME  True for prime numbers (mrt library).
isp = false(size(X));
for k = 1:numel(X)
    x = double(X(k));
    if x >= 2 && x == floor(x) && isfinite(x)
        r = floor(sqrt(x));
        t = true;
        for d = 2:r
            if mod(x, d) == 0
                t = false;
                break;
            end
        end
        isp(k) = t;
    end
end
end
