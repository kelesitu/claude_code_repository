function p = primes(n)
%PRIMES  Prime numbers up to n (mrt library).
if ~isscalar(n)
    error('MATLAB:primes:InputNotScalar', 'Input must be a scalar.');
end
cls = class(n);
n = double(n);
if n < 2
    p = zeros(1, 0, cls);
    return;
end
p = true(1, floor(n));
p(1) = false;
for k = 2:floor(sqrt(n))
    if p(k)
        p(k * k:k:end) = false;
    end
end
p = cast(find(p), cls);
end
