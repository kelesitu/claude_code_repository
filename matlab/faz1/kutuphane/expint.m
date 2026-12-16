function y = expint(x)
%EXPINT  Exponential integral E1(x) as in MATLAB expint.m (mrt library):
%   power series where the polynomial test says so, continued fraction
%   elsewhere.
p = [-3.602693626336023e-09 -4.819538452140960e-07 -2.569498322115933e-05 ...
     -6.973790859534190e-04 -1.019573529845792e-02 -7.811863559248197e-02 ...
     -3.012432892762715e-01 -7.773807325735529e-01  8.267661952366478e+00];
polyv = polyval(p, real(x));
y = zeros(size(x));
if any(real(x(:)) < 0) || ~isreal(x)
    y = complex(y);
end
k = find(abs(imag(x)) <= polyv);
if ~isempty(k)
    egamma = 0.57721566490153286061;
    xk = x(k);
    yk = -egamma - log(xk);
    j = 1;
    pterm = xk;
    term = xk;
    while any(abs(term) > ei_eps(yk))
        yk = yk + term;
        j = j + 1;
        pterm = -xk .* pterm / j;
        term = pterm / j;
    end
    y(k) = yk;
end
k = find(abs(imag(x)) > polyv);
if ~isempty(k)
    n = 1;
    xk = x(k);
    am2 = zeros(size(xk));
    bm2 = ones(size(xk));
    am1 = ones(size(xk));
    bm1 = xk;
    f = am1 ./ bm1;
    oldf = Inf(size(xk));
    j = 2;
    while any(abs(f - oldf) > ei_eps(f) * 100)
        alpha = n - 1 + (j / 2);
        a = am1 + alpha * am2;
        b = bm1 + alpha * bm2;
        am2 = am1 ./ b;
        bm2 = bm1 ./ b;
        am1 = a ./ b;
        bm1 = 1;
        f = am1;
        j = j + 1;
        alpha = (j - 1) / 2;
        beta = xk;
        a = beta .* am1 + alpha * am2;
        b = beta .* bm1 + alpha * bm2;
        am2 = am1 ./ b;
        bm2 = bm1 ./ b;
        am1 = a ./ b;
        bm1 = 1;
        oldf = f;
        f = am1;
        j = j + 1;
    end
    y(k) = exp(-xk) .* f - 1i * pi * ((real(xk) < 0) & (imag(xk) == 0));
end
end

function e = ei_eps(v)
e = eps(abs(v));
end
