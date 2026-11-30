function r = ip_ref_rroots(n, Ts)
%IP_REF_RROOTS  n random stable roots (complex ones in conjugate pairs).
r = zeros(n, 1);
i = 1;
while i <= n
    if i < n && rand < 0.5
        if Ts == 0
            re = -(0.2 + 3 * rand); im = 0.3 + 4 * rand;
        else
            rho = 0.2 + 0.7 * rand; th = 0.2 + 2.5 * rand;
            re = rho * cos(th); im = rho * sin(th);
        end
        r(i) = complex(re, im);
        r(i + 1) = complex(re, -im);
        i = i + 2;
    else
        if Ts == 0
            r(i) = -(0.1 + 5 * rand);
        else
            r(i) = 1.8 * rand - 0.9;
        end
        i = i + 1;
    end
end
end
