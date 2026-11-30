function [sys, z, p, k] = ip_ref_rzpk(ny, nu, np, nz, Ts)
%IP_REF_RZPK  Random zpk: np stable poles, nz zeros, random gain per entry.
if nargin < 5, Ts = 0; end
z = cell(ny, nu);
p = cell(ny, nu);
k = zeros(ny, nu);
for i = 1:ny
    for j = 1:nu
        p{i, j} = ip_ref_rroots(np, Ts);
        z{i, j} = ip_ref_rroots(nz, Ts) + 0.5 * (Ts == 0);
        k(i, j) = randn;
    end
end
if Ts == 0
    sys = zpk(z, p, k);
else
    sys = zpk(z, p, k, Ts);
end
end
