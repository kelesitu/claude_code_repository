function [sys, num, den] = ip_ref_rtf(ny, nu, nd, Ts, opt)
%IP_REF_RTF  Random tf (each entry: stable denominator of degree nd,
%   numerator of degree <= nd; opt.strict -> degree < nd;
%   opt.monic = false -> random leading denominator coefficient).
if nargin < 4, Ts = 0; end
if nargin < 5, opt = struct(); end
if ~isfield(opt, 'strict'), opt.strict = false; end
if ~isfield(opt, 'monic'), opt.monic = true; end
num = cell(ny, nu);
den = cell(ny, nu);
for i = 1:ny
    for j = 1:nu
        d = real(poly(ip_ref_rroots(nd, Ts)));
        if ~opt.monic
            d = d * (0.5 + 1.5 * rand);
        end
        if opt.strict
            m = max(nd - 1, 0);
        else
            m = nd;
        end
        num{i, j} = randn(1, m + 1);
        den{i, j} = d;
    end
end
if Ts == 0
    sys = tf(num, den);
else
    sys = tf(num, den, Ts);
end
end
