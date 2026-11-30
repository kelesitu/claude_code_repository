function sys = ip_ref_rss(nx, ny, nu, Ts, opt)
%IP_REF_RSS  Random ss object (see ip_ref_rabcd).
if nargin < 4, Ts = 0; end
if nargin < 5, opt = struct(); end
[A, B, C, D] = ip_ref_rabcd(nx, ny, nu, Ts, opt);
if Ts == 0
    sys = ss(A, B, C, D);
else
    sys = ss(A, B, C, D, Ts);
end
end
