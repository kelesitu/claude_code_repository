function o = km_bessel(a, nu) %#codegen
%KM_BESSEL  Code-generation test: Mathematics > Elementary Math > Special
%   Functions: Bessel and Airy functions (kept apart from km_ozel so that a
%   code-generation failure here does not stop the other tests).
%   a  : double row vector of positive values (variable length)
%   nu : real order, scalar double

z = complex(a, fliplr(a) / 2);

o.besselj_0  = besselj(0, a);
o.besselj_nu = besselj(nu, a);
o.bessely_nu = bessely(nu, a);
o.besseli_nu = besseli(nu, a);
o.besselk_nu = besselk(nu, a);
o.besselj_sc = besselj(nu, a, 1);
o.besseli_sc = besseli(nu, a, 1);
o.besselk_sc = besselk(nu, a, 1);
o.besselh_1  = besselh(nu, 1, a);
o.besselh_2  = besselh(nu, 2, a);
o.besselj_z  = besselj(1, z);
o.besselk_z  = besselk(1, z);
o.airy_0     = airy(0, a);
o.airy_1     = airy(1, a);
o.airy_2     = airy(2, a);
o.airy_3     = airy(3, a);
o.airy_neg   = airy(0, -a);
end
