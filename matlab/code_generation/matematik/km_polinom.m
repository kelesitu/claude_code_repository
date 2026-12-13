function o = km_polinom(p, q, xd, yd) %#codegen
%KM_POLINOM  Code-generation test: Mathematics > Elementary Math >
%   Polynomials.
%   p, q   : coefficient row vectors (variable length, p(1) and q(1) ~= 0)
%   xd, yd : data row vectors of the same length (at least 5 points)

A = [2 1 0; 1 3 1; 0 1 4];

o.polyval_p  = polyval(p, xd);
o.polyval_A  = polyval(p, A);
o.polyvalm   = polyvalm(p, A);
o.roots_p    = roots(p);
o.roots_lead = roots([0 0 1 -3 2]);
o.roots_zero = roots([1 -1 0 0]);
o.poly_r     = poly([1 2 3]);
o.poly_A     = poly(A);
o.poly_cplx  = poly([1i, -1i, 2]);
o.conv_pq    = conv(p, q);
[qq, rr]     = deconv(conv(p, q) + [zeros(1, numel(p) + numel(q) - 2) 1], q);
o.deconv_q   = qq;
o.deconv_r   = rr;
o.polyder_p  = polyder(p);
o.polyder_pq = polyder(p, q);
[nn, dd]     = polyder(p, q);
o.polyder_nd = [nn, NaN, dd];
o.polyint_p  = polyint(p);
o.polyint_k  = polyint(p, 3);
o.polyfit_1  = polyfit(xd, yd, 1);
o.polyfit_3  = polyfit(xd, yd, 3);
[r, pp, k]   = residue(q, conv(p, [1 0.5]));
o.residue_r  = r;
o.residue_p  = pp;
o.residue_k  = k;
end
