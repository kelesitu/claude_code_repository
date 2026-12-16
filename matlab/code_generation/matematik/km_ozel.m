function o = km_ozel(x, a) %#codegen
%KM_OZEL  Code-generation test: Mathematics > Elementary Math > Special
%   Functions (gamma, beta, error, exponential integral, Legendre,
%   elliptic). Bessel and Airy functions are in km_bessel.
%   x : double row vector (variable length, any real values)
%   a : double row vector of positive values, same length as x

u = 1 ./ (1 + exp(-x));         % in (0, 1)
uc = max(min(u, 1), 0);         % NaN -> 1: the inverse/incomplete functions error on NaN
b = fliplr(a);

% --- gamma family ---------------------------------------------------------
o.gamma_x    = gamma(x);
o.gamma_int  = gamma([1 2 3 4 5 0 -1 -2.5 171 172]);
o.gammaln_a  = gammaln(a);
o.gammainc   = gammainc(a, b);
o.gammainc_u = gammainc(a, b, 'upper');
o.gammaincin = gammaincinv(uc, a);
o.psi_a      = psi(a);
o.psi_1a     = psi(1, a);
o.factor_big = factorial(170);

% --- beta family ----------------------------------------------------------
o.beta_ab    = beta(a, b);
o.betaln_ab  = betaln(a, b);
o.betainc    = betainc(uc, a, b);
o.betainc_u  = betainc(uc, a, b, 'upper');
o.betaincinv = betaincinv(uc, a, b);

% --- error functions ------------------------------------------------------
o.erf_x      = erf(x);
o.erfc_x     = erfc(x);
o.erfcx_x    = erfcx(x);
o.erfinv_u   = erfinv(2 * u - 1);
o.erfcinv_u  = erfcinv(2 * u);
o.erf_edge   = [erf(0), erf(Inf), erf(-Inf), erfinv(1), erfinv(-1), erfcinv(0)];

% --- exponential integral, complete elliptic integrals -------------------------
o.expint_a   = expint(a);
[k, e]       = ellipke(u);
o.ellipke    = [k; e];
end
