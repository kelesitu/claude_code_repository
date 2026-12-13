function o = km_trig(x, z) %#codegen
%KM_TRIG  Code-generation test: Mathematics > Elementary Math >
%   Trigonometry, Exponents and Logarithms, Complex Numbers.
%   x : double row vector (variable length, any real values)
%   z : complex double row vector (variable length)
%   Real inputs are kept inside each function's real domain, because
%   generated code gives no complex result for a real input (MATLAB would
%   switch to complex); the complex branch is tested with z.

u = x ./ (1 + abs(x));          % in (-1, 1)
v = 1 + abs(x);                 % >= 1
w = abs(x);                     % >= 0

% --- trigonometry (radians) ---------------------------------------------
o.sin_x      = sin(x);
o.cos_x      = cos(x);
o.tan_x      = tan(x);
o.sec_x      = sec(x);
o.csc_x      = csc(x);
o.cot_x      = cot(x);
o.asin_u     = asin(u);
o.acos_u     = acos(u);
o.atan_x     = atan(x);
o.asec_v     = asec(v);
o.acsc_v     = acsc(v);
o.acot_x     = acot(x);
o.atan2_xy   = atan2(x, fliplr(x));
o.hypot_xy   = hypot(x, fliplr(x));

% --- trigonometry (degrees) and conversions -----------------------------
o.sind_x     = sind(x * 30);
o.cosd_x     = cosd(x * 30);
o.tand_x     = tand(x * 30);
o.secd_x     = secd(x * 30);
o.cscd_x     = cscd(x * 30);
o.cotd_x     = cotd(x * 30);
o.asind_u    = asind(u);
o.acosd_u    = acosd(u);
o.atand_x    = atand(x);
o.atan2d_xy  = atan2d(x, fliplr(x));
o.deg2rad    = deg2rad(x * 45);
o.rad2deg    = rad2deg(x);
o.sinpi_x    = sinpi(x);
o.cospi_x    = cospi(x);
o.sind_exact = sind([0 30 90 180 270 360 -90]);
o.cosd_exact = cosd([0 60 90 180 270 360 -90]);

% --- hyperbolic -------------------------------------------------------------
o.sinh_x     = sinh(x);
o.cosh_x     = cosh(x);
o.tanh_x     = tanh(x);
o.sech_x     = sech(x);
o.csch_x     = csch(x);
o.coth_x     = coth(x);
o.asinh_x    = asinh(x);
o.acosh_v    = acosh(v);
o.atanh_u    = atanh(u);
o.asech_u    = asech(abs(u) + 0.001);
o.acsch_x    = acsch(x);
o.acoth_v    = acoth(v + 0.5);

% --- exponents and logarithms ---------------------------------------------
o.exp_x      = exp(x);
o.expm1_x    = expm1(x / 1000);
o.log_w      = log(w);
o.log1p_w    = log1p(w / 1000);
o.log2_w     = log2(w);
[f, e]       = log2(x);
o.log2_fe    = [f; e];
o.log10_w    = log10(w);
o.pow2_x     = pow2(x);
o.pow2_fe    = pow2(f, e);
o.nextpow2   = nextpow2(w);
o.sqrt_w     = sqrt(w);
o.nthroot_x  = nthroot(x, 3);
o.nthroot_5  = nthroot(-32, 5);
o.realsqrt   = realsqrt(w);
o.reallog    = reallog(v);
o.realpow    = realpow(v, 1.5);

% --- complex numbers ------------------------------------------------------
o.abs_z      = abs(z);
o.angle_z    = angle(z);
o.conj_z     = conj(z);
o.real_z     = real(z);
o.imag_z     = imag(z);
o.complex_xy = complex(x, fliplr(x));
o.isreal_z   = [isreal(z), isreal(x), isreal(complex(x, 0))];
o.unwrap_ph  = unwrap(cumsum(abs(x) + 1));
o.cplxpair   = cplxpair([z, conj(z), 3, -1]);
o.sqrt_z     = sqrt(z);
o.log_z      = log(z);
o.exp_z      = exp(z);
o.pow_z      = z .^ 0.5;
o.pow_zz     = z .^ fliplr(z);
o.asin_z     = asin(z);
o.acos_z     = acos(z);
o.atan_z     = atan(z);
o.sinh_z     = sinh(z);
o.acosh_z    = acosh(z);
o.atanh_z    = atanh(z);
o.log10_z    = log10(z);
o.log2_z     = log2(z);
o.sin_z      = sin(z);
o.tan_z      = tan(z);
o.sign_z     = sign(z);
end
