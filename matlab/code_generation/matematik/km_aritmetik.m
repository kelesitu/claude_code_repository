function o = km_aritmetik(A, x, n) %#codegen
%KM_ARITMETIK  Code-generation test: Mathematics > Elementary Math >
%   Arithmetic Operations, Rounding, Discrete Math, Cartesian Coordinate
%   System Conversion, Constants and Test Matrices.
%   A : double matrix (variable size, at least 2x2)
%   x : double row vector (variable length, at least 3 elements)
%   n : positive integer-valued double scalar (2..12)
%   Every result goes into a field of the struct o.

% --- sums and products ---------------------------------------------------
o.sum_A      = sum(A);
o.sum_A2     = sum(A, 2);
o.sum_all    = sum(A(:));
o.sum_nan    = sum(x, 'omitnan');
o.cumsum_A   = cumsum(A);
o.cumsum_A2  = cumsum(A, 2);
o.cumsum_rev = cumsum(x, 'reverse');
o.prod_A     = prod(A);
o.prod_x     = prod(x);
o.cumprod_x  = cumprod(x);
o.diff_x     = diff(x);
o.diff_x2    = diff(x, 2);
o.diff_A     = diff(A);
o.diff_A12   = diff(A, 1, 2);
o.movsum_3   = movsum(x, 3);
o.movsum_10  = movsum(x, [1 0]);
o.dot_xx     = dot(x, x);
o.dot_AA     = dot(A, A);
o.cross_3    = cross([1 2 3], [x(1) x(2) x(3)]);

% --- rounding and remainders --------------------------------------------
o.ceil_x     = ceil(x);
o.floor_x    = floor(x);
o.fix_x      = fix(x);
o.round_x    = round(x);
o.round_x2   = round(x, 2);
o.round_neg  = round(x * 1000, -2);
o.mod_x3     = mod(x, 3);
o.mod_xn3    = mod(x, -3);
o.mod_x0     = mod(x, 0);
o.rem_x3     = rem(x, 3);
o.rem_xn3    = rem(x, -3);
o.mod_frac   = mod(x, 0.1);
o.rem_inf    = rem(x, Inf);

% --- discrete math ---------------------------------------------------------
o.factor_n   = factor(n * 6);
o.factorial  = factorial(0:n);
o.gcd_s      = gcd(12, 18);
o.gcd_v      = gcd([12 7 0 -8], [18 21 5 12]);
[g, u, v]    = gcd(240, 46);
o.gcd_uv     = [g u v];
o.lcm_v      = lcm([4 6 0 9], [6 8 5 12]);
o.isprime_v  = isprime(0:n + 10);
o.primes_n   = primes(n * 5);
o.nchoosek_s = nchoosek(n + 3, 2);
o.nchoosek_v = nchoosek(1:4, 2);
o.perms_3    = perms(1:3);
o.perms_v    = perms([2 7 5]);

% --- Cartesian coordinate conversion -------------------------------------
[th, r]      = cart2pol(x, fliplr(x));
o.cart2pol_t = th;
o.cart2pol_r = r;
[px, py]     = pol2cart(x, abs(x));
o.pol2cart_x = px;
o.pol2cart_y = py;
[az, el, rs] = cart2sph(x, fliplr(x), x .^ 2);
o.cart2sph   = [az; el; rs];
[sx, sy, sz] = sph2cart(x, x / 2, abs(x));
o.sph2cart   = [sx; sy; sz];

% --- constants and test matrices -----------------------------------------
o.consts     = [pi, eps, eps(1000), realmax, realmin, flintmax, Inf, -Inf];
o.magic_n    = magic(n);
o.magic_4    = magic(4);
o.hilb_n     = hilb(n);
o.invhilb_4  = invhilb(4);
o.pascal_n   = pascal(n);
o.rosser     = rosser();
o.wilk_n     = wilkinson(n);
o.vander_x   = vander(x(1:3));
o.hadamard_4 = hadamard(4);
o.toep_x     = toeplitz(x);
o.toep_cr    = toeplitz([1 2 3], [1 5 6 7]);
o.hankel_x   = hankel(x);
o.hankel_cr  = hankel([1 2 3], [3 8 9 10]);
o.compan_p   = compan([1 x(1:3)]);
end
