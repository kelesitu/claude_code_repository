function o = kg_islec(A, B, x, y) %#codegen
%KG_ISLEC  Code-generation test: Language Fundamentals > Operators and
%   Elementary Operations (arithmetic, relational, logical, set operations,
%   bitwise operations are in kg_veri).
%   A, B : double matrices of the same size (variable size, at least 2x2)
%   x, y : double row vectors (variable length, may repeat values)

% --- arithmetic ---------------------------------------------------------
o.plus_AB    = A + B;
o.minus_AB   = A - B;
o.times_AB   = A .* B;
o.rdiv_AB    = A ./ B;
o.ldiv_AB    = A .\ B;
o.pow_A2     = A .^ 2;
o.pow_AB     = abs(A) .^ B;
o.pow_2A     = 2 .^ A;
o.pow_neg    = complex(-8) .^ (1/3);        % complex result
o.uminus_A   = -A;
o.uplus_A    = +A;
o.scal_ops   = [A(1) + 1, A(1) * 3, A(1) / 4, 4 \ A(1), A(1) ^ 3];
o.mtimes_AB  = A * B';
o.mtimes_vv  = x * x';
o.mtimes_out = x' * y;
S            = A' * A;                       % square
o.mpow_S2    = S ^ 2;
o.mpow_S3    = S ^ 3;
o.mpow_S0    = S ^ 0;
o.mrdiv_s    = A / 2;
o.mldiv_s    = 2 \ A;
o.div_zero   = [1 / 0, -1 / 0, 0 / 0];
o.inf_ops    = [Inf - Inf, Inf * 0, Inf / Inf, -Inf + 1];
o.int_scal   = int16(7) * 3;

% --- expansion: bsxfun (implicit expansion is not supported by Coder in
%     older releases, so it is written with bsxfun here) ----------------
o.impl_rc    = bsxfun(@plus, [1 2 3], [10; 20]);
o.impl_mul   = bsxfun(@times, [1 2; 3 4], [10 100]);
o.bsx_minus  = bsxfun(@minus, A, A(1, :));
o.bsx_times  = bsxfun(@times, A, A(:, 1));
o.bsx_max    = bsxfun(@max, A, B(1, :));

% --- rounding / modular -------------------------------------------------
r            = [-2.5 -1.5 -0.5 0.5 1.5 2.5 -0.2 2.7];
o.round_r    = round(r);
o.fix_r      = fix(r);
o.floor_r    = floor(r);
o.ceil_r     = ceil(r);
o.mod_1      = mod([5 -5 5 -5 5.5 0], [3 3 -3 -3 2 3]);
o.rem_1      = rem([5 -5 5 -5 5.5 0], [3 3 -3 -3 2 3]);
o.mod_zero   = [mod(5, 0), rem(5, 0)];
o.mod_inf    = [mod(5, Inf), rem(5, Inf), mod(-5, Inf)];
o.mod_A      = mod(A, 2);
o.rem_A      = rem(A, 2);

% --- sums, products, differences ----------------------------------------
o.sum_A      = sum(A);
o.sum_A2     = sum(A, 2);
o.sum_x      = sum(x);
o.sum_e      = sum(zeros(1, 0));
o.prod_A     = prod(A);
o.prod_A2    = prod(A, 2);
o.cumsum_A   = cumsum(A);
o.cumsum_A2  = cumsum(A, 2);
o.cumprod_x  = cumprod(x);
o.diff_x     = diff(x);
o.diff_x2    = diff(x, 2);
o.diff_A     = diff(A);
o.diff_A2    = diff(A, 1, 2);

% --- relational ---------------------------------------------------------
o.eq_AB      = A == B;
o.ne_AB      = A ~= B;
o.lt_AB      = A < B;
o.le_AB      = A <= B;
o.gt_AB      = A > B;
o.ge_AB      = A >= B;
o.eq_scal    = x == 2;
o.nan_rel    = [NaN == NaN, NaN ~= NaN, NaN < 1, Inf > realmax];
o.fn_rel     = [eq(1, 1), ne(1, 2), lt(1, 2), le(2, 2), gt(3, 2), ge(1, 2)];

% --- logical ------------------------------------------------------------
o.and_AB     = (A > 0) & (B > 0);
o.or_AB      = (A > 0) | (B > 0);
o.not_A      = ~(A > 0);
o.xor_AB     = xor(A > 0, B > 0);
o.fn_log     = [and(true, false), or(true, false), not(false)];
o.any_A      = any(A > 1);
o.all_A      = all(A > 1, 2);
o.any_e      = any(zeros(1, 0));
o.all_e      = all(zeros(1, 0));
cnt          = 0;
if numel(x) > 1 && x(2) > 0               % short-circuit guards the index
    cnt = cnt + 1;
end
if isempty(y) || y(1) > 0
    cnt = cnt + 10;
end
o.shortcirc  = cnt;
o.log_num    = (A > 0) + (B > 0);
o.log_idx    = A((A > 0) & (B < 3));

% --- set operations -----------------------------------------------------
o.unique_x   = unique(x);
[u, ia, ic]  = unique(x);
o.unique_u   = u;
o.unique_ia  = ia;
o.unique_ic  = ic;
[us, ias]    = unique(x, 'stable');
o.unique_s   = us;
o.unique_sia = ias;
o.unique_rw  = unique([A; A(1, :)], 'rows');
o.union_xy   = union(x, y);
o.inter_xy   = intersect(x, y);
[iv, iix, iiy] = intersect(x, y);
o.inter_v    = iv;
o.inter_ix   = iix;
o.inter_iy   = iiy;
o.setdiff_xy = setdiff(x, y);
o.setxor_xy  = setxor(x, y);
[tf, loc]    = ismember(x, y);
o.ismem_tf   = tf;
o.ismem_loc  = loc;
o.union_st   = union(x, y, 'stable');
o.unique_nan = unique([3 NaN 1 NaN 3]);
end
