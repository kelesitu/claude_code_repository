function o = kg_veri(x, i32, u8, s) %#codegen
%KG_VERI  Code-generation test: Language Fundamentals > Data Types.
%   x   : double row vector (variable length, may hold NaN/Inf)
%   i32 : int32 row vector (variable length)
%   u8  : uint8 row vector (variable length)
%   s   : char row vector (variable length, ASCII)

% --- numeric conversions: rounding, saturation, NaN ---------------------
o.to_i8      = int8(x);
o.to_u8      = uint8(x);
o.to_i16     = int16(x);
o.to_u16     = uint16(x);
o.to_i32     = int32(x);
o.to_u32     = uint32(x);
o.to_i64     = int64(x);
o.to_u64     = uint64(x);
o.to_single  = single(x);
o.to_logical = logical(x(~isnan(x)));
o.half_i32   = int32([-2.5 -1.5 -0.5 0.5 1.5 2.5]);
o.half_u8    = uint8([0.5 1.5 254.5 255.5 -0.5]);
o.big_i64    = int64(9007199254740993);          % above flintmax: rounds in double first
o.cast_i16   = cast(x, 'int16');
o.cast_like  = cast(x, 'like', single(1));
o.i32_to_dbl = double(i32);
o.u8_to_i8   = int8(u8);
o.i32_to_u8  = uint8(i32);
o.dbl_of_s   = double(s);
o.char_of    = char([72 101 108 108 111]);

% --- integer arithmetic (saturating, round-to-nearest) ------------------
o.i32_plus   = i32 + 2.6;
o.i32_times  = i32 * 1.5;
o.i32_div    = i32 / int32(4);
o.i32_rdiv   = i32 ./ 4;
o.i32_neg    = -i32;
o.u8_sat_add = u8 + uint8(200);
o.u8_sat_sub = u8 - uint8(100);
o.u8_mul     = u8 .* uint8(3);
o.i8_minneg  = -int8(-128);
o.i8_abs     = abs(int8([-128 -5 5]));
o.i64_mul    = int64(3037000500) * int64(3037000500);
o.i64_add    = intmax('int64') - int64(5) + int64(10);
o.u64_sub    = uint64(5) - uint64(10);
o.i64_div    = int64(7) / int64(2);
o.idiv_fix   = idivide(int32([7 -7 7 -7]), int32([2 2 -2 -2]));
o.idiv_round = idivide(int32([7 -7 5 -5]), int32(2), 'round');
o.idiv_floor = idivide(int32([7 -7 7 -7]), int32([2 2 -2 -2]), 'floor');
o.idiv_ceil  = idivide(int32([7 -7 7 -7]), int32([2 2 -2 -2]), 'ceil');
o.int_mod    = mod(int16([-7 7 -7 7]), int16([3 3 -3 -3]));
o.int_rem    = rem(int16([-7 7 -7 7]), int16([3 3 -3 -3]));
o.int_sum    = sum(i32);
o.int_sum_n  = sum(i32, 'native');
o.u8_sum_n   = sum(u8, 'native');
o.int_prod   = prod(int16([300 300]));
o.int_max    = max(i32);
o.mixed_s    = single(1.1) + 2.2;
o.mixed_si   = int16(5) * 2.6;               % integer x scalar double (integer x single is an error)

% --- limits and special values -----------------------------------------
o.lim_i8     = [intmin('int8'), intmax('int8')];
o.lim_u16    = [intmin('uint16'), intmax('uint16')];
o.lim_i32    = [intmin('int32'), intmax('int32')];
o.lim_i64    = [intmin('int64'), intmax('int64')];
o.lim_u64    = intmax('uint64');
o.realmax_d  = realmax;
o.realmin_d  = realmin;
o.realmax_s  = realmax('single');
o.realmin_s  = realmin('single');
o.eps_d      = [eps, eps(1000), eps(0)];
o.eps_s      = eps('single');
o.flintmax_d = flintmax;
o.flintmax_s = flintmax('single');
o.inf_nan    = [Inf, -Inf, NaN];
o.isnan_x    = isnan(x);
o.isinf_x    = isinf(x);
o.isfinite_x = isfinite(x);

% --- class queries ------------------------------------------------------
o.cls_x      = class(x);
o.cls_i32    = class(i32);
o.cls_s      = class(s);
o.cls_log    = class(x > 0);
o.isa_flags  = [isa(x, 'double'), isa(x, 'numeric'), isa(x, 'float'), isa(i32, 'integer'), ...
                isa(u8, 'int8'), isa(s, 'char'), isa(single(1), 'float')];
o.is_flags   = [isinteger(i32), isinteger(x), isfloat(x), isfloat(i32), isnumeric(s), ...
                ischar(s), islogical(x > 0), isreal(x), isreal(complex(1, 0)), isnumeric(u8)];

% --- bitwise ------------------------------------------------------------
o.bitand_u8  = bitand(u8, uint8(15));
o.bitor_u8   = bitor(u8, uint8(128));
o.bitxor_u8  = bitxor(u8, uint8(255));
o.bitshl_u8  = bitshift(u8, 2);
o.bitshr_u8  = bitshift(u8, -3);
o.bitshl_i32 = bitshift(i32, 4);
o.bitcmp_u8  = bitcmp(u8);
o.bitget_u8  = bitget(u8, 1);
o.bitset_u8  = bitset(u8, 8);
o.bitclr_u8  = bitset(u8, 1, 0);
o.bitand_d   = bitand(12, 10);
o.bitshift_d = bitshift(5, 3);

% --- typecast / swapbytes -----------------------------------------------
o.tc_s2u32   = typecast(single([1 -2.5]), 'uint32');
o.tc_d2u8    = typecast(1.5, 'uint8');
o.tc_u8i16   = typecast(uint8([1 2 255 255]), 'int16');
o.tc_i32u16  = typecast(int32(-2), 'uint16');
o.swap_u16   = swapbytes(uint16([1 256 4660]));
o.swap_i32   = swapbytes(int32(1));

% --- characters ---------------------------------------------------------
o.s_upper    = upper(s);
o.s_lower    = lower(s);
o.s_trim     = strtrim(s);
o.s_deblank  = deblank(s);
o.s_rep      = strrep(s, 'a', 'XY');
o.s_find     = strfind(s, 'a');
o.s_cmp      = [strcmp(s, s), strcmp(s, 'abc'), strcmpi('ABC', 'abc'), ...
                strncmp(s, 'ab', 2), strncmpi('ABx', 'abY', 2)];
o.s_blanks   = ['[' blanks(3) ']'];
o.s_concat   = [s, '-', 'son'];
o.s_flip     = fliplr(s);
o.s_plus     = s + 1;                  % char arithmetic gives double
o.s_isspace  = isspace(s);
o.s_letter   = isletter(s);
o.s_digit    = s >= '0' & s <= '9';
o.s_idx      = s(end:-1:1);
o.s_cmp_ch   = s == 'a';

% --- logical ------------------------------------------------------------
o.log_true   = true;
o.log_xor    = xor(x > 0, x < 2);
o.log_not    = ~(x > 0);
o.log_sum    = sum(x > 0);
o.log_dbl    = double(x > 0) * 2;

% --- complex ------------------------------------------------------------
z            = complex(x(isfinite(x)), 1);
o.cx_re      = real(z);
o.cx_im      = imag(z);
o.cx_conj    = conj(z);
o.cx_abs     = abs(z);
o.cx_angle   = angle(z);
o.cx_mul     = z .* z;
o.cx_div     = z ./ (1 + 2i);
o.cx_ctr     = z';
o.cx_isreal  = [isreal(z), isreal(real(z))];
o.cx_cmp     = complex(2, 0) == 2;
o.cx_sqrtm1  = sqrt(complex(-4));

% --- structures ---------------------------------------------------------
st.a         = 1;
st.b         = 'iki';
st.c.d       = [1 2 3];
st.c.e       = int8(-4);
st.c.d(2)    = 20;
o.st_a       = st.a;
o.st_b       = st.b;
o.st_cd      = st.c.d;
o.st_ce      = st.c.e;
o.st_isf     = [isfield(st, 'a'), isfield(st, 'z'), isstruct(st), isstruct(x)];
sa           = repmat(struct('k', 0, 'v', [0 0]), 1, 3);
for k = 1:3
    sa(k).k  = k * 10;
    sa(k).v  = [k, -k];
end
ks           = zeros(1, 3);
for k = 1:3
    ks(k)    = sa(k).k;                 % [sa.k] is not supported by Coder
end
o.st_arr_k   = ks;
o.st_arr_v2  = sa(2).v;
o.st_numel   = numel(sa);

% --- cell arrays (constant indexing) ------------------------------------
c            = {1.5, 'abc', int16([1 2 3]), [true false]};
o.cell_1     = c{1};
o.cell_2     = c{2};
o.cell_3     = c{3};
o.cell_4     = c{4};
o.cell_n     = numel(c);
o.cell_is    = [iscell(c), iscell(x)];
cc           = {0, 0, 0};                % cell(1,3) + loop fill fails in Coder
for k = 1:3
    cc{k}    = k * x(1);
end
o.cell_loop  = [cc{1}, cc{2}, cc{3}];

% --- function handles ---------------------------------------------------
f            = @(t) t .^ 2 + 1;
g            = @plus;
o.fh_anon    = f(x(isfinite(x)));
o.fh_named   = g(3, 4);
hmax         = @max;                     % feval(@max, ...) is treated as extrinsic
o.fh_feval   = hmax([3 9 2]);
o.fh_nested  = applyTwice(f, 2);
end

function y = applyTwice(h, t)
y = h(h(t));
end
