/*
 * mrt_num.c - the single and integer classes.
 *
 * Builtins of the other files work on double/logical/char. A call with a
 * single or integer input comes here first (mrt_call, mrt_feval and the
 * generated code's builtin calls, see mrt__num_call), where the function is
 * looked up in a table saying how it treats these classes:
 *
 *   SHAPE  class-independent (reshape, size, ...): called as it is;
 *   INDEP  the result does not take the input class (isnan, find, ==, ...):
 *          called on the inputs converted to double;
 *   KEEP   the result takes the class of the inputs (sort, max, diff, ...):
 *          called on double inputs, the marked outputs converted back;
 *   FLOAT  floating-point functions (sqrt, sin, ...): single like KEEP,
 *          integers are an error as in MATLAB;
 *   OWN    implemented here (arithmetic, integer division, bit functions,
 *          conversions, typecast, ...).
 *
 * MATLAB's rules (R2019b, kg_veri reference cases):
 *   - integer results round half away from zero and saturate; NaN -> 0;
 *   - an integer combines with the same integer class, double, logical and
 *     char (result: the integer class); two integer classes or an integer
 *     and a single are an error;
 *   - single with double, logical or char gives single (computed in double
 *     and rounded: single(1.1) + 2.2 is single(3.3), not the sum of two
 *     singles);
 *   - sum/prod of integers give double unless 'native';
 *   - 64-bit integer arithmetic is exact (no detour through double).
 */
#include "mrt_internal.h"

#include <float.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* ---- helpers --------------------------------------------------------------- */
static int has_xnum(int nin, mrt_val *const *in)
{
    int k;
    for (k = 0; k < nin; k++) {
        if (MRT_IS_XNUM(in[k]->cls)) {
            return 1;
        }
    }
    return 0;
}

static int text_of(const mrt_val *v, char *buf, size_t size)
{
    mrt_int k;
    if (v->cls != MRT_CHAR || (v->n > 0 && v->dim[0] != 1) || (size_t)v->n >= size) {
        return 0;
    }
    for (k = 0; k < v->n; k++) {
        mrt_char ch = mrt_ch(v)[k];
        buf[k] = (char)(ch < 128 ? ch : '?');
    }
    buf[v->n] = '\0';
    return 1;
}

/* numeric class named by a char row: -1 if none */
static int numcls_of(const mrt_val *v)
{
    char name[16];
    int k;
    if (!text_of(v, name, sizeof name)) {
        return -1;
    }
    if (strcmp(name, "double") == 0) {
        return MRT_DOUBLE;
    }
    for (k = MRT_SINGLE; k <= MRT_UINT64; k++) {
        if (strcmp(name, mrt__cls_name((mrt_cls)k)) == 0) {
            return k;
        }
    }
    return -1;
}

static int mixed_error(mrt_ctx *c)
{
    return mrt_error(c, "MATLAB:mixedClasses",
                     "Integers can only be combined with integers of the same class, or scalar doubles.");
}

/* class of an arithmetic result: an integer class if any (two different
   ones, or one with a single: error), else single if any, else double */
static int arith_cls(mrt_ctx *c, int nin, mrt_val *const *in, mrt_cls *cls)
{
    int k, have_int = 0, have_single = 0;
    mrt_cls ic = MRT_DOUBLE;
    for (k = 0; k < nin; k++) {
        mrt_cls x = in[k]->cls;
        if (MRT_IS_INT(x)) {
            if (have_int && x != ic) {
                return mixed_error(c);
            }
            ic = x;
            have_int = 1;
        } else if (x == MRT_SINGLE) {
            have_single = 1;
        } else if (x != MRT_DOUBLE && x != MRT_LOGICAL && x != MRT_CHAR) {
            return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined operator for input arguments of type '%s'.",
                             mrt_class_name(in[k]));
        }
    }
    if (have_int && have_single) {
        return mixed_error(c);
    }
    *cls = have_int ? ic : have_single ? MRT_SINGLE : MRT_DOUBLE;
    return 0;
}

/* copies of the inputs with single/integer values converted to double */
static int to_double(mrt_ctx *c, int nin, mrt_val *const *in, mrt_val **d)
{
    int k;
    for (k = 0; k < nin; k++) {
        d[k] = NULL;
    }
    for (k = 0; k < nin; k++) {
        if (MRT_IS_XNUM(in[k]->cls)) {
            if (mrt__convert(c, in[k], MRT_DOUBLE, in[k]->cplx, &d[k])) {
                return MRT_ERR;
            }
        } else {
            d[k] = mrt_ref(in[k]);
        }
    }
    return 0;
}

static void free_all(int n, mrt_val **v)
{
    int k;
    for (k = 0; k < n; k++) {
        mrt_free(v[k]);
        v[k] = NULL;
    }
}

/* *v (double) converted to cls in place */
static int recast(mrt_ctx *c, mrt_val **v, mrt_cls cls)
{
    mrt_val *y;
    if (!*v || (*v)->cls != MRT_DOUBLE || cls == MRT_DOUBLE) {
        return 0;
    }
    if (MRT_IS_INT(cls) && (*v)->cplx) {
        return mrt_error(c, "mrt:complexInteger", "Complex integer values are not supported.");
    }
    if (mrt__convert(c, *v, cls, (*v)->cplx, &y)) {
        return MRT_ERR;
    }
    mrt_free(*v);
    *v = y;
    return 0;
}

/* fn on double copies of the inputs; outputs whose bit is set in keep are
   converted to cls */
static int via_double(mrt_ctx *c, mrt_fn fn, unsigned keep, mrt_cls cls, int nout, mrt_val **out, int nin,
                      mrt_val *const *in)
{
    mrt_val *d[32] = { NULL };
    int k, rc, no = nout > 0 ? nout : 1;
    if (nin > 32) {
        return mrt_error(c, "mrt:tooManyInputs", "Too many inputs.");
    }
    if (to_double(c, nin, in, d)) {
        free_all(nin, d);
        return MRT_ERR;
    }
    rc = fn(c, nout, out, nin, d);
    free_all(nin, d);
    if (rc) {
        return rc;
    }
    for (k = 0; k < no && k < 32; k++) {
        if ((keep >> k) & 1u) {
            if (recast(c, &out[k], cls)) {
                return MRT_ERR;
            }
        }
    }
    return 0;
}

static mrt_val *new_cls(mrt_ctx *c, mrt_cls cls, int nd, const mrt_int *d)
{
    return mrt_new(c, cls, 0, nd, d);
}

/* ---- exact 64-bit integer arithmetic (saturating) ------------------------------ */
static int64_t i64_add(int64_t a, int64_t b)
{
    if (b > 0 && a > INT64_MAX - b) {
        return INT64_MAX;
    }
    if (b < 0 && a < INT64_MIN - b) {
        return INT64_MIN;
    }
    return a + b;
}

static int64_t i64_sub(int64_t a, int64_t b)
{
    if (b < 0 && a > INT64_MAX + b) {
        return INT64_MAX;
    }
    if (b > 0 && a < INT64_MIN + b) {
        return INT64_MIN;
    }
    return a - b;
}

static uint64_t u64_abs(int64_t a)
{
    return a < 0 ? (uint64_t)0 - (uint64_t)a : (uint64_t)a;
}

static int64_t i64_mul(int64_t a, int64_t b)
{
    uint64_t ua = u64_abs(a), ub = u64_abs(b);
    int neg = (a < 0) != (b < 0);
    if (ua == 0 || ub == 0) {
        return 0;
    }
    if (ua > UINT64_MAX / ub) {
        return neg ? INT64_MIN : INT64_MAX;
    }
    {
        uint64_t p = ua * ub;
        if (neg) {
            return p >= (uint64_t)INT64_MAX + 1u ? INT64_MIN : -(int64_t)p;
        }
        return p > (uint64_t)INT64_MAX ? INT64_MAX : (int64_t)p;
    }
}

/* quotient rounded half away from zero; /0 saturates by the sign of a */
static int64_t i64_div(int64_t a, int64_t b)
{
    uint64_t ua, ub, q, r;
    int neg;
    if (b == 0) {
        return a > 0 ? INT64_MAX : a < 0 ? INT64_MIN : 0;
    }
    ua = u64_abs(a);
    ub = u64_abs(b);
    neg = (a < 0) != (b < 0);
    q = ua / ub;
    r = ua % ub;
    if (r >= ub - r) {
        q++;
    }
    if (neg) {
        return q >= (uint64_t)INT64_MAX + 1u ? INT64_MIN : -(int64_t)q;
    }
    return q > (uint64_t)INT64_MAX ? INT64_MAX : (int64_t)q;
}

static uint64_t u64_add(uint64_t a, uint64_t b)
{
    return a > UINT64_MAX - b ? UINT64_MAX : a + b;
}

static uint64_t u64_sub(uint64_t a, uint64_t b)
{
    return a < b ? 0 : a - b;
}

static uint64_t u64_mul(uint64_t a, uint64_t b)
{
    if (a == 0 || b == 0) {
        return 0;
    }
    return a > UINT64_MAX / b ? UINT64_MAX : a * b;
}

static uint64_t u64_div(uint64_t a, uint64_t b)
{
    uint64_t q, r;
    if (b == 0) {
        return a ? UINT64_MAX : 0;
    }
    q = a / b;
    r = a % b;
    if (r >= b - r) {
        q++;
    }
    return q;
}

/* ---- element-wise arithmetic ---------------------------------------------------- */
enum { OP_PLUS, OP_MINUS, OP_TIMES, OP_RDIV, OP_LDIV, OP_POWER };

/* is element k of v an integer value inside the int64 range (doubles) */
static int int_valued(const mrt_val *v, mrt_int k)
{
    double x;
    if (MRT_IS_INT(v->cls)) {
        return 1;
    }
    x = mrt__getd(v, k);
    return x == floor(x) && fabs(x) < 9223372036854775808.0;
}

static double arith_d(int op, double a, double b)
{
    switch (op) {
    case OP_PLUS: return a + b;
    case OP_MINUS: return a - b;
    case OP_TIMES: return a * b;
    case OP_RDIV: return a / b;
    case OP_LDIV: return b / a;
    default:
        if (isnan(a) || isnan(b)) {
            return NAN;              /* MATLAB: NaN^0 is NaN */
        }
        if (isinf(b) && fabs(a) == 1.0) {
            return 1.0;              /* MATLAB: (+-1)^(+-Inf) is 1 (fdlibm: NaN) */
        }
        return mrt_fd_pow(a, b);
    }
}

/* 64-bit integer result of a op b, exact when both are integer values */
static void arith_64(int op, mrt_val *y, mrt_int t, const mrt_val *a, mrt_int ia, const mrt_val *b, mrt_int ib)
{
    if (op == OP_POWER || !int_valued(a, ia) || !int_valued(b, ib)) {
        mrt__set_i(y, t, arith_d(op, mrt__getd(a, ia), mrt__getd(b, ib)));
        return;
    }
    if (op == OP_LDIV) {
        const mrt_val *tv = a;
        mrt_int ti = ia;
        a = b;
        ia = ib;
        b = tv;
        ib = ti;
        op = OP_RDIV;
    }
    if (y->cls == MRT_INT64) {
        int64_t x = mrt__get_i64(a, ia), z = mrt__get_i64(b, ib), r;
        switch (op) {
        case OP_PLUS: r = i64_add(x, z); break;
        case OP_MINUS: r = i64_sub(x, z); break;
        case OP_TIMES: r = i64_mul(x, z); break;
        default: r = i64_div(x, z); break;
        }
        ((int64_t *)y->data)[t] = r;
    } else {
        /* uint64: a double operand may be negative */
        double da = MRT_IS_INT(a->cls) ? 0.0 : mrt__getd(a, ia);
        double db = MRT_IS_INT(b->cls) ? 0.0 : mrt__getd(b, ib);
        uint64_t x = mrt__get_u64(a, ia), z = mrt__get_u64(b, ib), r;
        if (da < 0 || db < 0) {
            uint64_t ax = da < 0 ? u64_abs((int64_t)da) : x, az = db < 0 ? u64_abs((int64_t)db) : z;
            int nx = da < 0, nz = db < 0;
            switch (op) {
            case OP_PLUS:   /* one of them negative */
                r = nx ? u64_sub(az, ax) : u64_sub(ax, az);
                break;
            case OP_MINUS:
                r = nx ? 0 : u64_add(ax, az);
                break;
            case OP_TIMES:
                r = 0;
                break;
            default:        /* negative quotient rounds to 0 at best */
                r = (nx && nz) ? u64_div(ax, az) : 0;
                break;
            }
        } else {
            switch (op) {
            case OP_PLUS: r = u64_add(x, z); break;
            case OP_MINUS: r = u64_sub(x, z); break;
            case OP_TIMES: r = u64_mul(x, z); break;
            default: r = u64_div(x, z); break;
            }
        }
        ((uint64_t *)y->data)[t] = r;
    }
}

static int arith(mrt_ctx *c, int op, mrt_val **out, const mrt_val *a, const mrt_val *b)
{
    mrt_cls cls;
    mrt_val *ab[2];
    mrt_val *y;
    mrt__iter it;
    int nd;
    mrt_int d[MRT_MAXND], t;
    ab[0] = (mrt_val *)a;
    ab[1] = (mrt_val *)b;
    if (arith_cls(c, 2, ab, &cls)) {
        return MRT_ERR;
    }
    if (MRT_IS_INT(cls) && ((a->cls == MRT_DOUBLE && a->n != 1) || (b->cls == MRT_DOUBLE && b->n != 1))) {
        return mixed_error(c);   /* MATLAB: a double combined with integers must be a scalar */
    }
    if (cls == MRT_SINGLE || a->cplx || b->cplx) {
        /* computed in double, rounded to single */
        static const char *const names[] = { "plus", "minus", "times", "rdivide", "ldivide", "power" };
        mrt_fn fn = mrt_lookup(names[op]);
        if (MRT_IS_INT(cls)) {
            return mrt_error(c, "mrt:complexInteger", "Complex integer values are not supported.");
        }
        return via_double(c, fn, 1u, cls, 1, out, 2, ab);
    }
    if (mrt__expand_dims(c, a, b, &nd, d)) {
        return MRT_ERR;
    }
    y = new_cls(c, cls, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, a, b);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        if (cls == MRT_INT64 || cls == MRT_UINT64) {
            arith_64(op, y, t, a, it.ia, b, it.ib);
        } else {
            mrt__set_i(y, t, arith_d(op, mrt__getd(a, it.ia), mrt__getd(b, it.ib)));
        }
    }
    return mrt__ret(out, y);
}

static int is_scalar(const mrt_val *v)
{
    return v->n == 1;
}

/* a*b, a/b, a\b with an integer or single operand */
static int matrix_op(mrt_ctx *c, const char *name, int op, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls;
    const mrt_val *a = in[0], *b = in[1];
    if (arith_cls(c, 2, in, &cls)) {
        return MRT_ERR;
    }
    if (cls == MRT_SINGLE) {
        return via_double(c, mrt_lookup(name), 1u, MRT_SINGLE, nout, out, nin, in);
    }
    if (op == OP_TIMES ? (is_scalar(a) || is_scalar(b)) : op == OP_RDIV ? is_scalar(b) : is_scalar(a)) {
        return arith(c, op, out, a, b);
    }
    if (op == OP_TIMES) {
        /* MATLAB's message (R2019b); the identifier is not known */
        return mrt_error(c, "MATLAB:mixedClasses", "MTIMES (*) is not fully supported for integer classes. "
                         "At least one argument must be scalar.");
    }
    return mrt_error(c, "MATLAB:mixedClasses",
                     "Integers can only be combined with integers of the same class, or scalar doubles.");
}

/* ---- unary functions ------------------------------------------------------------- */
static int unary_int(mrt_ctx *c, const char *name, mrt_val **out, const mrt_val *x)
{
    mrt_val *y = mrt__like(c, x, x->cls, 0);
    mrt_int k;
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < x->n; k++) {
        if (x->cls == MRT_INT64) {
            int64_t v = ((const int64_t *)x->data)[k], r;
            if (strcmp(name, "uminus") == 0) {
                r = v == INT64_MIN ? INT64_MAX : -v;
            } else if (strcmp(name, "abs") == 0) {
                r = v == INT64_MIN ? INT64_MAX : v < 0 ? -v : v;
            } else if (strcmp(name, "sign") == 0) {
                r = (v > 0) - (v < 0);
            } else {
                r = v;
            }
            ((int64_t *)y->data)[k] = r;
        } else if (x->cls == MRT_UINT64) {
            uint64_t v = ((const uint64_t *)x->data)[k], r;
            if (strcmp(name, "uminus") == 0) {
                r = 0;
            } else if (strcmp(name, "sign") == 0) {
                r = v != 0;
            } else {
                r = v;
            }
            ((uint64_t *)y->data)[k] = r;
        } else {
            double v = mrt__getd(x, k), r;
            if (strcmp(name, "uminus") == 0) {
                r = -v;
            } else if (strcmp(name, "abs") == 0) {
                r = fabs(v);
            } else if (strcmp(name, "sign") == 0) {
                r = (v > 0) - (v < 0);
            } else {
                r = v;
            }
            mrt__set_i(y, k, r);
        }
    }
    return mrt__ret(out, y);
}

/* ---- integer division family ------------------------------------------------------ */
enum { DIV_FIX, DIV_ROUND, DIV_FLOOR, DIV_CEIL, DIV_MOD, DIV_REM };

static int64_t idiv64(int64_t a, int64_t b, int mode)
{
    int64_t q, r;
    if (mode == DIV_MOD || mode == DIV_REM) {
        if (b == 0) {
            return mode == DIV_MOD ? a : 0;   /* rem(x, 0): NaN, 0 in an integer class */
        }
        if (b == -1) {
            return 0;
        }
        r = a % b;
        if (mode == DIV_MOD && r != 0 && ((r < 0) != (b < 0))) {
            r += b;
        }
        return r;
    }
    if (b == 0) {
        return a > 0 ? INT64_MAX : a < 0 ? INT64_MIN : 0;
    }
    if (a == INT64_MIN && b == -1) {
        return INT64_MAX;
    }
    if (mode == DIV_ROUND) {
        return i64_div(a, b);
    }
    q = a / b;
    r = a % b;
    if (r != 0) {
        int neg = (r < 0) != (b < 0);
        if (mode == DIV_FLOOR && neg) {
            q--;
        } else if (mode == DIV_CEIL && !neg) {
            q++;
        }
    }
    return q;
}

static uint64_t udiv64(uint64_t a, uint64_t b, int mode)
{
    if (mode == DIV_MOD || mode == DIV_REM) {
        /* MATLAB: mod(x, 0) is x, rem(x, 0) is NaN (0 in an integer class) */
        return b == 0 ? (mode == DIV_MOD ? a : 0) : a % b;
    }
    if (b == 0) {
        return a ? UINT64_MAX : 0;
    }
    if (mode == DIV_ROUND) {
        return u64_div(a, b);
    }
    if (mode == DIV_CEIL && a % b) {
        return a / b + 1;
    }
    return a / b;
}

static int int_divide(mrt_ctx *c, int mode, mrt_val **out, const mrt_val *a, const mrt_val *b)
{
    mrt_cls cls;
    mrt_val *ab[2], *ca = NULL, *cb = NULL, *y = NULL;
    mrt__iter it;
    int nd, rc = MRT_ERR;
    mrt_int d[MRT_MAXND], t;
    ab[0] = (mrt_val *)a;
    ab[1] = (mrt_val *)b;
    if (arith_cls(c, 2, ab, &cls)) {
        return MRT_ERR;
    }
    if (!MRT_IS_INT(cls)) {
        if (mode == DIV_MOD || mode == DIV_REM) {
            return via_double(c, mrt_lookup(mode == DIV_MOD ? "mod" : "rem"), 1u, cls, 1, out, 2, ab);
        }
        return mrt_error(c, "MATLAB:idivide:mustBeInteger", "At least one input argument must belong to an integer class.");
    }
    if (mode == DIV_MOD || mode == DIV_REM) {
        /* mod/rem with a non-integer double operand: in double */
        mrt_int k;
        for (k = 0; k < a->n; k++) {
            if (!int_valued(a, k)) {
                return via_double(c, mrt_lookup(mode == DIV_MOD ? "mod" : "rem"), 1u, cls, 1, out, 2, ab);
            }
        }
        for (k = 0; k < b->n; k++) {
            if (!int_valued(b, k)) {
                return via_double(c, mrt_lookup(mode == DIV_MOD ? "mod" : "rem"), 1u, cls, 1, out, 2, ab);
            }
        }
    }
    /* both operands in the integer class (a double operand converted) */
    if (mrt__convert(c, a, cls, 0, &ca) || mrt__convert(c, b, cls, 0, &cb)) {
        goto done;
    }
    if (mrt__expand_dims(c, ca, cb, &nd, d)) {
        goto done;
    }
    y = new_cls(c, cls, nd, d);
    if (!y) {
        goto done;
    }
    mrt__iter_init(&it, nd, d, ca, cb);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        if (cls == MRT_UINT64 || cls == MRT_UINT32 || cls == MRT_UINT16 || cls == MRT_UINT8) {
            uint64_t r = udiv64(mrt__get_u64(ca, it.ia), mrt__get_u64(cb, it.ib), mode);
            if (cls == MRT_UINT64) {
                ((uint64_t *)y->data)[t] = r;
            } else {
                mrt__set_i(y, t, (double)r);
            }
        } else {
            int64_t r = idiv64(mrt__get_i64(ca, it.ia), mrt__get_i64(cb, it.ib), mode);
            if (cls == MRT_INT64) {
                ((int64_t *)y->data)[t] = r;
            } else {
                mrt__set_i(y, t, (double)r);
            }
        }
    }
    rc = 0;
done:
    mrt_free(ca);
    mrt_free(cb);
    if (rc) {
        mrt_free(y);
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

int mrt_bi_idivide(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int mode = DIV_FIX;
    MRT_ARGS(2, 3, 1);
    if (nin == 3) {
        char opt[16];
        if (!text_of(in[2], opt, sizeof opt)) {
            opt[0] = '\0';
        }
        if (strcmp(opt, "fix") == 0) {
            mode = DIV_FIX;
        } else if (strcmp(opt, "round") == 0) {
            mode = DIV_ROUND;
        } else if (strcmp(opt, "floor") == 0) {
            mode = DIV_FLOOR;
        } else if (strcmp(opt, "ceil") == 0) {
            mode = DIV_CEIL;
        } else {
            return mrt_error(c, "MATLAB:idivide:InvalidRoundingOption",
                             "Invalid rounding option. Use 'fix', 'round', 'floor', or 'ceil'.");
        }
    }
    if (!MRT_IS_INT(in[0]->cls) && !MRT_IS_INT(in[1]->cls)) {
        return mrt_error(c, "MATLAB:idivide:mustBeInteger", "At least one input argument must belong to an integer class.");
    }
    return int_divide(c, mode, out, in[0], in[1]);
}

/* ---- sum / prod / cumsum / cumprod --------------------------------------------- */
/* option words: 'native' (result in the input class), 'double', 'default';
   the double implementation gets the rest */
static int accumulate(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin,
                      mrt_val *const *in)
{
    mrt_val *rest[8];
    int k, nr = 0, native = 0, dbl = 0;
    mrt_cls cls = in[0]->cls, res;
    if (nin > 8) {
        return mrt_error(c, "MATLAB:TooManyInputs", "Too many input arguments.");
    }
    for (k = 0; k < nin; k++) {
        if (k > 0 && mrt__streq(in[k], "native")) {
            native = 1;
        } else if (k > 0 && mrt__streq(in[k], "double")) {
            dbl = 1;
        } else if (k > 0 && mrt__streq(in[k], "default")) {
            ;
        } else {
            rest[nr++] = in[k];
        }
    }
    if (native || (!dbl && strncmp(name, "cum", 3) == 0)) {
        /* cumsum and cumprod keep an integer class (MATLAB) */
        res = MRT_IS_XNUM(cls) ? cls : (cls == MRT_LOGICAL ? MRT_LOGICAL : MRT_DOUBLE);
    } else if (dbl) {
        res = MRT_DOUBLE;
    } else {
        res = cls == MRT_SINGLE ? MRT_SINGLE : MRT_DOUBLE;
    }
    if (!MRT_IS_XNUM(cls) && !native) {
        return fn(c, nout, out, nr, rest);
    }
    if (res == MRT_LOGICAL) {
        return mrt_error(c, "MATLAB:sum:nativeLogical", "'native' is not supported for logical inputs.");
    }
    return via_double(c, fn, 1u, res, nout, out, nr, rest);
}

/* ---- bit functions ------------------------------------------------------------------ */
static int bits_of(mrt_cls cls)
{
    switch (cls) {
    case MRT_INT8: case MRT_UINT8: return 8;
    case MRT_INT16: case MRT_UINT16: return 16;
    case MRT_INT32: case MRT_UINT32: return 32;
    case MRT_INT64: case MRT_UINT64: return 64;
    default: return 53;
    }
}

static int is_signed(mrt_cls cls)
{
    return cls == MRT_INT8 || cls == MRT_INT16 || cls == MRT_INT32 || cls == MRT_INT64;
}

/* element k as its bit pattern in the class width (doubles: non-negative
   integers below flintmax) */
static uint64_t pattern(const mrt_val *v, mrt_int k)
{
    if (v->cls == MRT_UINT64) {
        return ((const uint64_t *)v->data)[k];
    }
    if (v->cls == MRT_INT64) {
        return (uint64_t)((const int64_t *)v->data)[k];
    }
    if (is_signed(v->cls)) {
        int nb = bits_of(v->cls);
        int64_t x = (int64_t)mrt__getd(v, k);
        return (uint64_t)x & (((uint64_t)1 << nb) - 1u);
    }
    return (uint64_t)mrt__getd(v, k);
}

/* store a bit pattern of width nb into element k */
static void put_pattern(mrt_val *y, mrt_int k, uint64_t p)
{
    int nb = bits_of(y->cls);
    if (y->cls == MRT_DOUBLE) {
        mrt_re(y)[k] = (double)(p & (((uint64_t)1 << 53) - 1u));
        return;
    }
    if (nb < 64) {
        p &= ((uint64_t)1 << nb) - 1u;
    }
    switch (y->cls) {
    case MRT_INT8: ((int8_t *)y->data)[k] = (int8_t)(uint8_t)p; break;
    case MRT_UINT8: ((uint8_t *)y->data)[k] = (uint8_t)p; break;
    case MRT_INT16: ((int16_t *)y->data)[k] = (int16_t)(uint16_t)p; break;
    case MRT_UINT16: ((uint16_t *)y->data)[k] = (uint16_t)p; break;
    case MRT_INT32: ((int32_t *)y->data)[k] = (int32_t)(uint32_t)p; break;
    case MRT_UINT32: ((uint32_t *)y->data)[k] = (uint32_t)p; break;
    case MRT_INT64: ((int64_t *)y->data)[k] = (int64_t)p; break;
    default: ((uint64_t *)y->data)[k] = p; break;
    }
}

/* class of a bit function on a and b: the integer class, or double */
static int bit_cls(mrt_ctx *c, const char *name, const mrt_val *a, const mrt_val *b, mrt_cls *cls)
{
    const mrt_val *v[2];
    int k;
    v[0] = a;
    v[1] = b;
    *cls = MRT_DOUBLE;
    for (k = 0; k < 2; k++) {
        if (!v[k]) {
            continue;
        }
        if (MRT_IS_INT(v[k]->cls)) {
            if (*cls != MRT_DOUBLE && *cls != v[k]->cls) {
                return mrt_error(c, "MATLAB:bitfun:mixedClasses",
                                 "Inputs must have the same size and class unless one is a double scalar.");
            }
            *cls = v[k]->cls;
        } else if (v[k]->cls != MRT_DOUBLE && v[k]->cls != MRT_LOGICAL && v[k]->cls != MRT_CHAR) {
            return mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function '%s' for input arguments of type '%s'.",
                             name, mrt_class_name(v[k]));
        }
        if (v[k]->cplx) {
            return mrt_error(c, "MATLAB:bitfun:complexInput", "Inputs must be real.");
        }
    }
    if (*cls == MRT_DOUBLE) {
        for (k = 0; k < 2; k++) {
            mrt_int j;
            for (j = 0; v[k] && j < v[k]->n; j++) {
                double x = mrt__getd(v[k], j);
                if (!(x >= 0) || x != floor(x) || x > 9007199254740991.0) {
                    return mrt_error(c, "MATLAB:bitfun:outOfRange",
                                     "Double inputs must have integer values in the range of ASSUMEDTYPE.");
                }
            }
        }
    }
    return 0;
}

static int bit2(mrt_ctx *c, const char *name, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls;
    mrt_val *y;
    mrt__iter it;
    int nd;
    mrt_int d[MRT_MAXND], t;
    MRT_ARGS(2, 3, 1);
    if (bit_cls(c, name, in[0], in[1], &cls) || mrt__expand_dims(c, in[0], in[1], &nd, d)) {
        return MRT_ERR;
    }
    y = new_cls(c, cls, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, in[0], in[1]);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        uint64_t a = pattern(MRT_IS_INT(in[0]->cls) || cls == MRT_DOUBLE ? in[0] : in[0], it.ia);
        uint64_t b;
        uint64_t r;
        /* a double operand of an integer-class call counts as that class */
        if (cls != MRT_DOUBLE && !MRT_IS_INT(in[0]->cls)) {
            a = (uint64_t)(int64_t)mrt__getd(in[0], it.ia);
        }
        b = (cls != MRT_DOUBLE && !MRT_IS_INT(in[1]->cls)) ? (uint64_t)(int64_t)mrt__getd(in[1], it.ib)
                                                          : pattern(in[1], it.ib);
        if (strcmp(name, "bitand") == 0) {
            r = a & b;
        } else if (strcmp(name, "bitor") == 0) {
            r = a | b;
        } else {
            r = a ^ b;
        }
        put_pattern(y, t, r);
    }
    return mrt__ret(out, y);
}

int mrt_bi_bitand(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return bit2(c, "bitand", nout, out, nin, in);
}

int mrt_bi_bitor(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return bit2(c, "bitor", nout, out, nin, in);
}

int mrt_bi_bitxor(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return bit2(c, "bitxor", nout, out, nin, in);
}

int mrt_bi_bitshift(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls;
    mrt_val *y;
    mrt__iter it;
    int nd, nb;
    mrt_int d[MRT_MAXND], t;
    MRT_ARGS(2, 3, 1);
    if (bit_cls(c, "bitshift", in[0], NULL, &cls) || mrt__expand_dims(c, in[0], in[1], &nd, d)) {
        return MRT_ERR;
    }
    nb = bits_of(cls);
    y = new_cls(c, cls, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, in[0], in[1]);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        uint64_t p = pattern(in[0], it.ia);
        double s = mrt__getd(in[1], it.ib);
        if (s >= nb || s <= -nb) {
            p = 0;
        } else if (s > 0) {
            p <<= (int)s;
        } else if (s < 0) {
            if (is_signed(cls) && nb < 64 && (p >> (nb - 1)) & 1u) {
                /* arithmetic shift of a negative value */
                p |= ~(((uint64_t)1 << nb) - 1u);
                p = (uint64_t)((int64_t)p >> (int)(-s));
            } else if (is_signed(cls) && nb == 64) {
                p = (uint64_t)((int64_t)p >> (int)(-s));
            } else {
                p >>= (int)(-s);
            }
        }
        put_pattern(y, t, p);
    }
    return mrt__ret(out, y);
}

int mrt_bi_bitcmp(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *y;
    mrt_int k;
    MRT_ARGS(1, 2, 1);
    if (!MRT_IS_INT(in[0]->cls)) {
        return mrt_error(c, "mrt:notImplemented", "bitcmp is implemented for integer classes only.");
    }
    y = mrt__like(c, in[0], in[0]->cls, 0);
    if (!y) {
        return MRT_ERR;
    }
    for (k = 0; k < y->n; k++) {
        put_pattern(y, k, ~pattern(in[0], k));
    }
    return mrt__ret(out, y);
}

static int bitpos(mrt_ctx *c, const mrt_val *x, double b, int nb, int *pos)
{
    (void)x;
    if (b != floor(b) || b < 1 || b > nb) {
        return mrt_error(c, "MATLAB:bitget:outOfRange", "Bit position must be an integer between 1 and %d.", nb);
    }
    *pos = (int)b - 1;
    return 0;
}

int mrt_bi_bitget(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls;
    mrt_val *y;
    mrt__iter it;
    int nd;
    mrt_int d[MRT_MAXND], t;
    MRT_ARGS(2, 2, 1);
    if (bit_cls(c, "bitget", in[0], NULL, &cls) || mrt__expand_dims(c, in[0], in[1], &nd, d)) {
        return MRT_ERR;
    }
    y = new_cls(c, cls, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, in[0], in[1]);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        int pos = 0;
        if (bitpos(c, in[0], mrt__getd(in[1], it.ib), bits_of(cls), &pos)) {
            mrt_free(y);
            return MRT_ERR;
        }
        put_pattern(y, t, (pattern(in[0], it.ia) >> pos) & 1u);
    }
    return mrt__ret(out, y);
}

int mrt_bi_bitset(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls;
    mrt_val *y;
    mrt__iter it;
    int nd;
    mrt_int d[MRT_MAXND], t;
    MRT_ARGS(2, 3, 1);
    if (bit_cls(c, "bitset", in[0], NULL, &cls) || mrt__expand_dims(c, in[0], in[1], &nd, d)) {
        return MRT_ERR;
    }
    y = new_cls(c, cls, nd, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__iter_init(&it, nd, d, in[0], in[1]);
    for (t = 0; t < y->n; t++, mrt__iter_next(&it)) {
        int pos = 0;
        uint64_t p = pattern(in[0], it.ia);
        int on = 1;
        if (nin == 3) {
            on = mrt__getd(in[2], in[2]->n == 1 ? 0 : t) != 0.0;
        }
        if (bitpos(c, in[0], mrt__getd(in[1], it.ib), bits_of(cls), &pos)) {
            mrt_free(y);
            return MRT_ERR;
        }
        p = on ? (p | ((uint64_t)1 << pos)) : (p & ~((uint64_t)1 << pos));
        put_pattern(y, t, p);
    }
    return mrt__ret(out, y);
}

/* ---- typecast / swapbytes ------------------------------------------------------------- */
int mrt_bi_typecast(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    int cls;
    size_t es, bytes, ys;
    mrt_val *probe, *y;
    mrt_int d[2], n;
    MRT_ARGS(2, 2, 1);
    if (!MRT_IS_NUM(x->cls) || x->cplx) {
        return mrt_error(c, "MATLAB:typecast:invalidInputClass", "The first input argument must be a full, non-complex numeric value.");
    }
    if (x->nd > 2 || (x->dim[0] != 1 && x->dim[1] != 1 && x->n > 0)) {
        return mrt_error(c, "MATLAB:typecast:inputMustBeVector", "The first input argument must be a vector.");
    }
    cls = numcls_of(in[1]);
    if (cls < 0) {
        return mrt_error(c, "MATLAB:typecast:unsupportedClass",
                         "Unsupported class.");
    }
    es = mrt__esize(x);
    bytes = es * (size_t)x->n;
    d[0] = d[1] = 1;
    probe = mrt_new(c, (mrt_cls)cls, 0, 2, d);
    if (!probe) {
        return MRT_ERR;
    }
    ys = mrt__esize(probe);
    mrt_free(probe);
    if (bytes % ys) {
        return mrt_error(c, "MATLAB:typecast:notEnoughInputElements",
                         "Too few input values to make output type.");
    }
    n = (mrt_int)(bytes / ys);
    if (x->dim[0] != 1 && x->n > 0) {
        d[0] = n;
        d[1] = 1;
    } else {
        d[0] = 1;
        d[1] = n;
    }
    y = mrt_new(c, (mrt_cls)cls, 0, 2, d);
    if (!y) {
        return MRT_ERR;
    }
    if (bytes) {
        memcpy(y->data, x->data, bytes);
    }
    return mrt__ret(out, y);
}

int mrt_bi_swapbytes(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    mrt_val *y;
    size_t es, j;
    mrt_int k, ne;
    MRT_ARGS(1, 1, 1);
    if (!MRT_IS_NUM(x->cls)) {
        return mrt_error(c, "MATLAB:swapbytes:invalidInputClass", "Input must be numeric.");
    }
    y = mrt_copy(c, x);
    if (!y) {
        return MRT_ERR;
    }
    es = (x->cls == MRT_DOUBLE) ? sizeof(double) : (x->cls == MRT_SINGLE) ? sizeof(float) : mrt__esize(x);
    ne = x->n * (x->cplx ? 2 : 1);
    for (k = 0; k < ne; k++) {
        unsigned char *p = (unsigned char *)y->data + (size_t)k * es;
        for (j = 0; j < es / 2; j++) {
            unsigned char t = p[j];
            p[j] = p[es - 1 - j];
            p[es - 1 - j] = t;
        }
    }
    return mrt__ret(out, y);
}

/* ---- constructors, limits, queries ------------------------------------------------------ */
static int convert_to(mrt_ctx *c, mrt_cls cls, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_val *y;
    MRT_ARGS(1, 1, 1);
    if (in[0]->cls == MRT_CELL || in[0]->cls == MRT_STRUCT || in[0]->cls == MRT_FUNC || in[0]->cls == MRT_OBJECT) {
        return mrt_error(c, "MATLAB:invalidConversion", "Conversion to %s from %s is not possible.",
                         mrt__cls_name(cls), mrt_class_name(in[0]));
    }
    if (mrt__convert(c, in[0], cls, in[0]->cplx, &y)) {
        return MRT_ERR;
    }
    return mrt__ret(out, y);
}

#define CTOR(name, cls) \
    int mrt_bi_##name(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in) \
    { return convert_to(c, cls, nout, out, nin, in); }
CTOR(single, MRT_SINGLE)
CTOR(int8, MRT_INT8)
CTOR(uint8, MRT_UINT8)
CTOR(int16, MRT_INT16)
CTOR(uint16, MRT_UINT16)
CTOR(int32, MRT_INT32)
CTOR(uint32, MRT_UINT32)
CTOR(int64, MRT_INT64)
CTOR(uint64, MRT_UINT64)

static int int_limit(mrt_ctx *c, int hi, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int cls = MRT_INT32;
    mrt_val *y;
    mrt_int d[2] = { 1, 1 };
    MRT_ARGS(0, 2, 1);
    if (nin == 2 && mrt__streq(in[0], "like")) {
        cls = in[1]->cls;
    } else if (nin == 1) {
        cls = numcls_of(in[0]);
    } else if (nin == 2) {
        cls = -1;
    }
    if (cls < 0 || !MRT_IS_INT(cls)) {
        return mrt_error(c, hi ? "MATLAB:intmax:invalidClassName" : "MATLAB:intmin:invalidClassName",
                         "Invalid class name.");
    }
    y = new_cls(c, (mrt_cls)cls, 2, d);
    if (!y) {
        return MRT_ERR;
    }
    if (cls == MRT_INT64) {
        ((int64_t *)y->data)[0] = hi ? INT64_MAX : INT64_MIN;
    } else if (cls == MRT_UINT64) {
        ((uint64_t *)y->data)[0] = hi ? UINT64_MAX : 0;
    } else {
        double lo, up;
        mrt__int_range((mrt_cls)cls, &lo, &up);
        mrt__set_i(y, 0, hi ? up : lo);
    }
    return mrt__ret(out, y);
}

int mrt_bi_intmax(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return int_limit(c, 1, nout, out, nin, in);
}

int mrt_bi_intmin(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    return int_limit(c, 0, nout, out, nin, in);
}

int mrt_bi_flintmax(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    int cls = MRT_DOUBLE;
    mrt_val *y;
    mrt_int d[2] = { 1, 1 };
    MRT_ARGS(0, 2, 1);
    if (nin == 2 && mrt__streq(in[0], "like")) {
        cls = in[1]->cls;
    } else if (nin == 1) {
        cls = numcls_of(in[0]);
    }
    if (cls != MRT_DOUBLE && cls != MRT_SINGLE) {
        return mrt_error(c, "MATLAB:flintmax:invalidClassName", "Class must be 'single' or 'double'.");
    }
    y = mrt_new(c, (mrt_cls)cls, 0, 2, d);
    if (!y) {
        return MRT_ERR;
    }
    mrt__setd(y, 0, cls == MRT_SINGLE ? 16777216.0 : 9007199254740992.0, 0.0);
    return mrt__ret(out, y);
}

int mrt_bi_isinteger(mrt_ctx *c, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    MRT_ARGS(1, 1, 1);
    return mrt__ret(out, mrt_bool_scalar(c, MRT_IS_INT(in[0]->cls)));
}

/* ---- concatenation --------------------------------------------------------------------- */
/* MATLAB: the leftmost integer class wins, else single; the parts are
   converted (char/logical/double values) before the usual concatenation */
static int cat_num(mrt_ctx *c, mrt_fn fn, int first, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    mrt_cls cls = MRT_DOUBLE;
    mrt_val *v[64] = { NULL };
    int k, rc, found = 0, cplx = 0;
    if (nin > 64) {
        return mrt_error(c, "mrt:tooManyInputs", "Too many inputs.");
    }
    for (k = first; k < nin; k++) {
        if (MRT_IS_INT(in[k]->cls) && (!found || !MRT_IS_INT(cls))) {
            cls = in[k]->cls;
            found = 1;
        } else if (in[k]->cls == MRT_SINGLE && !found) {
            cls = MRT_SINGLE;
        }
        cplx |= in[k]->cplx;
    }
    for (k = 0; k < nin; k++) {
        v[k] = NULL;
    }
    for (k = 0; k < nin; k++) {
        const mrt_val *x = in[k];
        if (k < first || x->cls == MRT_CELL || x->cls == MRT_STRUCT || x->cls == MRT_FUNC || x->cls == MRT_OBJECT ||
            (x->n == 0 && x->cls == MRT_DOUBLE)) {
            v[k] = mrt_ref((mrt_val *)x);
        } else if (mrt__convert(c, x, cls, cls == MRT_SINGLE ? cplx : 0, &v[k])) {
            free_all(nin, v);
            return MRT_ERR;
        }
    }
    rc = fn(c, nout, out, nin, v);
    free_all(nin, v);
    return rc;
}

/* ---- the dispatch table ------------------------------------------------------------------ */
enum { K_SHAPE, K_INDEP, K_KEEP, K_FLOAT, K_OWN };

typedef struct {
    const char *name;
    int kind;
    unsigned keep;     /* K_KEEP/K_FLOAT: outputs taking the class */
    int clsfrom;       /* K_KEEP: 0 class from all inputs, 1 from the first only */
} num_entry;

/* sorted by name (binary search) */
static const num_entry TABLE[] = {
    { "Inf", K_SHAPE, 0, 0 },
    { "MException", K_INDEP, 0, 0 },
    { "NaN", K_SHAPE, 0, 0 },
    { "abs", K_OWN, 1, 0 },
    { "all", K_INDEP, 0, 0 },
    { "and", K_INDEP, 0, 0 },
    { "any", K_INDEP, 0, 0 },
    { "arrayfun", K_SHAPE, 0, 0 },
    { "assert", K_INDEP, 0, 0 },
    { "bitand", K_OWN, 1, 0 },
    { "bitcmp", K_OWN, 1, 0 },
    { "bitget", K_OWN, 1, 0 },
    { "bitor", K_OWN, 1, 0 },
    { "bitset", K_OWN, 1, 0 },
    { "bitshift", K_OWN, 1, 0 },
    { "bitxor", K_OWN, 1, 0 },
    { "cast", K_OWN, 1, 0 },
    { "cat", K_OWN, 1, 0 },
    { "ceil", K_OWN, 1, 0 },
    { "cell", K_SHAPE, 0, 0 },
    { "cell2mat", K_SHAPE, 0, 0 },
    { "cell2struct", K_SHAPE, 0, 0 },
    { "cellfun", K_SHAPE, 0, 0 },
    { "char", K_OWN, 1, 0 },
    { "circshift", K_SHAPE, 0, 0 },
    { "class", K_SHAPE, 0, 0 },
    { "colon", K_KEEP, 1, 0 },
    { "conj", K_OWN, 1, 0 },
    { "conv2", K_SHAPE, 0, 0 },
    { "ctranspose", K_SHAPE, 0, 0 },
    { "cummax", K_KEEP, 1, 1 },
    { "cummin", K_KEEP, 1, 1 },
    { "cumprod", K_OWN, 1, 0 },
    { "cumsum", K_OWN, 1, 0 },
    { "deal", K_SHAPE, 0, 0 },
    { "diff", K_KEEP, 1, 1 },
    { "disp", K_INDEP, 0, 0 },
    { "display", K_INDEP, 0, 0 },
    { "double", K_OWN, 1, 0 },
    { "eps", K_SHAPE, 0, 0 },
    { "eq", K_INDEP, 0, 0 },
    { "error", K_INDEP, 0, 0 },
    { "eye", K_SHAPE, 0, 0 },
    { "false", K_SHAPE, 0, 0 },
    { "feval", K_SHAPE, 0, 0 },
    { "fieldnames", K_SHAPE, 0, 0 },
    { "filter", K_SHAPE, 0, 0 },
    { "find", K_SHAPE, 0, 0 },
    { "fix", K_OWN, 1, 0 },
    { "flintmax", K_SHAPE, 0, 0 },
    { "flip", K_SHAPE, 0, 0 },
    { "fliplr", K_SHAPE, 0, 0 },
    { "flipud", K_SHAPE, 0, 0 },
    { "floor", K_OWN, 1, 0 },
    { "fminbnd", K_SHAPE, 0, 0 },
    { "fminsearch", K_SHAPE, 0, 0 },
    { "fprintf", K_INDEP, 0, 0 },
    { "full", K_SHAPE, 0, 0 },
    { "func2str", K_SHAPE, 0, 0 },
    { "fzero", K_SHAPE, 0, 0 },
    { "ge", K_INDEP, 0, 0 },
    { "getfield", K_SHAPE, 0, 0 },
    { "gt", K_INDEP, 0, 0 },
    { "horzcat", K_OWN, 1, 0 },
    { "idivide", K_SHAPE, 0, 0 },
    { "imag", K_OWN, 1, 0 },
    { "inf", K_SHAPE, 0, 0 },
    { "int16", K_SHAPE, 0, 0 },
    { "int2str", K_INDEP, 0, 0 },
    { "int32", K_SHAPE, 0, 0 },
    { "int64", K_SHAPE, 0, 0 },
    { "int8", K_SHAPE, 0, 0 },
    { "interpn", K_SHAPE, 0, 0 },
    { "intmax", K_SHAPE, 0, 0 },
    { "intmin", K_SHAPE, 0, 0 },
    { "isa", K_SHAPE, 0, 0 },
    { "iscell", K_SHAPE, 0, 0 },
    { "iscellstr", K_SHAPE, 0, 0 },
    { "ischar", K_SHAPE, 0, 0 },
    { "iscolumn", K_SHAPE, 0, 0 },
    { "isempty", K_SHAPE, 0, 0 },
    { "isequal", K_INDEP, 0, 0 },
    { "isequaln", K_INDEP, 0, 0 },
    { "isfield", K_SHAPE, 0, 0 },
    { "isfinite", K_INDEP, 0, 0 },
    { "isfloat", K_SHAPE, 0, 0 },
    { "isinf", K_INDEP, 0, 0 },
    { "isinteger", K_SHAPE, 0, 0 },
    { "isletter", K_INDEP, 0, 0 },
    { "islogical", K_SHAPE, 0, 0 },
    { "ismatrix", K_SHAPE, 0, 0 },
    { "ismember", K_INDEP, 0, 0 },
    { "isnan", K_INDEP, 0, 0 },
    { "isnumeric", K_SHAPE, 0, 0 },
    { "isobject", K_SHAPE, 0, 0 },
    { "isreal", K_SHAPE, 0, 0 },
    { "isrow", K_SHAPE, 0, 0 },
    { "isscalar", K_SHAPE, 0, 0 },
    { "issorted", K_INDEP, 0, 0 },
    { "isspace", K_INDEP, 0, 0 },
    { "isstring", K_SHAPE, 0, 0 },
    { "isstruct", K_SHAPE, 0, 0 },
    { "isvector", K_SHAPE, 0, 0 },
    { "ldivide", K_OWN, 1, 0 },
    { "le", K_INDEP, 0, 0 },
    { "length", K_SHAPE, 0, 0 },
    { "logical", K_OWN, 1, 0 },
    { "lt", K_INDEP, 0, 0 },
    { "mat2str", K_INDEP, 0, 0 },
    { "matchpairs", K_SHAPE, 0, 0 },
    { "max", K_KEEP, 1, 0 },
    { "mean", K_OWN, 1, 0 },
    { "min", K_KEEP, 1, 0 },
    { "minus", K_OWN, 1, 0 },
    { "mldivide", K_OWN, 1, 0 },
    { "mod", K_OWN, 1, 0 },
    { "mrdivide", K_OWN, 1, 0 },
    { "mtimes", K_OWN, 1, 0 },
    { "nan", K_SHAPE, 0, 0 },
    { "ndims", K_SHAPE, 0, 0 },
    { "ne", K_INDEP, 0, 0 },
    { "nnz", K_INDEP, 0, 0 },
    { "not", K_INDEP, 0, 0 },
    { "num2cell", K_SHAPE, 0, 0 },
    { "num2str", K_INDEP, 0, 0 },
    { "numel", K_SHAPE, 0, 0 },
    { "ode23", K_SHAPE, 0, 0 },
    { "ode45", K_SHAPE, 0, 0 },
    { "odeset", K_SHAPE, 0, 0 },
    { "ones", K_SHAPE, 0, 0 },
    { "optimset", K_SHAPE, 0, 0 },
    { "or", K_INDEP, 0, 0 },
    { "orderfields", K_SHAPE, 0, 0 },
    { "pause", K_SHAPE, 0, 0 },
    { "permute", K_SHAPE, 0, 0 },
    { "plus", K_OWN, 1, 0 },
    { "power", K_OWN, 1, 0 },
    { "prod", K_OWN, 1, 0 },
    { "quadgk", K_SHAPE, 0, 0 },
    { "rand", K_SHAPE, 0, 0 },
    { "randn", K_SHAPE, 0, 0 },
    { "rdivide", K_OWN, 1, 0 },
    { "real", K_OWN, 1, 0 },
    { "realmax", K_SHAPE, 0, 0 },
    { "realmin", K_SHAPE, 0, 0 },
    { "rem", K_OWN, 1, 0 },
    { "repelem", K_SHAPE, 0, 0 },
    { "repmat", K_SHAPE, 0, 0 },
    { "reshape", K_SHAPE, 0, 0 },
    { "rmfield", K_SHAPE, 0, 0 },
    { "rot90", K_SHAPE, 0, 0 },
    { "round", K_OWN, 1, 0 },
    { "setfield", K_SHAPE, 0, 0 },
    { "sign", K_OWN, 1, 0 },
    { "single", K_SHAPE, 0, 0 },
    { "size", K_SHAPE, 0, 0 },
    { "sort", K_KEEP, 1, 1 },
    { "sortrows", K_KEEP, 1, 1 },
    { "sprintf", K_INDEP, 0, 0 },
    { "squeeze", K_SHAPE, 0, 0 },
    { "strcmp", K_INDEP, 0, 0 },
    { "strcmpi", K_INDEP, 0, 0 },
    { "strncmp", K_INDEP, 0, 0 },
    { "strncmpi", K_INDEP, 0, 0 },
    { "struct", K_SHAPE, 0, 0 },
    { "struct2cell", K_SHAPE, 0, 0 },
    { "structfun", K_SHAPE, 0, 0 },
    { "subsasgn", K_SHAPE, 0, 0 },
    { "subsref", K_SHAPE, 0, 0 },
    { "sum", K_OWN, 1, 0 },
    { "swapbytes", K_SHAPE, 0, 0 },
    { "times", K_OWN, 1, 0 },
    { "toc", K_SHAPE, 0, 0 },
    { "transpose", K_SHAPE, 0, 0 },
    { "true", K_SHAPE, 0, 0 },
    { "typecast", K_SHAPE, 0, 0 },
    { "uint16", K_SHAPE, 0, 0 },
    { "uint32", K_SHAPE, 0, 0 },
    { "uint64", K_SHAPE, 0, 0 },
    { "uint8", K_SHAPE, 0, 0 },
    { "uminus", K_OWN, 1, 0 },
    { "unique", K_KEEP, 1, 1 },
    { "uplus", K_OWN, 1, 0 },
    { "vertcat", K_OWN, 1, 0 },
    { "warning", K_INDEP, 0, 0 },
    { "xor", K_INDEP, 0, 0 },
    { "zeros", K_SHAPE, 0, 0 },
};

static const num_entry *find_entry(const char *name)
{
    int lo = 0, hi = (int)(sizeof TABLE / sizeof TABLE[0]) - 1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2;
        int r = strcmp(name, TABLE[mid].name);
        if (r == 0) {
            return &TABLE[mid];
        }
        if (r < 0) {
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    return NULL;
}

/* real/imag/conj and the rounding functions */
static int part_fn(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const mrt_val *x = in[0];
    if (MRT_IS_INT(x->cls) && nin == 1) {
        if (strcmp(name, "imag") == 0) {
            return mrt__ret(out, mrt__like(c, x, x->cls, 0));
        }
        return mrt__ret(out, mrt_ref((mrt_val *)x));   /* real, conj, round, floor, ceil, fix */
    }
    if (MRT_IS_INT(x->cls)) {
        return mrt_error(c, "MATLAB:round:integerDigits", "Rounding to digits is not supported for integers.");
    }
    return via_double(c, fn, 1u, MRT_SINGLE, nout, out, nin, in);
}

static int own(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    if (strcmp(name, "plus") == 0 || strcmp(name, "minus") == 0 || strcmp(name, "times") == 0 ||
        strcmp(name, "rdivide") == 0 || strcmp(name, "ldivide") == 0 || strcmp(name, "power") == 0) {
        int op = name[0] == 'p' ? (name[1] == 'l' ? OP_PLUS : OP_POWER) : name[0] == 'm' ? OP_MINUS :
                 name[0] == 't' ? OP_TIMES : name[0] == 'r' ? OP_RDIV : OP_LDIV;
        MRT_ARGS(2, 2, 1);
        return arith(c, op, out, in[0], in[1]);
    }
    if (strcmp(name, "mtimes") == 0 || strcmp(name, "mrdivide") == 0 || strcmp(name, "mldivide") == 0) {
        MRT_ARGS(2, 2, 1);
        return matrix_op(c, name, name[1] == 't' ? OP_TIMES : name[1] == 'r' ? OP_RDIV : OP_LDIV, nout, out, nin, in);
    }
    if (strcmp(name, "uminus") == 0 || strcmp(name, "uplus") == 0 || strcmp(name, "abs") == 0 ||
        strcmp(name, "sign") == 0) {
        MRT_ARGS(1, 1, 1);
        if (in[0]->cls == MRT_SINGLE) {
            return via_double(c, fn, 1u, MRT_SINGLE, nout, out, nin, in);
        }
        return unary_int(c, name, out, in[0]);
    }
    if (strcmp(name, "mod") == 0 || strcmp(name, "rem") == 0) {
        MRT_ARGS(2, 2, 1);
        return int_divide(c, name[0] == 'm' ? DIV_MOD : DIV_REM, out, in[0], in[1]);
    }
    if (strcmp(name, "sum") == 0 || strcmp(name, "prod") == 0 || strcmp(name, "cumsum") == 0 ||
        strcmp(name, "cumprod") == 0) {
        return accumulate(c, name, fn, nout, out, nin, in);
    }
    if (strcmp(name, "mean") == 0) {
        /* integers: double result; single: single */
        return via_double(c, fn, in[0]->cls == MRT_SINGLE ? 1u : 0u, MRT_SINGLE, nout, out, nin, in);
    }
    if (strcmp(name, "real") == 0 || strcmp(name, "imag") == 0 || strcmp(name, "conj") == 0 ||
        strcmp(name, "round") == 0 || strcmp(name, "floor") == 0 || strcmp(name, "ceil") == 0 ||
        strcmp(name, "fix") == 0) {
        return part_fn(c, name, fn, nout, out, nin, in);
    }
    if (strcmp(name, "double") == 0) {
        return convert_to(c, MRT_DOUBLE, nout, out, nin, in);
    }
    if (strcmp(name, "logical") == 0) {
        return convert_to(c, MRT_LOGICAL, nout, out, nin, in);
    }
    if (strcmp(name, "char") == 0 && nin == 1) {
        return convert_to(c, MRT_CHAR, nout, out, nin, in);
    }
    if (strcmp(name, "horzcat") == 0 || strcmp(name, "vertcat") == 0) {
        return cat_num(c, fn, 0, nout, out, nin, in);
    }
    if (strcmp(name, "cat") == 0) {
        return cat_num(c, fn, 1, nout, out, nin, in);
    }
    if (strcmp(name, "cast") == 0) {
        return fn(c, nout, out, nin, in);
    }
    if (strncmp(name, "bit", 3) == 0) {
        return fn(c, nout, out, nin, in);
    }
    return fn(c, nout, out, nin, in);
}

int mrt__num_call(mrt_ctx *c, const char *name, mrt_fn fn, int nout, mrt_val **out, int nin, mrt_val *const *in)
{
    const num_entry *e;
    mrt_cls cls = MRT_DOUBLE;
    if (!name) {
        name = mrt__builtin_of(fn);
    }
    if (!fn && name) {
        fn = mrt_lookup(name);
    }
    if (!name || !fn || !has_xnum(nin, in)) {
        return fn ? fn(c, nout, out, nin, in) : mrt_error(c, "MATLAB:UndefinedFunction", "Undefined function.");
    }
    e = find_entry(name);
    if (!e) {
        /* floating-point functions: single through double; integers are
           not accepted (MATLAB's message for a missing method) */
        int k;
        for (k = 0; k < nin; k++) {
            if (MRT_IS_INT(in[k]->cls)) {
                return mrt_error(c, "MATLAB:UndefinedFunction",
                                 "Undefined function '%s' for input arguments of type '%s'.", name,
                                 mrt_class_name(in[k]));
            }
        }
        return via_double(c, fn, ~0u, MRT_SINGLE, nout, out, nin, in);
    }
    switch (e->kind) {
    case K_SHAPE:
        return fn(c, nout, out, nin, in);
    case K_INDEP:
        return via_double(c, fn, 0u, MRT_DOUBLE, nout, out, nin, in);
    case K_KEEP:
        if (arith_cls(c, e->clsfrom ? 1 : nin, in, &cls)) {
            /* non-numeric trailing options (sort(x, 'descend')): the first input decides */
            mrt_clear_error(c);
            cls = in[0]->cls;
        }
        return via_double(c, fn, e->keep, cls, nout, out, nin, in);
    case K_FLOAT:
        return via_double(c, fn, e->keep, MRT_SINGLE, nout, out, nin, in);
    default:
        return own(c, name, fn, nout, out, nin, in);
    }
}

int mrt__has_xnum(int nin, mrt_val *const *in)
{
    return has_xnum(nin, in);
}
