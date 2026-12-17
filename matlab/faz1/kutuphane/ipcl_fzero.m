function [b, fval, exitflag, output] = ipcl_fzero(FunFcn, x, options)
%IPCL_FZERO  Scalar root finding, Brent/Dekker as in MATLAB fzero (mrt library).
%   fzero is a C builtin of mrt (mrt_optim.c) with the same steps; it runs
%   this file for the inputs it does not take (not real double, ...).
if nargin < 3
    options = [];
end
tol = optimget(options, 'TolX', eps);
maxfun = optimget(options, 'MaxFunEvals', Inf);
maxiter = optimget(options, 'MaxIter', Inf);
exitflag = 1;
fcount = 0;
iter = 0;
intervaliter = 0;
if numel(x) == 2
    a = x(1);
    b = x(2);
    if ~all(isfinite(x))
        error('MATLAB:fzero:Arg2NotFinite', ...
            'Second argument must be finite.');
    end
    fa = feval(FunFcn, a);
    fb = feval(FunFcn, b);
    fcount = 2;
    if ~isfinite(fa) || ~isfinite(fb) || ~isreal(fa) || ~isreal(fb)
        error('MATLAB:fzero:ValueAtEndPtsComplexOrNotFinite', ...
            'Function values at the interval endpoints must be finite and real.');
    end
    if fa == 0
        b = a;
        fval = fa;
        output = fz_output(intervaliter, iter, fcount);
        return
    elseif fb == 0
        fval = fb;
        output = fz_output(intervaliter, iter, fcount);
        return
    elseif (fa > 0) == (fb > 0)
        error('MATLAB:fzero:ValuesAtEndPtsSameSign', ...
            'The function values at the interval endpoints must differ in sign.');
    end
elseif numel(x) == 1
    fx = feval(FunFcn, x);
    fcount = 1;
    if fx == 0
        b = x;
        fval = fx;
        output = fz_output(intervaliter, iter, fcount);
        return
    elseif ~isfinite(fx) || ~isreal(fx)
        error('MATLAB:fzero:ValueAtInitGuessComplexOrNotFinite', ...
            'Function value at starting guess must be finite and real.');
    end
    if x ~= 0
        dx = x / 50;
    else
        dx = 1 / 50;
    end
    twosqrt = sqrt(2);
    a = x;
    fa = fx;
    b = x;
    fb = fx;
    while (fa > 0) == (fb > 0)
        intervaliter = intervaliter + 1;
        dx = twosqrt * dx;
        a = x - dx;
        fa = feval(FunFcn, a);
        fcount = fcount + 1;
        flag = fz_bad(a, fa);
        if flag ~= 0
            exitflag = flag;
            b = NaN;
            fval = NaN;
            output = fz_output(intervaliter, iter, fcount);
            return
        end
        if (fa > 0) ~= (fb > 0)
            break
        end
        b = x + dx;
        fb = feval(FunFcn, b);
        fcount = fcount + 1;
        flag = fz_bad(b, fb);
        if flag ~= 0
            exitflag = flag;
            b = NaN;
            fval = NaN;
            output = fz_output(intervaliter, iter, fcount);
            return
        end
    end
else
    error('MATLAB:fzero:LengthArg2', ...
        'Second argument must be a scalar or vector of length 2.');
end
savefa = fa;
savefb = fb;
fc = fb;
c = b;
d = 0;
e = 0;
while fb ~= 0 && a ~= b
    if (fb > 0) == (fc > 0)
        c = a;
        fc = fa;
        d = b - a;
        e = d;
    end
    if abs(fc) < abs(fb)
        a = b;
        b = c;
        c = a;
        fa = fb;
        fb = fc;
        fc = fa;
    end
    m = 0.5 * (c - b);
    toler = 2.0 * tol * max(abs(b), 1.0);
    if (abs(m) <= toler) || (fb == 0.0)
        break
    end
    if fcount >= maxfun || iter >= maxiter
        exitflag = 0;
        fval = fb;
        output = fz_output(intervaliter, iter, fcount);
        return
    end
    if (abs(e) < toler) || (abs(fa) <= abs(fb))
        d = m;
        e = m;
    else
        s = fb / fa;
        if a == c
            p = 2.0 * m * s;
            q = 1.0 - s;
        else
            q = fa / fc;
            r = fb / fc;
            p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0));
            q = (q - 1.0) * (r - 1.0) * (s - 1.0);
        end
        if p > 0
            q = -q;
        else
            p = -p;
        end
        if (2.0 * p < 3.0 * m * q - abs(toler * q)) && (p < abs(0.5 * e * q))
            e = d;
            d = p / q;
        else
            d = m;
            e = m;
        end
    end
    a = b;
    fa = fb;
    if abs(d) > toler
        b = b + d;
    elseif b > c
        b = b - toler;
    else
        b = b + toler;
    end
    fb = feval(FunFcn, b);
    fcount = fcount + 1;
    iter = iter + 1;
end
fval = fb;
if ~(abs(fval) <= max(abs(savefa), abs(savefb)))
    exitflag = -5;
end
output = fz_output(intervaliter, iter, fcount);
end

function flag = fz_bad(a, fa)
flag = 0;
if ~isfinite(fa)
    flag = -3;
elseif ~isreal(fa)
    flag = -4;
elseif ~isfinite(a)
    flag = -6;
end
end

function o = fz_output(intervaliter, iter, fcount)
o = struct('intervaliterations', intervaliter, 'iterations', iter, ...
    'funcCount', fcount, 'algorithm', 'bisection, interpolation', ...
    'message', '');
end
