function [xf, fval, exitflag, output] = ipcl_fminbnd(funfcn, ax, bx, options)
%IPCL_FMINBND  Bounded scalar minimisation, golden section + parabolic (mrt library).
%   fminbnd is a C builtin of mrt (mrt_optim.c) with the same steps; it runs
%   this file for the inputs it does not take (not real double, ...).
if nargin < 4
    options = [];
end
tol = optimget(options, 'TolX', 1e-4);
maxfun = optimget(options, 'MaxFunEvals', 500);
maxiter = optimget(options, 'MaxIter', 500);
funccount = 0;
iter = 0;
exitflag = 1;
if ax > bx
    exitflag = -2;
    xf = NaN;
    fval = NaN;
    output = fb_output(iter, funccount);
    return
end
seps = sqrt(eps);
c = 0.5 * (3.0 - sqrt(5.0));
a = ax;
b = bx;
v = a + c * (b - a);
w = v;
xf = v;
d = 0.0;
e = 0.0;
x = xf;
fx = feval(funfcn, x);
funccount = funccount + 1;
fv = fx;
fw = fx;
xm = 0.5 * (a + b);
tol1 = seps * abs(xf) + tol / 3.0;
tol2 = 2.0 * tol1;
while abs(xf - xm) > (tol2 - 0.5 * (b - a))
    gs = true;
    if abs(e) > tol1
        gs = false;
        r = (xf - w) * (fx - fv);
        q = (xf - v) * (fx - fw);
        p = (xf - v) * q - (xf - w) * r;
        q = 2.0 * (q - r);
        if q > 0.0
            p = -p;
        end
        q = abs(q);
        r = e;
        e = d;
        if (abs(p) < abs(0.5 * q * r)) && (p > q * (a - xf)) && (p < q * (b - xf))
            d = p / q;
            x = xf + d;
            if ((x - a) < tol2) || ((b - x) < tol2)
                si = sign(xm - xf) + ((xm - xf) == 0);
                d = tol1 * si;
            end
        else
            gs = true;
        end
    end
    if gs
        if xf >= xm
            e = a - xf;
        else
            e = b - xf;
        end
        d = c * e;
    end
    si = sign(d) + (d == 0);
    x = xf + si * max(abs(d), tol1);
    fu = feval(funfcn, x);
    funccount = funccount + 1;
    iter = iter + 1;
    if fu <= fx
        if x >= xf
            a = xf;
        else
            b = xf;
        end
        v = w;
        fv = fw;
        w = xf;
        fw = fx;
        xf = x;
        fx = fu;
    else
        if x < xf
            a = x;
        else
            b = x;
        end
        if (fu <= fw) || (w == xf)
            v = w;
            fv = fw;
            w = x;
            fw = fu;
        elseif (fu <= fv) || (v == xf) || (v == w)
            v = x;
            fv = fu;
        end
    end
    xm = 0.5 * (a + b);
    tol1 = seps * abs(xf) + tol / 3.0;
    tol2 = 2.0 * tol1;
    if funccount >= maxfun || iter >= maxiter
        exitflag = 0;
        break
    end
end
fval = fx;
output = fb_output(iter, funccount);
end

function o = fb_output(iter, funccount)
o = struct('iterations', iter, 'funcCount', funccount, ...
    'algorithm', 'golden section search, parabolic interpolation', ...
    'message', '');
end
