function [x, fval, exitflag, output] = ipcl_fminsearch(funfcn, x, options)
%IPCL_FMINSEARCH  Nelder-Mead simplex as in MATLAB fminsearch (mrt library).
%   fminsearch is a C builtin of mrt (mrt_optim.c) with the same steps; it
%   runs this file for the inputs it does not take (not real double, ...).
if nargin < 3
    options = [];
end
n = numel(x);
tolx = optimget(options, 'TolX', 1e-4);
tolf = optimget(options, 'TolFun', 1e-4);
maxfun = optimget(options, 'MaxFunEvals', 200 * n);
maxiter = optimget(options, 'MaxIter', 200 * n);
if ischar(maxfun)
    maxfun = 200 * n;
end
if ischar(maxiter)
    maxiter = 200 * n;
end
rho = 1;
chi = 2;
psi = 0.5;
sigma = 0.5;
xin = x(:);
v = zeros(n, n + 1);
fv = zeros(1, n + 1);
v(:, 1) = xin;
x(:) = xin;
fv(1) = feval(funfcn, x);
usual_delta = 0.05;
zero_term_delta = 0.00025;
for j = 1:n
    y = xin;
    if y(j) ~= 0
        y(j) = (1 + usual_delta) * y(j);
    else
        y(j) = zero_term_delta;
    end
    v(:, j + 1) = y;
    x(:) = y;
    fv(j + 1) = feval(funfcn, x);
end
[fv, jj] = sort(fv);
v = v(:, jj);
itercount = 1;
func_evals = n + 1;
while func_evals < maxfun && itercount < maxiter
    if max(abs(fv(1) - fv(2:n + 1))) <= max(tolf, 10 * eps(fv(1))) && ...
            max(max(abs(v(:, 2:n + 1) - repmat(v(:, 1), 1, n)))) <= ...
            max(tolx, 10 * eps(max(v(:, 1))))
        break
    end
    xbar = sum(v(:, 1:n), 2) / n;
    xr = (1 + rho) * xbar - rho * v(:, end);
    x(:) = xr;
    fxr = feval(funfcn, x);
    func_evals = func_evals + 1;
    if fxr < fv(1)
        xe = (1 + rho * chi) * xbar - rho * chi * v(:, end);
        x(:) = xe;
        fxe = feval(funfcn, x);
        func_evals = func_evals + 1;
        if fxe < fxr
            v(:, end) = xe;
            fv(end) = fxe;
        else
            v(:, end) = xr;
            fv(end) = fxr;
        end
    else
        if fxr < fv(n)
            v(:, end) = xr;
            fv(end) = fxr;
        else
            shrink = false;
            if fxr < fv(end)
                xc = (1 + psi * rho) * xbar - psi * rho * v(:, end);
                x(:) = xc;
                fxc = feval(funfcn, x);
                func_evals = func_evals + 1;
                if fxc <= fxr
                    v(:, end) = xc;
                    fv(end) = fxc;
                else
                    shrink = true;
                end
            else
                xcc = (1 - psi) * xbar + psi * v(:, end);
                x(:) = xcc;
                fxcc = feval(funfcn, x);
                func_evals = func_evals + 1;
                if fxcc < fv(end)
                    v(:, end) = xcc;
                    fv(end) = fxcc;
                else
                    shrink = true;
                end
            end
            if shrink
                for j = 2:n + 1
                    v(:, j) = v(:, 1) + sigma * (v(:, j) - v(:, 1));
                    x(:) = v(:, j);
                    fv(j) = feval(funfcn, x);
                end
                func_evals = func_evals + n;
            end
        end
    end
    [fv, jj] = sort(fv);
    v = v(:, jj);
    itercount = itercount + 1;
end
x(:) = v(:, 1);
fval = fv(1);
if func_evals >= maxfun
    exitflag = 0;
elseif itercount >= maxiter
    exitflag = 0;
else
    exitflag = 1;
end
output = struct('iterations', itercount, 'funcCount', func_evals, ...
    'algorithm', 'Nelder-Mead simplex direct search', 'message', '');
end
