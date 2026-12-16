function [x, resnorm, resid, exitflag, output, lambda] = lsqnonneg(C, d, options)
%LSQNONNEG  Non-negative least squares, Lawson-Hanson active set (mrt library).
if nargin < 3
    options = [];
end
n = size(C, 2);
tol = optimget(options, 'TolX', []);
if isempty(tol)
    tol = 10 * eps * norm(C, 1) * length(C);
end
x = zeros(n, 1);
P = false(n, 1);
Z = true(n, 1);
resid = d - C * x;
w = C' * resid;
outeriter = 0;
iter = 0;
itmax = 3 * n;
exitflag = 1;
while any(Z) && any(w(Z) > tol)
    outeriter = outeriter + 1;
    wz = w;
    wz(P) = -Inf;
    [~, t] = max(wz);
    P(t) = true;
    Z(t) = false;
    z = zeros(n, 1);
    z(P) = C(:, P) \ d;
    while any(z(P) <= 0)
        iter = iter + 1;
        if iter > itmax
            exitflag = 0;
            resnorm = sum(resid .* resid);
            x = z;
            lambda = w;
            output = ls_output(outeriter);
            return
        end
        Q = (z <= 0) & P;
        alpha = min(x(Q) ./ (x(Q) - z(Q)));
        x = x + alpha * (z - x);
        Z = ((abs(x) < tol) & P) | Z;
        P = ~Z;
        z = zeros(n, 1);
        z(P) = C(:, P) \ d;
    end
    x = z;
    resid = d - C * x;
    w = C' * resid;
end
lambda = w;
resnorm = resid' * resid;
output = ls_output(outeriter);
end

function o = ls_output(outeriter)
o = struct('iterations', outeriter, 'algorithm', 'active-set', 'message', '');
end
