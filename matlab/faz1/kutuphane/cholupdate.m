function [R, p] = cholupdate(R, x, op)
%CHOLUPDATE  Rank-1 update of a Cholesky factor (mrt library; LINPACK
%   dchud with dlartg rotations / dchdd, as MATLAB): R1'*R1 = R'*R + x*x' ('+', default) or
%   - x*x' ('-'). [R1, p]: p = 1 when the downdate fails, 2 when R is
%   singular (R1 is then R).
if nargin < 3
    op = '+';
end
n = size(R, 1);
if size(R, 2) ~= n || ~istriu(R)
    error('MATLAB:cholupdate:InvalidR', 'R must be an upper triangular square matrix.');
end
if numel(x) ~= n
    error('MATLAB:cholupdate:InvalidX', 'X must be a vector with as many elements as R has columns.');
end
x = x(:);
p = 0;
c = zeros(n, 1);
s = zeros(n, 1);
if strcmp(op, '+')
    for j = 1:n
        xj = x(j);
        for i = 1:j - 1
            t = c(i) * R(i, j) + s(i) * xj;
            xj = c(i) * xj - s(i) * R(i, j);
            R(i, j) = t;
        end
        [c(j), s(j), R(j, j)] = rotg(R(j, j), xj);
    end
elseif strcmp(op, '-')
    if any(diag(R) == 0)
        p = 2;
        if nargout < 2
            error('MATLAB:cholupdate:SingularR', 'The input R is singular.');
        end
        return;
    end
    a = R' \ x;
    nrm = norm(a);
    if nrm >= 1
        p = 1;
        if nargout < 2
            error('MATLAB:cholupdate:DowndateNotPosDef', 'Downdated matrix must be positive definite.');
        end
        return;
    end
    alpha = sqrt(1 - nrm ^ 2);
    for i = n:-1:1
        scale = alpha + abs(a(i));
        aa = alpha / scale;
        bb = a(i) / scale;
        nrm = sqrt(aa ^ 2 + bb ^ 2);
        c(i) = aa / nrm;
        s(i) = bb / nrm;
        alpha = scale * nrm;
    end
    for j = 1:n
        xx = 0;
        for i = j:-1:1
            t = c(i) * xx + s(i) * R(i, j);
            R(i, j) = c(i) * R(i, j) - s(i) * xx;
            xx = t;
        end
    end
else
    error('MATLAB:cholupdate:InvalidOp', 'Third argument must be ''+'' or ''-''.');
end
end

function [c, s, r] = rotg(a, b)
% plane rotation as LAPACK dlartg: r keeps the sign of a, so the diagonal
% of R stays positive (MATLAB's result; BLAS drotg would take the sign of
% the larger entry)
if b == 0
    c = 1;
    s = 0;
    r = a;
elseif a == 0
    c = 0;
    s = sign(b);
    r = abs(b);
else
    d = hypot(a, b);
    c = abs(a) / d;
    r = sign(a) * d;
    s = b / r;
end
end
