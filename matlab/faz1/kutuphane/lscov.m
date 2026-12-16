function [x, stdx, mse, S] = lscov(A, b, V, alg)
%LSCOV  Least squares with known covariance (mrt library; MATLAB's QR
%   method): lscov(A, b), lscov(A, b, w) with weights w (vector),
%   lscov(A, b, V) with covariance V (matrix). alg 'chol' or 'orth' is
%   accepted; both use the QR solution.
[nobs, nvar] = size(A);
if size(b, 1) ~= nobs
    error('MATLAB:lscov:InputSizeMismatch', 'A and B must have the same number of rows.');
end
nrhs = size(b, 2);
if nargin >= 3 && ~isempty(V)
    if isvector(V) && numel(V) == nobs && nobs > 1
        if any(V < 0)
            error('MATLAB:lscov:NegativeWeights', 'W must contain non-negative values.');
        end
        sw = sqrt(V(:));
        A = bsxfun(@times, A, sw);
        b = bsxfun(@times, b, sw);
    elseif isequal(size(V), [nobs nobs])
        [T, p] = chol(V);
        if p ~= 0
            error('MATLAB:lscov:NotPosDef', 'V must be a positive definite matrix.');
        end
        A = T' \ A;
        b = T' \ b;
    else
        error('MATLAB:lscov:InvalidVSize', 'V must be a vector of weights or a covariance matrix.');
    end
end
[Q, R, perm] = qr(A, 0);
z = Q' * b;
if isempty(R)
    keepCols = false(nvar, 1);
else
    keepCols = abs(diag(R)) > abs(R(1)) * max(nobs, nvar) * eps(class(R));
end
rankA = sum(keepCols);
if rankA < nvar
    warning('MATLAB:lscov:RankDefDesignMat', 'A is rank deficient to within machine precision.');
    R = R(keepCols, keepCols);
    z = z(keepCols, :);
    perm = perm(keepCols);
end
xx = R \ z;
x = zeros(nvar, nrhs, class(xx));
x(perm, :) = xx;
if nargout > 1
    res = b - A * x;
    dfe = nobs - rankA;
    mse = sum(abs(res) .^ 2, 1) / dfe;
    Rinv = R \ eye(rankA, class(R));
    stdx = zeros(nvar, nrhs, class(xx));
    stdx(perm, :) = sqrt(sum(abs(Rinv) .^ 2, 2) * mse);
    if nargout > 3
        if nrhs ~= 1
            error('MATLAB:lscov:TooManyOutputs', 'S output requires a single right-hand side.');
        end
        S = zeros(nvar, nvar, class(xx));
        S(perm, perm) = Rinv * Rinv' * mse;
    end
end
end
