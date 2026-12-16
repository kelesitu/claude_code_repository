function [X, E] = polyeig(varargin)
%POLYEIG  Polynomial eigenvalue problem (mrt library; same linearization
%   and QZ as MATLAB): (A0 + lambda*A1 + ... + lambda^p*Ap)*x = 0.
%   E = polyeig(A0, ..., Ap), [X, E] = polyeig(...).
if nargin < 1
    error('MATLAB:polyeig:NotEnoughInputs', 'Not enough input arguments.');
end
n = size(varargin{1}, 1);
for k = 1:nargin
    if ~isequal(size(varargin{k}), [n n])
        error('MATLAB:polyeig:NonSquareMat', 'Matrices must be square and of the same size.');
    end
end
p = nargin - 1;
A = eye(n * max(p, 1));
A(1:n, 1:n) = varargin{1};
if p == 0
    B = eye(n);
    p = 1;
else
    B = diag(ones(n * (p - 1), 1), -n);
    j = 1:n;
    for k = 1:p
        B(1:n, j) = -varargin{k + 1};
        j = j + n;
    end
end
if nargout <= 1
    X = eig(A, B);
    return;
end
[X, E] = eig(A, B);
E = diag(E);
if p >= 2
    V = zeros(n, p);
    for j = 1:p * n
        V(:) = X(:, j);
        R = varargin{p + 1};
        if ~isinf(E(j))
            for k = p:-1:1
                R = varargin{k} + E(j) * R;
            end
        end
        R = R * V;
        res = sum(abs(R)) ./ sum(abs(V));
        [~, ind] = min(res);
        X(1:n, j) = V(:, ind) / norm(V(:, ind));
    end
    X = X(1:n, :);
end
end
