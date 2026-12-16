function [N, D] = rat(X, tol)
%RAT  Rational approximation by continued fractions (mrt library; same
%   operations as MATLAB). [N, D] = rat(X[, tol]): N./D approximates X
%   within tol (default 1e-6*norm(X(isfinite(X)), 1)). The one-output
%   form gives the continued fraction as text.
if ~isreal(X)
    error('MATLAB:rat:complexInput', 'Input must be real.');
end
if nargin < 2
    tol = 1.e-6 * norm(X(isfinite(X)), 1);
end
y = X(:);
N = zeros(size(y));
D = zeros(size(y));
S = cell(numel(y), 1);
for j = 1:numel(y)
    x = y(j);
    s = '';
    if ~isfinite(x)
        if isnan(x)
            n = 0;
            d = 0;
            s = 'NaN';
        else
            n = sign(x);
            d = 0;
            if x > 0
                s = 'Inf';
            else
                s = '-Inf';
            end
        end
    else
        k = 0;
        t = zeros(1, 0);
        C = [1 0; 0 1];
        while true
            k = k + 1;
            d = round(x);
            x = x - d;
            C = [C * [d; 1], C(:, 1)];
            if nargout <= 1
                t(k) = d; %#ok<AGROW>
            end
            if x == 0 || abs(C(1, 1) / C(2, 1) - y(j)) < max(tol, eps(y(j)))
                break;
            end
            x = 1 / x;
        end
        if nargout <= 1
            s = rat_text(t);
        end
        n = C(1, 1) / sign(C(2, 1));
        d = abs(C(2, 1));
    end
    N(j) = n;
    D(j) = d;
    S{j} = s;
end
if nargout <= 1
    N = char(S);
else
    N = reshape(N, size(X));
    D = reshape(D, size(X));
end
end

function s = rat_text(t)
% '3 + 1/(7 + 1/16)': inner terms open a parenthesis, the last term is in
% parentheses only when negative
s = sprintf('%d', t(1) + 0);
k = numel(t);
for i = 2:k
    if i < k
        s = [s ' + 1/(' sprintf('%d', t(i))]; %#ok<AGROW>
    elseif t(i) < 0
        s = [s ' + 1/(' sprintf('%d', t(i)) ')']; %#ok<AGROW>
    else
        s = [s ' + 1/' sprintf('%d', t(i))]; %#ok<AGROW>
    end
end
s = [s repmat(')', 1, max(k - 2, 0))];
end
