function [f, g] = cv_sayisal(x)
%CV_SAYISAL  Converter test: a small objective with its gradient.
A = [4 1; 1 3];
b = [1; 2];
f = 0.5 * x' * A * x - b' * x + sum(exp(-x.^2));
if nargout > 1
    g = A * x - b - 2 * x .* exp(-x.^2);
end
end
