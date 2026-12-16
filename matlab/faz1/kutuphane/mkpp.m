function pp = mkpp(breaks, coefs, d)
%MKPP  Make a piecewise polynomial (mrt library).
if nargin < 3
    d = 1;
end
dlk = numel(coefs);
l = length(breaks) - 1;
dl = prod(d) * l;
k = fix(dlk / dl + 100 * eps);
if k <= 0 || (dl * k ~= dlk)
    error('MATLAB:mkpp:PPNumberMismatchCoeffs', ...
        'The number of pieces, %d, is incompatible with the number of coefficients, %d.', l, dlk);
end
pp.form = 'pp';
pp.breaks = reshape(breaks, 1, l + 1);
pp.coefs = reshape(coefs, dl, k);
pp.pieces = l;
pp.order = k;
pp.dim = d;
end
