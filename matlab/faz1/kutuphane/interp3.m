function Vq = interp3(X, Y, Z, V, Xq, Yq, Zq, method, xval)
%INTERP3  3-D interpolation, meshgrid order (mrt library):
%   interp3(X, Y, Z, V, Xq, Yq, Zq [, method [, extrapval]]) with grid
%   vectors X, Y, Z; V is numel(Y)-by-numel(X)-by-numel(Z).
if nargin < 7
    error('mrt:notImplemented', 'interp3 needs grid vectors and three query arrays.');
end
if nargin < 8
    method = 'linear';
end
if nargin < 9
    xval = NaN;
end
Vq = interpn(X, Y, Z, permute(V, [2 1 3]), Xq, Yq, Zq, method, xval);
end
