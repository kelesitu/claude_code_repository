function y = flipdim(x, dim)
%FLIPDIM  Flip along a dimension (mrt library; obsolete name of flip).
if nargin < 2
    error('MATLAB:minrhs', 'Not enough input arguments.');
end
y = flip(x, dim);
end
