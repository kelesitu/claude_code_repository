function C = convn(A, B, shape)
%CONVN  N-D convolution (mrt library; 2-D arrays).
if nargin < 3
    shape = 'full';
end
if ndims(A) > 2 || ndims(B) > 2
    error('mrt:notImplemented', 'convn is implemented for 2-D arrays only.');
end
C = conv2(A, B, shape);
end
