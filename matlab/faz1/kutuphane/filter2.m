function y = filter2(b, x, shape)
%FILTER2  2-D digital filter: correlation with b (mrt library).
if nargin < 3
    shape = 'same';
end
y = conv2(x, rot90(b, 2), shape);
end
