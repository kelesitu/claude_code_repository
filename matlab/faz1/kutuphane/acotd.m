function y = acotd(x)
%ACOTD  Inverse cotangent, result in degrees (mrt library; same operations as MATLAB).
if ~isfloat(x)
    error('MATLAB:acotd:notFloat', 'Input must be single or double.');
end
y = 180/pi*acot(x);
end
