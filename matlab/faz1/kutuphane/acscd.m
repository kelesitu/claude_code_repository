function y = acscd(x)
%ACSCD  Inverse cosecant, result in degrees (mrt library; same operations as MATLAB).
if ~isfloat(x)
    error('MATLAB:acscd:notFloat', 'Input must be single or double.');
end
y = 180/pi*acsc(x);
end
