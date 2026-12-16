function y = asecd(x)
%ASECD  Inverse secant, result in degrees (mrt library; same operations as MATLAB).
if ~isfloat(x)
    error('MATLAB:asecd:notFloat', 'Input must be single or double.');
end
y = 180/pi*asec(x);
end
