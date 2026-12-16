function z = realpow(x, y)
%REALPOW  Real power; error if the result is complex (mrt library).
z = x .^ y;
if ~isreal(z)
    error('MATLAB:realpow:complexResult', 'Realpow resulted in complex output.');
end
end
