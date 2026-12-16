function [G, x] = planerot(x)
%PLANEROT  Givens plane rotation (mrt library; same operations as MATLAB).
%   [G, y] = planerot(x), x a 2-element column: y = G*x has y(2) = 0.
if numel(x) ~= 2
    error('MATLAB:planerot:InvalidInput', 'Input must be a 2-element vector.');
end
if x(2) ~= 0
    r = norm(x);
    G = [x'; -x(2) x(1)] / r;
    x = [r; 0];
else
    G = eye(2, class(x));
end
end
