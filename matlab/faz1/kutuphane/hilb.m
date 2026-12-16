function H = hilb(n, classname)
%HILB  Hilbert matrix (mrt library).
if nargin < 2
    classname = 'double';
end
J = 1:cast(n, classname);
J = J(ones(n, 1), :);
I = J';
E = ones(n, classname);
H = E ./ (I + J - 1);
end
