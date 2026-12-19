function f = b_build(x)
% zeros/ones/eye, concatenation, repmat, reshape, transpose, flip, circshift
n = numel(x);
v = [x(:); 0];
M = [eye(2), zeros(2, 1); ones(1, 2), 1];
R = repmat(v', 2, 1);
y = reshape(R, 1, []);
z = flip(y) + circshift(y, 1);
f = sum(z) + sum(M(:)) + n;
end
