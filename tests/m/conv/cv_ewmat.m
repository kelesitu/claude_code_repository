function out = cv_ewmat(n)
%CV_EWMAT  Converter test: matrix products and divisions inside
%   element-wise expressions (typed code computes a product of two arrays
%   on its own and the rest in one loop), and real scalar powers.
F = reshape(1:6, 2, 3) / 7;
E = [1; -2; 0.5];
B = [0.5, 1; 2, -1; 0.25, 3];
yv = [0.25; -1.5];
out = {};
for k = 1:n
    yv = yv + F * B(:, 1 + mod(k, 2)) .* (0.1 * k);
    out{end + 1} = yv; %#ok<*AGROW>
end
out{end + 1} = (F * E) ./ max(max(abs(yv), abs(yv - 1)), 0.1);
out{end + 1} = 1 - E' * E;
out{end + 1} = E' * E - 1;
s1 = F(1:1);
out{end + 1} = 2 + s1 * E;
out{end + 1} = 2 + E * s1;
out{end + 1} = F * B * yv + yv;
out{end + 1} = abs(zeros(2, 0) * zeros(0, 3)) + 1;
out{end + 1} = size(zeros(0, 2) * zeros(2, 3) + 1);
try
    out{end + 1} = 1 + F * F;
catch me
    out{end + 1} = me.identifier;
end
try
    out{end + 1} = yv + F * E(1:2);
catch me
    out{end + 1} = me.identifier;
end
C = [1 + 2i, 0; -1, 1i];
out{end + 1} = C * [1; 1i] + 1;
out{end + 1} = F * true(3, 1) + 1;
G = F * ['a'; 'b'; 'c'] - 1;
out{end + 1} = G;
% division by an array: the matrix division
out{end + 1} = 1 + [2, 4] / [1, 2; 3, 4];
out{end + 1} = 1 + yv' / 2;
% norm of vectors (read in place)
out{end + 1} = norm(yv) + norm(yv, 1) + norm(yv, inf) + norm(yv', -inf) + norm(yv, 3);
out{end + 1} = norm([3 + 4i, 1]) + norm(zeros(1, 0)) + norm([NaN, 1]) + norm([Inf, 1], 1);
out{end + 1} = norm(yv, 'fro');
% real scalar powers
p = [2, 0.5, -1, 1/3, 0, NaN, Inf, -Inf];
q = [-8, -1, 0, 2, -0, NaN, Inf, -2.5];
r = zeros(numel(q), numel(p));
z = cell(1, 0);
for i = 1:numel(q)
    for j = 1:numel(p)
        v = q(i) ^ p(j);
        if isreal(v)
            r(i, j) = v;
        else
            z{end + 1} = v;
        end
    end
end
out{end + 1} = r;
out{end + 1} = z;
w = q(2) .^ p(2);
out{end + 1} = w;
end
