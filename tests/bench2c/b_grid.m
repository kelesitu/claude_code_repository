function f = b_grid(x)
% grids and sums along dimensions
w = logspace(-1, 1, numel(x));
[A, B] = meshgrid(x, w);
G = A .* B + 1;
f = sum(sum(G, 1)) + max(sum(G, 2));
end
