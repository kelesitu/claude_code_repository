function f = b_param(x, p)
% objective with parameters in a struct
f = sum((x - p.c).^2 .* p.w) + p.mu * norm(x, 1);
end
