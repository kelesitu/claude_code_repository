function f = b_resid(A, x, b)
% least-squares residual
r = A * x - b;
f = r' * r;
end
