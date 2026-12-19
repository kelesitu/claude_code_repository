function f = b_cfresp(A, B, C, w)
% frequency response by complex solves, C (jwI - A)^-1 B
n = size(A, 1);
f = 0;
for k = 1:numel(w)
    h = C * ((1i * w(k) * eye(n) - A) \ B);
    f = max(f, abs(h));
end
end
