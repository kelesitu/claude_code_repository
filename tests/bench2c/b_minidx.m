function f = b_minidx(x, t)
% min/max with indices
[m, k] = min(abs(x - t));
[M, K] = max(x);
f = m + k + M + K;
end
