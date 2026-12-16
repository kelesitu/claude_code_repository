function o = km_ek(A, x, y) %#codegen
%KM_EK  Code-generation test: Mathematics functions added from the R2019b
%   code-generation list (acotd/acscd/asecd, rat, interp1q, normest,
%   planerot, subspace, rsf2csf, gradient, del2, lscov, cholupdate,
%   qrupdate, polyeig, matchpairs).
%   A : square double matrix (n x n, n >= 3)
%   x : double row vector (length >= 3, any real values)
%   y : double row vector, same length as x

n = size(A, 1);
m = numel(y);

% --- trigonometry in degrees ---------------------------------------------------
o.acotd = acotd(x);
o.acscd = acscd(x(abs(x) >= 1));
o.asecd = asecd(x(abs(x) >= 1));

% --- rational approximation -----------------------------------------------------
[N, D] = rat(x);
o.rat_n = N;
o.rat_d = D;
[N, D] = rat([pi, exp(1), sqrt(2), 0.75, -0.3, 1/3]);
o.rat_c = [N; D];
[N, D] = rat(y, 1e-2);
o.rat_tol = [N; D];

% --- interpolation, norms, rotations ----------------------------------------------
xi = linspace(0, m + 1, 9)';
o.interp1q = interp1q((1:m)', y(:), xi);
o.interp1q_m = interp1q((1:m)', [y(:), 2 * y(:)], xi);
o.normest = normest(A);
o.normest_t = normest(A, 1e-3);
[G, z] = planerot([x(1); x(2)]);
o.planerot = [G, z];
o.subspace = subspace(A(:, 1), A(:, 2:end));
o.subspace2 = subspace([1; 0; 0], [1; 1e-9; 0]);
U0 = eye(3);
T0 = [1 2 3; -2 1 4; 0 0 5];
[U1, T1] = rsf2csf(U0, T0);
o.rsf2csf_u = U1;
o.rsf2csf_t = T1;

% --- differences ------------------------------------------------------------
o.grad_y = gradient(y);
o.grad_yh = gradient(y, 0.5);
o.grad_yv = gradient(y, cumsum(abs(x) + 1));
[gx, gy] = gradient(A);
o.grad_A = [gx; gy];
[gx, gy] = gradient(A, 0.5, 2);
o.grad_Ah = [gx; gy];
o.del2_y = del2(y);
o.del2_A = del2(A);
o.del2_Ah = del2(A, 2, 3);
o.del2_y3 = del2(y(1:3));

% --- least squares with known covariance --------------------------------------
B = [ones(m, 1), (1:m)'];
o.lscov = lscov(B, y(:));
[b2, s2, mse2] = lscov(B, y(:), (1:m)');
o.lscov_w = [b2; s2; mse2];

% --- factorization updates -----------------------------------------------------
S = A' * A + eye(n);
R = chol(S);
v = A(:, 1);
R1 = cholupdate(R, v);
o.cholup = R1;
[R2, p] = cholupdate(R1, 0.5 * v, '-');
o.choldown = R2;
o.choldown_p = p;
[Q, R] = qr(A);
u = (1:n)';
w = A(n, :)';
[Q1, R1] = qrupdate(Q, R, u, w);
o.qrup_ok = norm(Q1 * R1 - (A + u * w'), 1) < 1e-12 * norm(A + u * w', 1);
o.qrup_r = abs(R1);             % unique up to row signs

% --- polynomial eigenvalues, assignment -------------------------------------------
e = polyeig(A, eye(n), 0.1 * eye(n));
o.polyeig = [sort(real(e)); sort(imag(e))];     % order-independent
e = polyeig([2 1; 1 3], eye(2));
o.polyeig1 = sort(e);
C = abs(A);
[M, uR, uC] = matchpairs(C, 10);
o.match_m = M;
o.match_ur = uR;
o.match_uc = uC;
o.match_cost = sum(C(sub2ind(size(C), M(:, 1), M(:, 2))));
[M, ~, ~] = matchpairs(C(1:2, :) + 0.01 * (1:n), 1);   % no ties (tie order is MATLAB's own)
o.match_wide = M;
[M, ~, ~] = matchpairs(C, 0, 'max');
o.match_max = M;
o.odeget = odeget(odeset('RelTol', 1e-4), 'RelTol');
o.odeget_def = odeget(odeset(), 'AbsTol', 1e-6);
o.optimget = optimget(optimset('TolX', 1e-3), 'TolX');
o.optimget_def = optimget(optimset(), 'MaxIter', 7);
o.fftw = fftw('planner');
end
