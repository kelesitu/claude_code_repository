function o = km_optim(a, b, x0) %#codegen
%KM_OPTIM  Code-generation test: Mathematics > Optimization (fzero,
%   fminbnd, fminsearch, lsqnonneg, optimset).
%   a, b : double scalars, parameters of the test functions (|a|, |b| < 5)
%   x0   : double scalar start point (|x0| < 3)

% --- fzero ---------------------------------------------------------------------
f              = @(x) x .^ 3 - a * x - b;
[z1, fz1, ef1] = fzero(f, [-10 10]);
o.fzero_int    = [z1, fz1, ef1];
[z2, fz2, ef2] = fzero(@(x) cos(x) - x / (2 + abs(a)), x0);
o.fzero_x0     = [z2, fz2, ef2];
opz            = optimset('TolX', 1e-4);
[z3, fz3, ef3] = fzero(f, [-10 10], opz);
o.fzero_tol    = [z3, fz3, ef3];
o.fzero_exact  = fzero(@(x) x - 2, [0 2]);

% --- fminbnd -------------------------------------------------------------------
g              = @(x) (x - a) .^ 2 + sin(5 * x);
[m1, fm1, em1] = fminbnd(g, -4, 4);
o.fminbnd      = [m1, fm1, em1];
opb            = optimset('TolX', 1e-10);
[m2, fm2, em2] = fminbnd(g, -4, 4, opb);
o.fminbnd_tol  = [m2, fm2, em2];
[m3, fm3, em3] = fminbnd(@(x) x .^ 2, 1, 3);
o.fminbnd_edge = [m3, fm3, em3];

% --- fminsearch ----------------------------------------------------------------
h              = @(v) (1 - v(1)) ^ 2 + (2 + abs(b)) * (v(2) - v(1) ^ 2) ^ 2;
[s1, fs1, es1] = fminsearch(h, [x0, 1]);
o.fmins_x      = s1;
o.fmins_f      = [fs1, es1];
ops            = optimset('TolX', 1e-10, 'TolFun', 1e-10, 'MaxFunEvals', 4000, 'MaxIter', 4000);
[s2, fs2, es2] = fminsearch(h, [x0, 1], ops);
o.fmins_tol_x  = s2;
o.fmins_tol_f  = [fs2, es2];
q              = @(v) sum((v - [a, b, 1]) .^ 2);
[s3, fs3, es3] = fminsearch(q, [0 0 0]);
o.fmins3_x     = s3;
o.fmins3_f     = [fs3, es3];

% --- lsqnonneg -----------------------------------------------------------------
C              = [1 a 0; 0 1 b; 1 1 1; 2 -1 0.5];
d              = [1; -2; 3; a + b];
[w, rn, res, el] = lsqnonneg(C, d);
o.lsqnn_x      = w;
o.lsqnn_r      = [rn, el];
o.lsqnn_res    = res;
opl            = optimset('TolX', 1e-8);
o.lsqnn_tol    = lsqnonneg(C, d, opl);
end
