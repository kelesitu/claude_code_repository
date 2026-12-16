# Mathematics – code generation tests

Test functions for MATLAB Coder, one or more per topic of MATLAB's
*Mathematics* section. Functions whose code-generation support in R2019b is
uncertain sit in files of their own, so that a failure there does not stop
the other tests.

| File | Topic |
|---|---|
| `km_aritmetik.m` | Elementary Math: arithmetic (sum/prod/cumsum/diff/movsum, dot/cross), rounding and remainders, discrete math (factor, gcd/lcm, primes, nchoosek, perms), Cartesian coordinate conversion, constants and test matrices |
| `km_trig.m` | Elementary Math: trigonometry (radians, degrees, hyperbolic), exponents and logarithms, complex numbers (with branch cuts) |
| `km_ozel.m` | Elementary Math: special functions (gamma, beta, incomplete and inverse forms, error functions, expint, legendre, ellipke/ellipj) |
| `km_bessel.m` | Elementary Math: Bessel and Airy functions |
| `km_polinom.m` | Elementary Math: polynomials (polyval/polyvalm, roots, poly, conv/deconv, polyder/polyint, polyfit, residue) |
| `km_lineer.m` | Linear Algebra: linear equations (square, least squares, underdetermined, triangular), inverse/pseudoinverse, matrix functions (expm, logm, sqrtm, mpower), rank/null/orth, norms, condition, structure tests |
| `km_ayristir.m` | Linear Algebra: LU, QR (with and without pivoting, economy), Cholesky, symmetric/nonsymmetric/Hermitian eigenvalues, SVD, Schur, Hessenberg |
| `km_ozdeger.m` | Linear Algebra: generalized eigenvalues, left eigenvectors, `'nobalance'`, balance, QZ |
| `km_rasgele.m` | Random Number Generation: rng with twister, v5uniform, v5normal, v4 and default; rand, randn, randi, randperm, class arguments |
| `km_ara1.m` | Interpolation 1-D: interp1 (all methods, extrapolation, matrix data), spline, pchip, makima, ppval, mkpp/unmkpp |
| `km_ara2.m` | Interpolation of gridded data: interp2, interpn, interp3 |
| `km_optim.m` | Optimization: fzero, fminbnd, fminsearch, lsqnonneg, optimset |
| `km_integral.m` | Numerical Integration: integral (infinite limits, tolerances, waypoints, array-valued, complex), integral2, integral3, quadgk, trapz, cumtrapz |
| `km_ode.m` | Differential Equations: ode45, ode23, odeset (output at given times, solver steps, backwards in time) |
| `km_fourier.m` | Fourier Analysis and Filtering: fft/ifft/fft2/fftn, fftshift, nextpow2, filter (initial and final conditions), filter2, conv/conv2/convn, deconv |
| `km_seyrek.m` | Sparse Matrices: creation, queries, arithmetic, indexing, reductions (outputs returned as full matrices) |
| `km_seyrek_coz.m` | Sparse Matrices: linear equations with sparse matrices |
| `km_ek.m` | Functions added from the R2019b code-generation list: acotd/acscd/asecd, rat, interp1q, normest, planerot, subspace, rsf2csf, gradient, del2, lscov, cholupdate, qrupdate, polyeig, matchpairs |

`km_girdiler.m` holds the input sets (including NaN/Inf and edge values);
the input types used for code generation are in `km_uret.m`. Inputs are
variable size, so the generated C code covers the general (dynamic memory,
emxArray) paths.

## Run (MATLAB + MATLAB Coder, R2019b or later)

```matlab
cd matlab/code_generation/matematik
km_uret
```

Produces `out/km_matematik_paket.zip`. It contains the `.c/.h` files of each
function, `km_matematik_ref.mat` (MATLAB results; a case that errors in
MATLAB is recorded with its error) and, if a function fails code
generation, `km_hatalar.txt`. Upload the zip to
`matlab/code_generation/matematik/out/`.

To regenerate only some functions after a change, e.g.

```matlab
km_uret('', {'ode', 'seyrek_coz'})
```

The other functions' results and generated files are kept, and the zip again
holds everything generated so far.

Sparse solvers (`km_seyrek_coz`) call CXSparse, whose sources MATLAB Coder
does not write into the codegen folder; `km_uret` copies them in with
`packNGo` so each folder builds on its own.

Check the generated C against the MATLAB results (Linux, gcc):

```
python3 tests/py/kg_coder_check.py --zip matlab/code_generation/matematik/out/km_matematik_paket.zip --ref km_matematik_ref.mat --prefix km_
```

## Calls MATLAB Coder R2019b does not accept

The first codegen round rejected these, so they were taken out of the
`km_*.m` files: `round(x,n)`, `perms`, `magic(n)` with a variable `n`,
`legendre`, `ellipj`, `bessely`, `besselk`, `besselh`, `residue`, `logm`,
a real matrix to a non-integer power, `issymmetric(A,tol)`, `hess`,
`qz`, `eig(...,'chol')`, `eig(...,'nobalance')`, `[V,D,W] = eig(A)`, `balance`,
`rng(...,'v5uniform')`, `interp1` 'cubic'/'makima', `makima`, the
`pp.pieces` and `pp.order` fields, `interp2` 'makima', `interpn` 'cubic'/'spline',
`integral`, `integral2`, `integral3`, `odeset` with non-constant values,
`ifft(...,'symmetric')`, and sparse `/`, `.^` and `norm`.

The MATLAB results of these calls (from the first round, before they were
removed) are kept in `ref/km_matematik_ref_tam.mat`. They are used only to
check the C runtime, not Coder output.
