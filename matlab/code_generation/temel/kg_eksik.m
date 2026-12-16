function o = kg_eksik(x, A) %#codegen
%KG_EKSIK  Code-generation test: Language Fundamentals > Data Types and
%   Matrices and Arrays functions added from the R2019b code-generation
%   list: missing data (ismissing, standardizeMissing, rmmissing,
%   fillmissing), discretize, flipdim, freqspace, issortedrows, shiftdim,
%   isenum.
%   x : double row vector (variable length, may hold NaN)
%   A : double matrix (variable size, may hold NaN)

% --- missing data -------------------------------------------------------
o.ismissing   = ismissing(x);
o.ismissing_i = ismissing(x, [0 NaN]);
o.ismiss_ch   = ismissing('a b ');
o.ismiss_c    = ismissing({'x', '', 'y'});
o.std_miss    = standardizeMissing(x, 0);
[B, tf] = rmmissing(x);
o.rmmissing   = B;
o.rmmissing_tf = tf;
o.rmmiss_A    = rmmissing(A);
o.rmmiss_A2   = rmmissing(A, 2);
o.fill_const  = fillmissing(x, 'constant', -1);
o.fill_prev   = fillmissing(x, 'previous');
o.fill_next   = fillmissing(x, 'next');
o.fill_near   = fillmissing(x, 'nearest');
o.fill_lin    = fillmissing(x, 'linear');
o.fill_lin_n  = fillmissing(x, 'linear', 'EndValues', 'none');
o.fill_lin_c  = fillmissing(x, 'linear', 'EndValues', 0);
o.fill_spl    = fillmissing(x, 'spline');
o.fill_pchip  = fillmissing(x, 'pchip');
o.fill_mmean  = fillmissing(x, 'movmean', 3);
[F, tf] = fillmissing(A, 'previous');
o.fill_A      = F;
o.fill_A_tf   = tf;
o.fill_A2     = fillmissing(A, 'linear', 2);

% --- bins ---------------------------------------------------------------
y = x(~isnan(x));
o.discretize  = discretize(x, [-10 -1 0 1 2.5 10]);
o.discretize_r = discretize(x, [-10 -1 0 1 2.5 10], 'IncludedEdge', 'right');
o.discretize_v = discretize(x, [-10 0 10], [5 7]);
o.discretize_n = discretize(y, 4);

% --- matrices and arrays ------------------------------------------------------
o.flipdim1    = flipdim(A, 1);
o.flipdim2    = flipdim(A, 2);
o.freqspace   = freqspace(5);
o.freqspace_w = freqspace(4, 'whole');
[f1, f2] = freqspace([3 4]);
o.freqspace_2 = [f1, f2];
[f1, f2] = freqspace(3, 'meshgrid');
o.freqspace_m = [f1; f2];
o.issortedrows = issortedrows(A);
o.issortedrows_s = issortedrows(sortrows(A));
o.issortedrows_d = issortedrows(sortrows(A, -2), -2);
B3 = reshape(A, [1, 1, size(A)]);
[S, n] = shiftdim(B3);
o.shiftdim    = S;
o.shiftdim_n  = n;
o.shiftdim_1  = size(shiftdim(A, 1));
o.shiftdim_m  = size(shiftdim(x, -1));
o.isenum      = isenum(x);
end
