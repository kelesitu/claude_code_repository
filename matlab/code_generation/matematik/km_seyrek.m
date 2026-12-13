function o = km_seyrek(i, j, v, m, n, x) %#codegen
%KM_SEYREK  Code-generation test: Mathematics > Sparse Matrices (creation,
%   queries, arithmetic, indexing, reductions). Results are returned as
%   full matrices together with the sparsity flags, so the generated
%   entry point needs no sparse outputs. Sparse linear solves are in
%   km_seyrek_coz.
%   i, j : row and column indices, double row vectors (same length; pairs
%          may repeat, repeated entries are summed)
%   v    : values, double row vector with the same length
%   m, n : matrix size, double scalars (m >= max(i), n >= max(j))
%   x    : double column vector with n elements

S  = sparse(i, j, v, m, n);
D  = full(S);
Sd = sparse(D .* (abs(D) > 1));              % from a dense matrix
I3 = speye(3);

% --- creation and queries ---------------------------------------------------
o.full_S     = D;
o.nnz_S      = nnz(S);
o.nzmax_S    = nzmax(S);
o.nonzeros_S = nonzeros(S);
[fi, fj, fv] = find(S);
o.find_i     = fi;
o.find_j     = fj;
o.find_v     = fv;
o.find_lin   = find(S);
o.issparse   = [issparse(S), issparse(D), issparse(full(S)), issparse(S * x)];
o.size_S     = size(S);
o.sparse_D   = full(Sd);
o.nnz_D      = nnz(Sd);
o.speye_3    = full(I3);
o.speye_mn   = full(speye(m, n));
o.spones_S   = full(spones(S));
o.sparse_mn  = full(sparse(m, n));
o.sparse_lg  = full(sparse(i, j, v > 0, m, n));
o.spalloc    = full(spalloc(2, 3, 4));

% --- arithmetic -------------------------------------------------------------
o.plus_SS    = full(S + S);
o.minus_SD   = S - D;
o.times_SS   = full(S .* S);
o.scale_S    = full(3 * S);
o.div_S      = full(S / 2);
o.mtimes_Sx  = S * x;
o.mtimes_SSt = full(S * S');
o.mtimes_DS  = D' * S;
o.transp_S   = full(S');
o.uminus_S   = full(-S);
o.abs_S      = full(abs(S));
o.power_S    = full(S .^ 2);
o.sqrt_abs   = full(sqrt(abs(S)));
o.logic_S    = full(S > 0);
o.and_S      = full(S & Sd);

% --- indexing and reshaping -------------------------------------------------
o.index_row  = full(S(1, :));
o.index_col  = full(S(:, n));
o.index_sub  = full(S(1:min(2, m), 1:min(2, n)));
o.index_lin  = full(S(2));
o.vert_cat   = full([S; S]);
o.horz_cat   = full([S, Sd]);
o.diag_S     = full(diag(S));
o.tril_S     = full(tril(S));
o.triu_S     = full(triu(S, 1));
o.reshape_S  = full(reshape(S, n, m));

% --- reductions ---------------------------------------------------------------
o.sum_S      = full(sum(S));
o.sum_S2     = full(sum(S, 2));
o.max_S      = full(max(S));
o.min_S2     = full(min(S, [], 2));
o.any_S      = full(any(S));
o.all_S      = full(all(S));
o.norm_S1    = norm(S, 1);
o.norm_Sfro  = norm(S, 'fro');
end
