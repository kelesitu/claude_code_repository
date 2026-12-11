function o = kg_matris(A, v, n) %#codegen
%KG_MATRIS  Code-generation test: Language Fundamentals > Matrices and Arrays.
%   A : double matrix (variable size), v : double row vector (variable
%   length, at least 2 elements), n : positive integer-valued double scalar.
%   Every result goes into a field of the struct o.

% --- creation -----------------------------------------------------------
o.zeros_nn   = zeros(n, n + 1);
o.ones_i16   = ones(2, n, 'int16');
o.eye_n      = eye(n);
o.eye_rect   = eye(n, 2);
o.true_2n    = true(2, n);
o.false_n1   = false(n, 1);
o.lin        = linspace(-1, 2, n + 2);
o.lin_dec    = linspace(5, 1, 5);
o.logsp      = logspace(0, 2, n);
o.colon_a    = 1:n;
o.colon_b    = 10:-3:1;
o.colon_c    = 0:0.25:1;
e            = 5:1;                       % empty 1x0
o.colon_e    = e;
o.repmat_v   = repmat(v, 2, n);
o.repmat_s   = repmat(7, 2, 3);
o.repelem_v  = repelem(v, 2);
o.repelem_A  = repelem(A, 2, 1);
o.cat1       = cat(1, A, A);
o.cat2       = cat(2, A, 2 * A);
o.horz       = [v, n, v];
o.vert       = [A; zeros(1, size(A, 2))];
o.diag_v     = diag(v);
o.diag_v1    = diag(v, 1);
o.diag_A     = diag(A);
o.diag_Am1   = diag(A, -1);
o.tril_A     = tril(A);
o.tril_A1    = tril(A, -1);
o.triu_A     = triu(A);
o.triu_A1    = triu(A, 1);
o.kron_A     = kron(A, [1 -1]);
o.blkdiag_A  = blkdiag(A, n, [1 2; 3 4]);
[X, Y] = meshgrid(v, 1:3);
o.mesh_X = X;
o.mesh_Y = Y;
[X2, Y2] = ndgrid(1:3, v);
o.ndg_X = X2;
o.ndg_Y = Y2;

% --- size and shape queries ---------------------------------------------
o.size_A     = size(A);
o.size_A1    = size(A, 1);
o.size_A2    = size(A, 2);
[szr, szc] = size(A);
o.sz_rc     = [szr, szc];
o.length_A   = length(A);
o.numel_A    = numel(A);
o.ndims_A    = ndims(A);
o.is_flags   = [isempty(A), isscalar(A), isvector(v), isrow(v), iscolumn(v), ...
                ismatrix(A), isempty(e), isscalar(n), isrow(A)];
o.isequal_1  = isequal(A, A);
o.isequal_2  = isequal(A, A + 1);
o.isequal_3  = isequal(v, v, v);

% --- reshaping and rearranging ------------------------------------------
o.reshape_c  = reshape(A, numel(A), 1);
o.reshape_r  = reshape(A, 1, []);
o.transp     = A.';
o.ctransp    = A';
o.fliplr_A   = fliplr(A);
o.flipud_A   = flipud(A);
o.flip_v     = flip(v);
o.flip_A2    = flip(A, 2);
o.rot90_1    = rot90(A);
o.rot90_2    = rot90(A, 2);
o.rot90_m1   = rot90(A, -1);
o.circ_v     = circshift(v, 2);
o.circ_vm    = circshift(v, -1);
o.circ_A     = circshift(A, [1 -1]);
o.circ_A2    = circshift(A, 1, 2);
A3           = cat(3, A, -A);
o.size_A3    = size(A3);
P3           = permute(A3, [3 1 2]);
o.perm_A3    = P3;
o.iperm_A3   = ipermute(P3, [3 1 2]);
o.squeeze_1  = squeeze(A3(1, 1, :));
sv           = sort(v);
o.sort_v     = sv;
[sd, sdi]    = sort(v, 'descend');
o.sort_vd    = sd;
o.sort_vdi   = sdi;
[sA, sAi]    = sort(A, 2);
o.sort_A     = sA;
o.sort_Ai    = sAi;
o.sort_nan   = sort([3 NaN 1 -Inf 2 NaN]);
o.sort_nand  = sort([3 NaN 1 -Inf 2 NaN], 'descend');
o.sortrows_A = sortrows(A);
o.sortrows_2 = sortrows(A, -2);
[sr, sri]    = sortrows(A, [2 -1]);
o.sortrows_3 = sr;
o.sortrows_3i = sri;
o.issorted_1 = issorted(sv);
o.issorted_2 = issorted(v);

% --- indexing -----------------------------------------------------------
o.idx_end    = v(end);
o.idx_endm1  = v(end - 1);
o.idx_lin    = A(end);
o.idx_rng    = A(1:end, 1);
o.idx_row    = A(1, :);
o.idx_all    = A(:);
o.idx_log    = v(v > 0);
o.idx_logA   = A(A < 1);
o.find_v     = find(v > 0);
o.find_v1    = find(v > 0, 1);
o.find_vl    = find(v > 0, 1, 'last');
[fr, fc]     = find(A > 1);
o.find_r     = fr;
o.find_c     = fc;
[fr2, fc2, fv] = find(A .* (A > 1));
o.find_r2    = fr2;
o.find_c2    = fc2;
o.find_val   = fv;
o.nnz_A      = nnz(A);
o.s2i        = sub2ind(size(A), [1 size(A, 1)], [1 size(A, 2)]);
[ir, ic]     = ind2sub(size(A), [1 numel(A)]);
o.i2s_r      = ir;
o.i2s_c      = ic;
w = v;
w(1) = [];                               % deletion
w(end + 1) = 100;                        % growth
w([1 2]) = [-1 -2];
o.edit_w     = w;
B = A;
B(:, 1) = [];
B(end + 1, :) = 9;
o.edit_B     = B;
C = zeros(2, 2);
coder.varsize('C');
C(3, 4) = 5;                             % growth by indexing (variable-size)
o.edit_C     = C;
D = A;
D(D < 0) = 0;
o.edit_D     = D;

% --- min / max / any / all on arrays ------------------------------------
o.max_v      = max(v);
[mA, mAi]    = max(A);
o.max_A      = mA;
o.max_Ai     = mAi;
o.max_A2     = max(A, [], 2);
o.min_A      = min(A, 0.5);
[mv, mvi]    = min(v);
o.min_v      = mv;
o.min_vi     = mvi;
o.max_nan    = max([NaN 2 NaN 5]);
o.min_nan    = min([NaN NaN]);
o.any_A      = any(A > 2);
o.all_A      = all(A > -10, 2);
o.any_v      = any(v);
end
