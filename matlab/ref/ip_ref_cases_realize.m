function cases = ip_ref_cases_realize()
%IP_REF_CASES_REALIZE  Targeted cases for MATLAB's state-space
%   realization of tf and zpk models (row/column grouping in MIMO tf,
%   pole ordering and second-order sections in zpk), and for the reverse
%   conversions ss -> tf / zpk.
rng(1010, 'twister');
L = {};
for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    L = ip_ref_section(L, ['realize/tf_mimo/' tag], @() sec_tf_mimo(Ts, tag));
    L = ip_ref_section(L, ['realize/zpk_siso/' tag], @() sec_zpk_siso(Ts, tag));
    L = ip_ref_section(L, ['realize/zpk_mimo/' tag], @() sec_zpk_mimo(Ts, tag));
    L = ip_ref_section(L, ['realize/reverse/' tag], @() sec_reverse(Ts, tag));
end
cases = [L{:}];
end

% ------------------------------------------------------------------------
function L = sec_tf_mimo(Ts, tag)
L = {};
d1 = stab(2, Ts); d2 = stab(2, Ts); d3 = stab(1, Ts);
nums = @() randn(1, 2);
cfg = { ...
    'row_common_1x2',   {nums(), nums()},             {d1, d1}; ...
    'col_common_2x1',   {nums(); nums()},             {d1; d1}; ...
    'row_mixed_1x3',    {nums(), nums(), nums()},     {d1, d1, d2}; ...
    'rows_shared_2x3',  {nums(), nums(), nums(); nums(), nums(), nums()}, {d1, d1, d1; d2, d2, d2}; ...
    'cols_shared_3x2',  {nums(), nums(); nums(), nums(); nums(), nums()}, {d1, d2; d1, d2; d1, d2}; ...
    'divides_2x2',      {nums(), nums(); nums(), nums()}, {d3, conv(d3, d1); d1, d2}; ...
    'all_common_2x3',   {nums(), nums(), nums(); nums(), nums(), nums()}, {d1, d1, d1; d1, d1, d1}};
for i = 1:size(cfg, 1)
    G = mk(cfg{i, 2}, cfg{i, 3}, Ts);
    L{end+1} = ip_ref_eval(sprintf('realize/tf2ss/%s/%s', cfg{i, 1}, tag), 'ss', {G}); %#ok<*AGROW>
end
% nearly identical denominators (grouping uses exact equality or a tolerance?)
for e = [0 1e-15 1e-12 1e-8]
    dd = d1; dd(end) = dd(end) * (1 + e);
    G = mk({1, 2}, {d1, dd}, Ts);
    L{end+1} = ip_ref_eval(sprintf('realize/tf2ss/near_common_%g/%s', e, tag), 'ss', {G});
    G = mk({1; 2}, {d1; dd}, Ts);
    L{end+1} = ip_ref_eval(sprintf('realize/tf2ss/near_common_col_%g/%s', e, tag), 'ss', {G});
end
% non-monic but proportional denominators
G = mk({1; 2}, {d1; 3 * d1}, Ts);
L{end+1} = ip_ref_eval(['realize/tf2ss/proportional_dens/' tag], 'ss', {G});
% zero numerator entry and static entries
G = mk({0, [1 2]; 3, 1}, {d1, d1; 1, d2}, Ts);
L{end+1} = ip_ref_eval(['realize/tf2ss/zero_and_static/' tag], 'ss', {G});
end

% ------------------------------------------------------------------------
function L = sec_zpk_siso(Ts, tag)
L = {};
if Ts == 0
    pr = [-0.5, -2, -7];  pc = [-1+2i, -1-2i];  pc2 = [-0.3+5i, -0.3-5i];
    zr = [-3, 1.5];       zc = [-2+1i, -2-1i];
else
    pr = [0.5, -0.2, 0.9]; pc = [0.3+0.6i, 0.3-0.6i]; pc2 = [-0.5+0.4i, -0.5-0.4i];
    zr = [0.7, -0.6];      zc = [0.1+0.8i, 0.1-0.8i];
end
cfg = { ...
    'real3_noz',     [],          pr; ...
    'real3_rev',     [],          fliplr(pr); ...
    'real3_z1',      zr(1),       pr; ...
    'real3_z2',      zr,          pr; ...
    'cplx_noz',      [],          pc; ...
    'cplx_zc',       zc,          pc; ...
    'cplx_zr1',      zr(1),       pc; ...
    'mixed_noz',     [],          [pr(1), pc]; ...
    'mixed_rev',     [],          [pc, pr(1)]; ...
    'two_pairs',     zr(1),       [pc, pc2]; ...
    'two_pairs_rev', zr(1),       [pc2, pc]; ...
    'mixed_zc',      zc,          [pr(2), pc, pr(3)]; ...
    'repeated',      [],          [pr(1), pr(1), pr(1)]; ...
    'pole_at_0',     zr(1),       [0, pr(2)]; ...
    'biproper',      [zr, zc],    [pr(1:2), pc]; ...
    'conj_unsorted', [],          [conj(pc(1)), pr(2), pc(1)]};
for i = 1:size(cfg, 1)
    for k = [1.5, -0.25]
        H = mkz(cfg{i, 2}, cfg{i, 3}, k, Ts);
        L{end+1} = ip_ref_eval(sprintf('realize/zpk2ss/%s_k%g/%s', cfg{i, 1}, k, tag), 'ss', {H});
    end
end
H = mkz(zr(1), pr, 0, Ts);
L{end+1} = ip_ref_eval(['realize/zpk2ss/zero_gain/' tag], 'ss', {H});
H = mkz([zr, zc(1), zc(2), 0], [pr(1), pc], 2, Ts);
L{end+1} = ip_ref_eval(['realize/zpk2ss/improper/' tag], 'ss', {H});
for np = [4 6]
    H = ip_ref_rzpk(1, 1, np, np - 2, Ts);
    L{end+1} = ip_ref_eval(sprintf('realize/zpk2ss/random_np%d/%s', np, tag), 'ss', {H});
end
end

% ------------------------------------------------------------------------
function L = sec_zpk_mimo(Ts, tag)
L = {};
P1 = ip_ref_rroots(2, Ts); P2 = ip_ref_rroots(3, Ts);
Z = {[], 0.3; -0.2, []};
cfg = { ...
    'col_shared_2x1', {P1; P1}; ...
    'row_shared_1x2', {P1, P1}; ...
    'distinct_2x2',   {P1, P2; P2, P1}; ...
    'col_shared_2x2', {P1, P2; P1, P2}};
for i = 1:size(cfg, 1)
    P = cfg{i, 2};
    z = Z(1:size(P, 1), 1:size(P, 2));
    k = randn(size(P));
    if Ts == 0
        H = zpk(z, P, k);
    else
        H = zpk(z, P, k, Ts);
    end
    L{end+1} = ip_ref_eval(sprintf('realize/zpk2ss/%s/%s', cfg{i, 1}, tag), 'ss', {H});
end
end

% ------------------------------------------------------------------------
function L = sec_reverse(Ts, tag)
L = {};
for d = [1 1 1; 3 1 1; 4 1 1; 3 2 1; 3 1 2]'
    S = ip_ref_rss(d(1), d(2), d(3), Ts);
    L{end+1} = ip_ref_eval(sprintf('realize/ss2tf/nx%d_%dx%d/%s', d, tag), 'tf', {S});
    L{end+1} = ip_ref_eval(sprintf('realize/ss2zpk/nx%d_%dx%d/%s', d, tag), 'zpk', {S});
end
% structurally non-minimal: does tf()/zpk() drop structurally decoupled states?
[A, B, C, D] = ip_ref_rabcd(4, 1, 1, Ts);
A(3:4, 1:2) = 0; A(1:2, 3:4) = 0; B(3:4) = 0;
S = ss(A, B, C, D, Ts);
L{end+1} = ip_ref_eval(['realize/ss2tf/struct_decoupled/' tag], 'tf', {S});
L{end+1} = ip_ref_eval(['realize/ss2zpk/struct_decoupled/' tag], 'zpk', {S});
% D = 0 and relative degree 3 (C*B = 0, C*A*B = 0)
[A, B] = ip_ref_rabcd(3, 1, 1, Ts);
C = null([B, A * B].').';
S = ss(A, B, C, 0, Ts);
L{end+1} = ip_ref_eval(['realize/ss2tf/reldeg/' tag], 'tf', {S});
L{end+1} = ip_ref_eval(['realize/ss2zpk/reldeg/' tag], 'zpk', {S});
% tf <-> zpk round trips
G = ip_ref_rtf(1, 1, 4, Ts, struct('monic', false));
L{end+1} = ip_ref_eval(['realize/tf2zpk/deg4/' tag], 'zpk', {G});
H = ip_ref_rzpk(1, 1, 4, 3, Ts);
L{end+1} = ip_ref_eval(['realize/zpk2tf/deg4/' tag], 'tf', {H});
end

% ------------------------------------------------------------------------
function d = stab(n, Ts)
d = real(poly(ip_ref_rroots(n, Ts)));
end

function G = mk(num, den, Ts)
if Ts == 0
    G = tf(num, den);
else
    G = tf(num, den, Ts);
end
end

function H = mkz(z, p, k, Ts)
if Ts == 0
    H = zpk(z, p, k);
else
    H = zpk(z, p, k, Ts);
end
end
