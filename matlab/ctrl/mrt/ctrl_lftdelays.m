function [A, B, C, D, E, tau, Ti, To, nwr, nzr] = ctrl_lftdelays(s)
%CTRL_LFTDELAYS  (mrt) LFT data with delay blocks (type 5) -> the model
%   MATLAB makes of it (matlab/ctrl/ctrl_unpack.m, unpack_dlft): H with
%   the I/O order [u; w_R; w_D], [y; z_R; z_D] (R: the other blocks, their
%   offsets folded back into H; D: the delay blocks), internal delays tau
%   of the last channels, and the delays that only delay one input or
%   output pulled out as InputDelay Ti / OutputDelay To.
%   nwr / nzr: number of channels of the other blocks.
%
%   ctrl_unpack (ss results of LFT operations on delayed models) and
%   ctrl_oget (InputDelay, OutputDelay, InternalDelay of genss / uss) use
%   it. Part of the Control glue (mrt_ctrlglue.c).

types = arrayfun(@(q) s.blk(s.occ(q)).type, 1:numel(s.occ));
nocc = numel(s.occ);
[p, m] = size(s.M.D);
NW = 0;
NZ = 0;
for q = 1:nocc
    b = s.blk(s.occ(q));
    NW = NW + b.ny;
    NZ = NZ + b.nu;
end
nu = m - NW;
ny = p - NZ;
wi = cell(1, nocc);
zi = cell(1, nocc);
cw = nu;
cz = ny;
for q = 1:nocc
    b = s.blk(s.occ(q));
    wi{q} = cw + (1:b.ny);
    zi{q} = cz + (1:b.nu);
    cw = cw + b.ny;
    cz = cz + b.nu;
end
R = find(types ~= 5);
Dq = find(types == 5);
wR = [wi{R}];
zR = [zi{R}];
wD = [wi{Dq}];
zD = [zi{Dq}];
tau = zeros(numel(Dq), 1);
for k = 1:numel(Dq)
    tau(k) = s.blk(s.occ(Dq(k))).value;
end
% offsets of the other blocks folded back into M (as in unpack_lft)
O = zeros(0, 0);
for k = 1:numel(R)
    b = s.blk(s.occ(R(k)));
    if isempty(b.offset)
        O = blkdiag(O, zeros(b.ny, b.nu));
    else
        O = blkdiag(O, b.offset);
    end
end
nwr = numel(wR);
nzr = numel(zR);
A = s.M.A;
B = s.M.B(:, [1:nu, wD, wR]);
C = s.M.C([1:ny, zD, zR], :);
D = s.M.D([1:ny, zD, zR], [1:nu, wD, wR]);
E = s.M.E;
if any(O(:) ~= 0)
    % w_R = w' - O z_R: [B; D] columns of w_R act through -O on the z_R rows
    nd = numel(wD);
    iw = nu + nd + (1:nwr);
    iz = ny + nd + (1:nzr);
    G = eye(nzr) + D(iz, iw) * O;
    if rcond(G) < eps
        error('ctrl:arg', 'algebraic loop in the block offsets');
    end
    % z_R = G \ (C_z x + D_z,rest v + D_z,w w'),  w = w' - O z_R
    Cz = G \ C(iz, :);
    Dz = G \ D(iz, :);
    Bw = B(:, iw);
    Dw = D(:, iw);
    B = B - Bw * O * Dz;
    A = A - Bw * O * Cz;
    Cn = C - Dw * O * Cz;
    Dn = D - Dw * O * Dz;
    C = Cn;
    D = Dn;
    C(iz, :) = Cz;
    D(iz, :) = Dz;
end
% order [u; w_R; w_D], [y; z_R; z_D]
nd = numel(wD);
ci = [1:nu, nu + nd + (1:nwr), nu + (1:nd)];
ri = [1:ny, ny + nd + (1:nzr), ny + (1:nd)];
B = B(:, ci);
C = C(ri, :);
D = D(ri, ci);
[A, B, C, D, E, tau, Ti, To] = pull_io(A, B, C, D, E, tau);
end

% ---- as in matlab/ctrl/ctrl_unpack.m ------------------------------------
function [A, B, C, D, E, tau, Ti, To] = pull_io(A, B, C, D, E, tau)
% delay channels (the last numel(tau) I/O) that only delay one external
% output (y_i = w_k, w_k nowhere else) or one external input (z_k = u_j,
% u_j nowhere else) become OutputDelay / InputDelay
nt = numel(tau);
ni = size(D, 2) - nt;
no = size(D, 1) - nt;
Ti = zeros(ni, 1);
To = zeros(no, 1);
k = 1;
while k <= numel(tau)
    nt = numel(tau);
    wk = ni + k;
    zk = no + k;
    done = false;
    col = [B(:, wk); D(:, wk)];
    nzc = find(col ~= 0);
    if numel(nzc) == 1 && nzc > size(B, 1) && nzc - size(B, 1) <= no && col(nzc) == 1
        i = nzc - size(B, 1);
        row = [C(i, :), D(i, :)];
        if nnz(row) == 1
            % y_i = delay(z_k)
            To(i) = To(i) + tau(k);
            C(i, :) = C(zk, :);
            D(i, :) = D(zk, :);
            done = true;
        end
    end
    if ~done
        row = [C(zk, :), D(zk, :)];
        nzr = find(row ~= 0);
        nx = size(A, 1);
        if numel(nzr) == 1 && nzr > nx && nzr - nx <= ni && row(nzr) == 1
            j = nzr - nx;
            col = [B(:, j); D(:, j)];
            if nnz(col) == 1
                % z_k = u_j: u_j delayed enters where w_k did
                Ti(j) = Ti(j) + tau(k);
                B(:, j) = B(:, wk);
                D(:, j) = D(:, wk);
                done = true;
            end
        end
    end
    if done
        keepc = [1:wk - 1, wk + 1:ni + nt];
        keepr = [1:zk - 1, zk + 1:no + nt];
        B = B(:, keepc);
        C = C(keepr, :);
        D = D(keepr, keepc);
        tau(k) = [];
    else
        k = k + 1;
    end
end
end
