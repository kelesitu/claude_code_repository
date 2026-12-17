function [M, uR, uC] = ipcl_matchpairs(Cost, costUnmatched, goal)
%IPCL_MATCHPAIRS  Linear assignment with unmatched rows and columns (mrt
%   library): pairs (row, column) of least total cost, where leaving a row
%   or a column unmatched costs costUnmatched; goal 'max' maximizes.
%   M is sorted by column; uR, uC are the unmatched rows and columns.
%   matchpairs is a C builtin of mrt (mrt_matchpairs.c) with the same
%   steps; it runs this file for the inputs it does not take (a cost that
%   is not a real double matrix or is empty, an unmatched cost that is not
%   a finite real double scalar, a goal that is not 'min' or 'max' as a
%   char row, a bound for forbidden pairs that is not finite).
if nargin < 3
    goal = 'min';
end
if ~ismatrix(Cost) || ~isreal(Cost) || ~isfloat(Cost)
    error('MATLAB:matchpairs:InvalidCost', 'Cost must be a real matrix of floating-point numbers.');
end
if ~isscalar(costUnmatched) || ~isreal(costUnmatched) || isnan(costUnmatched)
    error('MATLAB:matchpairs:InvalidCostUnmatched', 'costUnmatched must be a real scalar that is not NaN.');
end
if strcmpi(goal, 'max')
    Cost = -Cost;
    costUnmatched = -costUnmatched;
elseif ~strcmpi(goal, 'min')
    error('MATLAB:matchpairs:InvalidGoal', 'Goal must be ''min'' or ''max''.');
end
Cost(isnan(Cost)) = Inf;
[m, n] = size(Cost);
N = m + n;
fin = isfinite(Cost);
big = 2 * (sum(abs(Cost(fin))) + abs(costUnmatched) * N) + 1;
% (m+n)-by-(n+m): [Cost, unmatched rows; unmatched columns, 0]
K = big * ones(N, N);
Kc = Cost;
Kc(~fin) = big;                % not allowed
K(1:m, 1:n) = Kc;
for i = 1:m
    K(i, n + i) = costUnmatched;
end
for j = 1:n
    K(m + j, j) = costUnmatched;
end
K(m + 1:N, n + 1:N) = 0;
col = hungarian(K);
M = zeros(0, 2);
for i = 1:m
    j = col(i);
    if j <= n && fin(i, j) && K(i, j) < big
        M(end + 1, :) = [i j]; %#ok<AGROW>
    end
end
if ~isempty(M)
    [~, o] = sort(M(:, 2));
    M = M(o, :);
end
uR = setdiff((1:m)', M(:, 1));
uC = setdiff((1:n)', M(:, 2));
end

function col = hungarian(K)
% minimum-cost perfect assignment of a square matrix (shortest augmenting
% paths with potentials); col(i) is the column of row i
N = size(K, 1);
u = zeros(1, N + 1);
v = zeros(1, N + 1);
p = zeros(1, N + 1);          % p(j+1): row matched to column j (0: none)
way = zeros(1, N + 1);
for i = 1:N
    p(1) = i;
    j0 = 1;
    minv = Inf(1, N + 1);
    used = false(1, N + 1);
    while true
        used(j0) = true;
        i0 = p(j0);
        delta = Inf;
        j1 = 0;
        for j = 2:N + 1
            if ~used(j)
                cur = K(i0, j - 1) - u(i0 + 1) - v(j);
                if cur < minv(j)
                    minv(j) = cur;
                    way(j) = j0;
                end
                if minv(j) < delta
                    delta = minv(j);
                    j1 = j;
                end
            end
        end
        for j = 1:N + 1
            if used(j)
                u(p(j) + 1) = u(p(j) + 1) + delta;
                v(j) = v(j) - delta;
            else
                minv(j) = minv(j) - delta;
            end
        end
        j0 = j1;
        if p(j0) == 0
            break;
        end
    end
    while true
        j1 = way(j0);
        p(j0) = p(j1);
        j0 = j1;
        if j0 == 1
            break;
        end
    end
end
col = zeros(N, 1);
for j = 2:N + 1
    if p(j) > 0
        col(p(j)) = j - 1;
    end
end
end
