function R = ip_mu_kiyas(G, blk, w, ab13, dosya, butce)
%IP_MU_KIYAS  mussv speed and bound comparison on the same frequency
%   responses: ctrl (C), MATLAB's mussv and an AB13MD MEX (SLICOT).
%
%   R = ip_mu_kiyas(G, blk)                  w = logspace(-3, 3, 400)
%   R = ip_mu_kiyas(G, blk, w)
%   R = ip_mu_kiyas(G, blk, w, ab13)
%   R = ip_mu_kiyas(G, blk, w, ab13, dosya)  report appended to dosya
%   R = ip_mu_kiyas(G, blk, w, ab13, dosya, butce)
%       butce: time budget of AB13MD per model in seconds (default 30).
%       AB13MD runs over the frequencies in an interleaved order until the
%       budget is spent; its time is then given per frequency and
%       extrapolated to all frequencies, and its bounds are compared at
%       the frequencies it reached. Every timing is repeated (best of 3)
%       only while one run takes less than 2 s.
%
%   G may be one model (ss/tf/zpk) or a struct of models, e.g.
%   struct('Si', Si, 'So', So, 'Ti', Ti, 'To', To); blk is then applied to
%   each (ones(n, 2) when blk is [], n = size of the model).
%
%   ab13: handle returning the AB13MD upper bound of one square complex
%   matrix, called as ab13(Z, K, T) with SLICOT's block sizes K and types T
%   (1 real, 2 complex), built from blk. For SLICOT's mucomp MEX:
%       ab13 = @(Z, K, T) mucomp(Z, K, T)
%   ab13 = 'ab13md': an ab13md MEX called as
%       [~, bound, D, ~, ~] = ab13md('N', Z, nblock, itype, x)
%   (x: zeros(numel(nblock) + number of real blocks - 1, 1)).
%   Default: @mucomp when such a MEX is on the path, otherwise skipped.
%
%   Timed (each the best of 3 runs; wall clock, tic/toc):
%     AB13MD      ab13 at every frequency (upper bound only)
%     ctrl_mex    one ctrl_mex('mussv', H, blk) call on the N-page array
%                 (upper and lower bound, muinfo: what ctrl_call computes)
%     ctrl_mex/w  ctrl_mex at every frequency (per-call MEX cost)
%     ctrl_call   ctrl_call('mussv', H, blk) on the array (MATLAB wrapper)
%     MATLAB      mussv(H, blk)
%   Bounds: AB13MD's upper bound against C's (C reports ub*(1+5e-7) as
%   MATLAB does; the comparison removes that factor), C's gap ub/lb - 1,
%   MATLAB's bounds against C's. The report has timings and relative
%   differences only, no model data.

if nargin < 2
    blk = [];
end
if nargin < 3 || isempty(w)
    w = logspace(-3, 3, 400);
end
if nargin >= 4 && ischar(ab13) && strcmpi(ab13, 'ab13md')
    ab13 = @ab13md_ust;
elseif nargin < 4 || isempty(ab13)
    ab13 = [];
    if exist('mucomp', 'file') == 3
        ab13 = @(Z, K, T) mucomp(Z, K, T);
    end
end
if nargin < 6 || isempty(butce)
    butce = 30;
end
if nargin < 5 || isempty(dosya)
    here = fileparts(mfilename('fullpath'));
    dosya = fullfile(here, 'out', 'mu_kiyas.txt');
end
if isstruct(G)
    names = fieldnames(G);
    models = struct2cell(G);
else
    names = {'G'};
    models = {G};
end

L = {};
L{end+1} = sprintf('ip_mu_kiyas - %s', datestr(now, 'yyyy-mm-dd HH:MM'));
L{end+1} = sprintf('MATLAB %s, maxNumCompThreads %d, %d frekans', version, ...
    maxNumCompThreads, numel(w));
if isempty(ab13)
    L{end+1} = 'AB13MD MEX verilmedi (ab13 bos, mucomp bulunamadi): atlandi';
end
L{end+1} = sprintf('%-6s %3s | %11s %11s %11s %11s %11s | %s', 'model', 'n', ...
    'AB13MD ms', 'ctrl_mex ms', 'mex/w ms', 'ctrl_call', 'MATLAB ms', 'sinirlar');
R = struct('name', {}, 'n', {}, 't', {}, 'ub_ab', {}, 'bnds_c', {}, 'bnds_m', {});
for i = 1:numel(models)
    Gi = models{i};
    H = freqresp(Gi, w);
    n = size(H, 1);
    b = blk;
    if isempty(b)
        b = ones(n, 2);
    end
    [K, T] = slicot_blk(b);
    t = NaN(1, 5);
    note = {};

    % AB13MD at every frequency
    ub_ab = NaN(1, numel(w));
    if ~isempty(ab13)
        if size(H, 1) ~= size(H, 2) || any(b(:, 2) > 0 & b(:, 1) ~= b(:, 2))
            note{end+1} = 'AB13MD kare bloklar ister: atlandi'; %#ok<AGROW>
        else
            % interleaved order: a budget cut still covers the whole band
            ord = bitrevord(numel(w));
            nerr = 0;
            ndone = 0;
            nrun = 0;
            t(1) = best3(@() ab_all());
            if ndone < numel(w)
                t(1) = t(1) / ndone * numel(w);
                note{end+1} = sprintf('AB13MD %g s butcesinde %d/%d frekans (sure %d frekansa oranlandi, %.2f ms/frekans)', ...
                    butce, ndone, numel(w), numel(w), 1e3 * t(1) / numel(w)); %#ok<AGROW>
            end
            if nerr > 0
                note{end+1} = sprintf('AB13MD hata %d frekansta', round(nerr / nrun)); %#ok<AGROW>
            end
        end
    end

    % ctrl: one call on the pages, then one call per frequency
    c = {};
    t(2) = best3(@() mex_pages());
    t(3) = best3(@() mex_each());
    t(4) = best3(@() ctrl_call('mussv', H, b));
    Bc = reshape(c{1}, 2, []);

    % MATLAB
    Bm = NaN(2, numel(w));
    try
        bm = [];
        t(5) = best3(@() ml());
        Bm = reshape(bm, 2, []);
    catch e
        note{end+1} = ['MATLAB mussv: ' e.message]; %#ok<AGROW>
    end

    % bounds
    ubc = Bc(1, :) / (1 + 5e-7);
    s = {};
    ok = isfinite(ub_ab) & ubc > 0;
    if any(ok)
        d = ub_ab(ok) ./ ubc(ok) - 1;
        s{end+1} = sprintf('AB13MD/C-1 [%+.1e %+.1e]', min(d), max(d)); %#ok<AGROW>
    end
    pos = Bc(1, :) > 0;
    if any(pos)
        s{end+1} = sprintf('C ust/alt-1 en cok %.1e', max(Bc(1, pos) ./ Bc(2, pos) - 1)); %#ok<AGROW>
    end
    okm = all(isfinite(Bm), 1) & pos;
    if any(okm)
        du = Bm(1, okm) ./ Bc(1, okm) - 1;
        dl = Bm(2, okm) ./ Bc(2, okm) - 1;
        s{end+1} = sprintf('MATLAB/C-1 ust [%+.1e %+.1e] alt [%+.1e %+.1e]', ...
            min(du), max(du), min(dl), max(dl)); %#ok<AGROW>
        s{end+1} = sprintf('MATLAB ust/alt-1 en cok %.1e', max(Bm(1, okm) ./ Bm(2, okm) - 1)); %#ok<AGROW>
    end
    s = [s, note]; %#ok<AGROW>
    L{end+1} = sprintf('%-6s %3d | %11.2f %11.2f %11.2f %11.2f %11.2f | %s', names{i}, n, ...
        1e3 * t, strjoin(s, '; ')); %#ok<AGROW>
    R(end+1) = struct('name', names{i}, 'n', n, 't', t, 'ub_ab', ub_ab, ...
        'bnds_c', Bc, 'bnds_m', Bm); %#ok<AGROW>
end
L{end+1} = '(ctrl_call: 3-B dizi girdisi; model girdisinde MATLAB izgarasi ve frd nesneleri eklenir)';
L{end+1} = '';
txt = strjoin(L, sprintf('\n'));
fprintf('%s\n', txt);
fid = fopen(dosya, 'a');
if fid > 0
    fprintf(fid, '%s\n', txt);
    fclose(fid);
    fprintf('rapor: %s\n', dosya);
end

    function ab_all()
        nrun = nrun + 1;
        t0 = tic;
        ndone = 0;
        for k = ord
            try
                ub_ab(k) = ab13(H(:, :, k), K, T);
            catch
                ub_ab(k) = NaN;
                nerr = nerr + 1;
            end
            ndone = ndone + 1;
            if toc(t0) > butce
                break;
            end
        end
    end

    function mex_pages()
        c = ctrl_mex('mussv', H, b, '');
    end

    function mex_each()
        for k = 1:numel(w)
            ctrl_mex('mussv', H(:, :, k), b, '');
        end
    end

    function ml()
        bm = mussv(H, b);
    end
end

function t = best3(f)
% best of 3 runs; a run of 2 s or more is not repeated
t = Inf;
for r = 1:3
    t0 = tic;
    f();
    t = min(t, toc(t0));
    if t >= 2
        break;
    end
end
end

function o = bitrevord(n)
% 1:n in an interleaved order (every 2^k-th point first)
o = zeros(1, 0);
step = 2^nextpow2(n);
seen = false(1, n);
while step >= 1
    k = 1:step:n;
    k = k(~seen(k));
    o = [o, k]; %#ok<AGROW>
    seen(k) = true;
    step = step / 2;
end
end

function ub = ab13md_ust(Z, K, T)
% the ab13md MEX form [~, bound, D, ~, ~] = ab13md(fact, Z, nblock, itype, x)
x = zeros(numel(K) + sum(T == 1) - 1, 1);
[~, ub, ~, ~, ~] = ab13md('N', Z, K, T, x);
end

function [K, T] = slicot_blk(blk)
% SLICOT block sizes and types: [1 0] real scalar (T = 1), [-1 0] / [1 1]
% complex scalar (T = 2), [r c] full complex block (square: r = c)
nb = size(blk, 1);
K = zeros(nb, 1);
T = zeros(nb, 1);
for i = 1:nb
    if blk(i, 2) == 0
        K(i) = abs(blk(i, 1));
        T(i) = 1 + (blk(i, 1) < 0);
    else
        K(i) = blk(i, 1);
        T(i) = 2;
    end
end
end
