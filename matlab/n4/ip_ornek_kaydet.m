function ip_ornek_kaydet(Li, Lo, Si, So, Ti, To, dosya)
%IP_ORNEK_KAYDET  Save a sample loop (Li Lo Si So Ti To) and MATLAB's
%   diskmargin / mussv results as plain numeric data for the C checks.
%
%   ip_ornek_kaydet(Li, Lo, Si, So, Ti, To)            -> ornek_sistem.mat
%   ip_ornek_kaydet(Li, Lo, Si, So, Ti, To, 'x.mat')
%
%   Saved (only structs and doubles, no LTI objects):
%     sys.<name>  : A, B, C, D, Ts of ss(<name>) (ss, tf or zpk inputs)
%     dm.<Li|Lo>.E<m1|0|p1> : [DM, MM] = diskmargin(L, E), E = -1, 0, 1
%                             (error message in .err when MATLAB errors)
%     mu.<Si|So|Ti|To>      : [bounds, muinfo] = mussv(G, blk), blk =
%                             ones(n, 2) (independent complex scalars);
%                             w, bnds (2-by-N: upper; lower), peak upper
%                             and lower bound over the grid, time (s)
%   The objective and constraint functions are not needed.

if nargin < 7 || isempty(dosya)
    dosya = 'ornek_sistem.mat';
end
G = struct('Li', Li, 'Lo', Lo, 'Si', Si, 'So', So, 'Ti', Ti, 'To', To);
names = fieldnames(G);
sys = struct();
for k = 1:numel(names)
    s = ss(G.(names{k}));
    [A, B, C, D] = ssdata(s);
    sys.(names{k}) = struct('A', A, 'B', B, 'C', C, 'D', D, 'Ts', s.Ts, ...
        'cls', class(G.(names{k})));
end

dm = struct();
Ev = [-1 0 1];
Et = {'Em1', 'E0', 'Ep1'};
for L = {'Li', 'Lo'}
    for q = 1:numel(Ev)
        r = struct('E', Ev(q), 'DM', [], 'MM', [], 'err', '', 'time', NaN);
        try
            t0 = tic;
            [DM, MM] = diskmargin(G.(L{1}), Ev(q));
            r.time = toc(t0);
            r.DM = DM;
            r.MM = MM;
        catch e
            r.err = sprintf('%s | %s', e.identifier, e.message);
        end
        dm.(L{1}).(Et{q}) = r;
    end
end

mu = struct();
for M = {'Si', 'So', 'Ti', 'To'}
    n = size(G.(M{1}), 1);
    blk = ones(n, 2);
    r = struct('blk', blk, 'w', [], 'bnds', [], 'peak_ub', NaN, 'peak_lb', NaN, ...
        'err', '', 'time', NaN);
    try
        t0 = tic;
        [bnd, muinfo] = mussv(G.(M{1}), blk); %#ok<ASGLU>
        r.time = toc(t0);
        r.w = bnd.Frequency(:)';
        r.bnds = reshape(bnd.ResponseData, 2, []);
        r.peak_ub = max(r.bnds(1, :));
        r.peak_lb = max(r.bnds(2, :));
    catch e
        r.err = sprintf('%s | %s', e.identifier, e.message);
    end
    mu.(M{1}) = r;
end

bilgi = struct('matlab', version, 'tarih', datestr(now, 'yyyy-mm-dd HH:MM'));
save(dosya, 'sys', 'dm', 'mu', 'bilgi', '-v7');
fprintf('kaydedildi: %s\n', which(dosya));
end
