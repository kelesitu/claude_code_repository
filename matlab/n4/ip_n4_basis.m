function [ok, info] = ip_n4_basis(op, out, Rs, sys)
%IP_N4_BASIS  Basis-independent check of state-space data computed from
%   a descriptor model with a singular E, or from an improper model.
%
%   [ok, info] = ip_n4_basis(op, out, Rs, sys)
%
%   The explicit form of a singular-E descriptor model (ssdata, ctrb,
%   obsv, the state trajectory of step) and the descriptor realization of
%   an improper model (dssdata) depend on MATLAB's internal scaling of the
%   state basis. C uses its own basis (same order and the same model), so
%   for these results the check is:
%     ssdata / dssdata   out, Rs: cells of the outputs. Same sizes, same
%                        sample time, and the two realizations have the
%                        same frequency response (relative 1e-8).
%     ctrb               Rs = T * out for some matrix T (residual 1e-8).
%     obsv               Rs = out * T.
%     step_x             state trajectories: Rs(:, :, j) = out(:, :, j) * T
%                        for every input j.
%   sys: the model the operation was applied to (only for the message).
%   info names the check when it passes.

ok = false;
info = '';
switch op
    case {'ssdata', 'dssdata'}
        if ~iscell(out) || ~iscell(Rs) || numel(out) ~= numel(Rs)
            return;
        end
        for k = 1:numel(out)
            if ~isequal(size(out{k}), size(Rs{k}))
                return;
            end
        end
        Ts = 0;
        if strcmp(op, 'ssdata') && numel(out) >= 5
            if ~isequal(out{5}, Rs{5})
                return;
            end
            Ts = out{5};
        elseif strcmp(op, 'dssdata') && numel(out) >= 6
            if ~isequal(out{6}, Rs{6})
                return;
            end
            Ts = out{6};
        elseif isa(sys, 'lti')
            Ts = sys.Ts;
        end
        if numel(out) < 4
            return;
        end
        Em = [];
        Ec = [];
        if strcmp(op, 'dssdata') && numel(out) >= 5
            Em = out{5};
            Ec = Rs{5};
        end
        Gm = mkss(out{1:4}, Em, Ts);
        Gc = mkss(Rs{1:4}, Ec, Ts);
        ok = freqsame(Gm, Gc, Ts);
        if ok
            info = 'durum tabani farkli (tekil E / uygun olmayan model): G/C ayni';
        end
    case 'ctrb'
        ok = spanned(double(out), double(Rs), 'left');
        if ok
            info = 'durum tabani farkli (tekil E): Co_C = T Co_MATLAB';
        end
    case 'obsv'
        ok = spanned(double(out), double(Rs), 'right');
        if ok
            info = 'durum tabani farkli (tekil E): Ob_C = Ob_MATLAB T';
        end
    case 'step_x'
        if ~isequal(size(out), size(Rs)) || isempty(out)
            return;
        end
        ok = true;
        for j = 1:size(out, 3)
            if ~spanned(double(out(:, :, j)), double(Rs(:, :, j)), 'right')
                ok = false;
                return;
            end
        end
        info = 'durum tabani farkli (tekil E): x_C = x_MATLAB T';
end
end

% ----------------------------------------------------------------------
function G = mkss(A, B, C, D, E, Ts)
if isempty(E)
    G = ss(A, B, C, D, Ts);
else
    G = dss(A, B, C, D, E, Ts);
end
end

function ok = freqsame(Gm, Gc, Ts)
if Ts > 0
    w = pi / Ts * [0.01 0.05 0.13 0.31 0.52 0.77 0.93];
else
    w = [0.013 0.11 0.37 1.3 4.1 17 230];
end
ok = true;
for k = 1:numel(w)
    try
        Hm = freqresp(Gm, w(k));
        Hc = freqresp(Gc, w(k));
    catch
        ok = false;
        return;
    end
    s = max(1e-300, norm(Hm, 1));
    if ~all(isfinite(Hm(:)))
        % a pole on the grid: both must be non-finite at the same entries
        if ~isequal(isfinite(Hm), isfinite(Hc))
            ok = false;
            return;
        end
        continue;
    end
    if ~(norm(Hc - Hm, 1) <= 1e-8 * max(s, 1e-12 * max(1, norm(Hc, 1))))
        ok = false;
        return;
    end
end
end

function ok = spanned(X, Y, side)
% Y = T X ('left') or Y = X T ('right') with a residual of 1e-8 (relative)
ok = false;
if ~isequal(size(X), size(Y))
    return;
end
if strcmp(side, 'left')
    X = X.';
    Y = Y.';
end
if isempty(X)
    ok = true;
    return;
end
T = pinv(X) * Y;
r = norm(Y - X * T, 1);
ok = r <= 1e-8 * max(norm(Y, 1), 1e-300) && rank(T) == rank(Y);
end
