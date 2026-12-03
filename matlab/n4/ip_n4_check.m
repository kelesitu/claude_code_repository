function out = ip_n4_check(varargin)
%IP_N4_CHECK  N4 hook: evaluate one N2 case with the ctrl C library
%   (ctrl_eval) and compare with MATLAB's own result.
%
%   ip_n4_check('reset')            clear the collected records
%   R = ip_n4_check('get')          collected records (struct array)
%   ip_n4_check(id, op, args, nout, ok, out, err, sec)   (from ip_ref_eval)
%
%   Record fields: id, op, status ('pass' | 'FAIL' | 'skip' |
%   'error agrees' | 'betik hatasi'), detail, info, tm (MATLAB seconds),
%   tc (C seconds, including the MATLAB-side packing).
%
%   State-basis dependent results (ssdata/dssdata, ctrb, obsv and the
%   state trajectory of step for a descriptor model, or an improper model)
%   that differ element by element are checked with ip_n4_basis: C may use
%   another state basis of the same model (info names the check).

persistent acc
out = [];
if nargin == 1
    switch varargin{1}
        case 'reset'
            acc = [];
        case 'get'
            out = acc;
    end
    return;
end
[id, op, args, nout, ok, o, err, tm] = varargin{:}; %#ok<ASGLU>
r = struct('id', id, 'op', op, 'status', '', 'detail', '', 'info', '', ...
    'tm', tm, 'tc', NaN);
try
    opx = op;
    if nout > 1
        opx = sprintf('%s:%d', op, nout);
    end
    cid = '';
    cmsg = '';
    t = tic;
    try
        [Rs, reg, cinfo] = ctrl_eval(opx, args{:});
        cok = true;
    catch e
        cok = false;
        cid = e.identifier;
        cmsg = e.message;
    end
    r.tc = toc(t);
    if ~cok && strcmp(cid, 'ctrl:unsupported')
        r.status = 'skip';
        r.detail = cmsg;
    elseif ~ok
        if cok
            r.status = 'FAIL';
            r.detail = 'MATLAB hata verdi, C basarili';
        else
            r.status = 'error agrees';
            mid = '';
            if isa(err, 'MException') || (isstruct(err) && isfield(err, 'identifier'))
                mid = err.identifier;
            end
            if ~isempty(mid) && ~strcmp(mid, cid)
                r.info = sprintf('hata kimligi farkli: MATLAB %s / C %s', mid, cid);
            end
        end
    elseif ~cok
        r.status = 'FAIL';
        r.detail = ['C hatasi: ' cmsg];
    elseif nout == 1
        [r.status, r.detail, r.info] = ip_n4_compare(op, o{1}, Rs, reg, args);
        if strcmp(r.status, 'FAIL') && any(strcmp(op, {'ctrb', 'obsv'})) && basis_dep(args)
            [bok, binf] = ip_n4_basis(op, o{1}, Rs, args{1});
            if bok
                r.status = 'pass';
                r.detail = '';
                r.info = binf;
            end
        end
    else
        C = [{Rs}, cinfo.out];
        if numel(C) < nout
            r.status = 'skip';
            r.detail = sprintf('%s: %d cikis destekleniyor', op, numel(C));
        else
            r.status = 'pass';
            for k = 1:nout
                [st1, det1, inf1] = ip_n4_compare(op, o{k}, C{k}, reg);
                if k == 2 && ~strcmp(st1, 'pass') && any(strcmp(op, {'norm', 'getPeakGain'})) ...
                        && strcmp(r.status, 'pass')
                    % the gain agreed: on a flat peak MATLAB stops anywhere
                    % within its tolerance, C returns the polished maximum
                    st1 = 'pass';
                    inf1 = 'tepe frekansi farkli (kazanc MATLAB toleransi icinde)';
                end
                if strcmp(st1, 'FAIL') && strcmp(op, 'step') && k == 3 && basis_dep(args)
                    % state trajectory of a singular-E model: C's state basis
                    [bok, binf] = ip_n4_basis('step_x', o{k}, C{k}, args{1});
                    if bok
                        st1 = 'pass';
                        inf1 = binf;
                    end
                end
                if ~isempty(inf1)
                    r.info = inf1;
                end
                if ~strcmp(st1, 'pass')
                    r.status = st1;
                    r.detail = sprintf('cikis %d: %s', k, det1);
                    break;
                end
            end
            if strcmp(r.status, 'FAIL') && any(strcmp(op, {'ssdata', 'dssdata'})) && basis_dep(args)
                [bok, binf] = ip_n4_basis(op, o(1:nout), C(1:nout), args{1});
                if bok
                    r.status = 'pass';
                    r.detail = '';
                    r.info = binf;
                end
            end
        end
    end
catch e
    r.status = 'betik hatasi';
    r.detail = e.message;
    if ~isempty(e.stack)
        r.detail = sprintf('%s (%s:%d)', e.message, e.stack(1).name, e.stack(1).line);
    end
end
if isempty(acc)
    acc = r;
else
    acc(end+1) = r;
end
end

% ----------------------------------------------------------------------
function tf_ = basis_dep(args)
% the result depends on the state basis MATLAB picks for the explicit form
% of a descriptor model, or for the realization of an improper model
tf_ = false;
if isempty(args)
    return;
end
x = args{1};
try
    if isa(x, 'ss')
        tf_ = ~isempty(x.E);
    elseif isa(x, 'tf')
        [num, den] = tfdata(x);
        for k = 1:numel(num)
            if deg(num{k}) > deg(den{k})
                tf_ = true;
            end
        end
    elseif isa(x, 'zpk')
        [z, p] = zpkdata(x);
        for k = 1:numel(z)
            if numel(z{k}) > numel(p{k})
                tf_ = true;
            end
        end
    end
catch
    tf_ = false;
end
end

function d = deg(c)
% polynomial degree of a coefficient row (-1 for a zero row)
i = find(c ~= 0, 1);
if isempty(i)
    d = -1;
else
    d = numel(c) - i;
end
end
