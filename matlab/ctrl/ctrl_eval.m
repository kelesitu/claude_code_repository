function [Rs, reg, info] = ctrl_eval(op, varargin)
%CTRL_EVAL  Evaluate a Control System Toolbox operation with the ctrl C
%   library (ctrl_mex); the result is returned as ctrl_mex data.
%
%   [Rs, reg, info] = ctrl_eval(op, args...)
%
%   op   : MATLAB function name, e.g. 'feedback', 'connect', 'minreal', or
%          one of the N2 pseudo operations 'index' {sys, i, j},
%          'getprop' {obj, name}, 'nominal' {usys}, 'setgain' {T, blk, v}
%   Rs   : result as ctrl_mex data (see ctrl_pack); ctrl_unpack(Rs, reg)
%          turns it into a MATLAB object (ctrl_call does both)
%   reg  : block registry (block names of genss/uss results)
%   info : InputName / OutputName set by connect
%
%   Supported: ss/tf/zpk/dss construction and conversion, genss(sys),
%   plus minus mtimes mrdivide mldivide uminus inv mpower, horzcat vertcat
%   append blkdiag, feedback series parallel lft, minreal sminreal, index,
%   connect (with analysis points), getValue NominalValue setBlockValue,
%   size length numel ndims isempty order isproper, getprop A/B/C/D/E/Ts.
%   genss/uss operands: arithmetic, concatenation, feedback(sys1,sys2[,s]),
%   series/parallel (all channels), index, connect, getValue, setBlockValue.
%   Anything else errors with identifier 'ctrl:unsupported'.

reg = ctrl_reg();
info = struct('InputName', {{}}, 'OutputName', {{}});
a = varargin;
lftops = {'plus', 'minus', 'mtimes', 'horzcat', 'vertcat', 'append', 'blkdiag', ...
    'series', 'parallel', 'feedback', 'uminus', 'index', 'getValue', 'nominal', ...
    'setBlockValue', 'setgain', 'order', 'connect', 'genss', 'getprop', ...
    'size', 'length', 'numel', 'ndims', 'isempty'};
if any(cellfun(@islftlike, a)) && ~any(strcmp(op, lftops))
    error('ctrl:unsupported', '%s of genss/uss models is not supported', op);
end

switch op
    case 'connect'
        [P, nv, in_src, out_src, reg, vin, zout] = ctrl_connect_plan(a, reg);
        Rs = ctrl_mex('connect', P, nv, in_src, out_src, 1);
        info.InputName = vin;
        info.OutputName = zout;

    case {'ss', 'tf', 'zpk'}
        if numel(a) == 1 && ctrl_ismodel(a{1})
            [p, reg] = ctrl_pack(a{1}, reg);
            Rs = ctrl_mex(op, p);
        else
            Rs = ctrl_mex(op, ctor(op, a));
        end

    case 'dss'
        if (numel(a) ~= 5 && numel(a) ~= 6) || ~all(cellfun(@isnumeric, a))
            error('ctrl:unsupported', 'only dss(A,B,C,D,E[,Ts]) is supported');
        end
        Ts = 0;
        if numel(a) == 6
            Ts = a{6};
        end
        Rs = ctrl_mex('ss', struct('cls', 'ss', 'A', a{1}, 'B', a{2}, 'C', a{3}, ...
            'D', a{4}, 'E', a{5}, 'Ts', Ts));

    case 'genss'
        if numel(a) ~= 1
            error('ctrl:arg', 'genss: only genss(sys) is valid');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if isstruct(p) && isfield(p, 'M')
            p.cls = 'genss';
            p.kind = 2;
        else
            if ~isstruct(p)
                p = ctrl_mex('ss', p);
            elseif ~strcmp(p.cls, 'ss')
                p = ctrl_mex('ss', p);
            end
            p = struct('cls', 'genss', 'M', p, 'blk', {emptyblk()}, 'occ', zeros(1, 0), 'kind', 2);
        end
        Rs = ctrl_mex('copy', p);

    case {'plus', 'minus', 'mtimes', 'horzcat', 'vertcat', 'append', 'blkdiag'}
        [P, reg] = pack_all(a, reg);
        mop = op;
        if strcmp(op, 'blkdiag')
            mop = 'append';
        end
        if (strcmp(op, 'plus') || strcmp(op, 'minus') || strcmp(op, 'mtimes')) && numel(P) ~= 2
            error('ctrl:arg', '%s needs two operands', op);
        end
        Rs = ctrl_mex('copy', P{1});
        for i = 2:numel(P)
            Rs = ctrl_mex(mop, Rs, P{i});
        end

    case {'mrdivide', 'mldivide'}
        [P, reg] = pack_all(a, reg);
        if numel(P) ~= 2
            error('ctrl:arg', '%s needs two operands', op);
        end
        if strcmp(op, 'mrdivide')
            [num, den] = deal(P{1}, P{2});
        else
            [num, den] = deal(P{2}, P{1});
        end
        if isnumeric(den)
            if ~isscalar(den)
                error('ctrl:unsupported', 'division by a matrix is not supported');
            end
            iv = 1 / den;
        else
            iv = ctrl_mex('inv', den);
        end
        if strcmp(op, 'mrdivide')
            Rs = ctrl_mex('mtimes', num, iv);
        else
            Rs = ctrl_mex('mtimes', iv, num);
        end

    case {'uminus', 'inv', 'sminreal', 'order', 'isproper', 'nominal'}
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        if strcmp(op, 'sminreal') && ~(isstruct(p) && strcmp(p.cls, 'ss'))
            error('ctrl:unsupported', 'sminreal is supported for ss models only');
        end
        Rs = ctrl_mex(op, p);

    case 'getValue'
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        if isstruct(p) && isfield(p, 'M')
            Rs = ctrl_mex('getValue', p);
        else
            Rs = ctrl_mex('copy', p);          % getValue of a numeric model
        end

    case 'mpower'
        [p, reg] = ctrl_pack(a{1}, reg);
        k = a{2};
        if ~isnumeric(k) || ~isscalar(k) || k ~= round(k)
            error('ctrl:unsupported', 'only integer powers are supported');
        end
        Rs = ctrl_mex('mpower', p, k);

    case 'feedback'
        [P, reg] = pack_all(a(1:2), reg);
        rest = a(3:end);
        if ~all(cellfun(@isnumeric, rest))
            error('ctrl:unsupported', 'feedback: only numeric sign/index arguments are supported');
        end
        if numel(rest) <= 1
            Rs = ctrl_mex('feedback', P{1}, P{2}, rest{:});
        else
            needss(P, 'feedback with channel indices');
            Rs = ctrl_mex('feedback', P{1}, P{2}, rest{:});
        end

    case {'series', 'parallel'}
        [P, reg] = pack_all(a(1:2), reg);
        rest = a(3:end);
        if ~isempty(rest)
            if (strcmp(op, 'series') && numel(rest) ~= 2) || ...
                    (strcmp(op, 'parallel') && numel(rest) ~= 4) || ~all(cellfun(@isnumeric, rest))
                error('ctrl:unsupported', '%s: unsupported argument form', op);
            end
            needss(P, [op ' with channel indices']);
        end
        Rs = ctrl_mex(op, P{1}, P{2}, rest{:});

    case 'lft'
        [P, reg] = pack_all(a(1:2), reg);
        needss(P, 'lft');
        if numel(a) == 4
            Rs = ctrl_mex('lft', P{1}, P{2}, a{3}, a{4});
        elseif numel(a) == 2
            Rs = ctrl_mex('lft', P{1}, P{2});
        else
            error('ctrl:unsupported', 'lft: unsupported argument form');
        end

    case 'minreal'
        [p, reg] = ctrl_pack(a{1}, reg);
        if numel(a) > 2 || (numel(a) == 2 && ~isnumeric(a{2}))
            error('ctrl:unsupported', 'minreal: only minreal(sys[, tol]) is supported');
        end
        if numel(a) == 2
            Rs = ctrl_mex('minreal', p, a{2});
        else
            Rs = ctrl_mex('minreal', p);
        end

    case 'index'
        [p, reg] = ctrl_pack(a{1}, reg);
        [ny, nu] = ctrl_dims(p);
        if numel(a) ~= 3
            error('ctrl:unsupported', 'index: only sys(i, j) is supported');
        end
        Rs = ctrl_mex('subsys', p, subs(a{2}, ny), subs(a{3}, nu));

    case 'getprop'
        [p, reg] = ctrl_pack(a{1}, reg);
        name = a{2};
        switch name
            case {'A', 'B', 'C', 'D', 'E'}
                if isstruct(p) && isfield(p, 'M')
                    v = ctrl_mex('getValue', p);
                elseif isstruct(p) && strcmp(p.cls, 'ss')
                    v = ctrl_mex('copy', p);
                else
                    error('ctrl:arg', 'no property %s', name);
                end
                Rs = v.(name);
            case 'Ts'
                if isstruct(p) && isfield(p, 'M')
                    Rs = p.M.Ts;
                else
                    Rs = p.Ts;
                end
            otherwise
                error('ctrl:unsupported', 'property %s is not supported', name);
        end

    case {'setBlockValue', 'setgain'}
        [p, reg] = ctrl_pack(a{1}, reg);
        if numel(a) == 3 && ischar(a{2})
            name = a{2};
            val = a{3};
        elseif numel(a) == 2 && isa(a{2}, 'tunableGain')
            name = a{2}.Name;
            val = a{2}.Gain.Value;
        else
            error('ctrl:unsupported', '%s: unsupported argument form', op);
        end
        if ~isnumeric(val)
            error('ctrl:unsupported', '%s: only numeric values are supported', op);
        end
        id = find(strcmp(reg.names, name), 1);
        if isempty(id) || ~isstruct(p) || ~isfield(p, 'M')
            error('ctrl:arg', '%s: the model has no block named "%s"', op, name);
        end
        Rs = ctrl_mex('setBlockValue', p, id, double(val));

    case {'size', 'length', 'numel', 'ndims', 'isempty'}
        [p, reg] = ctrl_pack(a{1}, reg);
        [ny, nu] = ctrl_dims(p);
        switch op
            case 'size'
                if numel(a) == 1
                    Rs = [ny nu];
                elseif numel(a) == 2 && isnumeric(a{2}) && isscalar(a{2}) && a{2} >= 1
                    d = [ny nu 1];
                    Rs = d(min(a{2}, 3));
                else
                    error('ctrl:unsupported', 'size: unsupported argument form');
                end
            case 'length'
                if ny == 0 || nu == 0
                    Rs = 0;
                else
                    Rs = max(ny, nu);
                end
            case 'numel'
                Rs = 1;
            case 'ndims'
                Rs = 2;
            case 'isempty'
                Rs = ny == 0 || nu == 0;
        end

    otherwise
        error('ctrl:unsupported', 'operation %s is not supported', op);
end
end

% ----------------------------------------------------------------------
function b = islftlike(x)
b = any(strcmp(class(x), {'genss', 'uss', 'tunableGain', 'AnalysisPoint', 'ultidyn'}));
end

function one(a, op)
if numel(a) ~= 1
    error('ctrl:unsupported', '%s: only %s(sys) is supported', op, op);
end
end

function [P, reg] = pack_all(a, reg)
P = cell(1, numel(a));
for i = 1:numel(a)
    [P{i}, reg] = ctrl_pack(a{i}, reg);
end
end

function needss(P, what)
for i = 1:numel(P)
    if isstruct(P{i}) && ~strcmp(P{i}.cls, 'ss')
        error('ctrl:unsupported', '%s is supported for ss operands only', what);
    end
end
end

function b = emptyblk()
b = struct('type', {}, 'id', {}, 'ny', {}, 'nu', {}, 'value', {}, 'offset', {});
end

function v = subs(i, n)
if ischar(i) && strcmp(i, ':')
    v = find(true(1, n));
elseif islogical(i)
    v = find(i);
elseif isnumeric(i)
    v = double(i(:)).';
else
    error('ctrl:unsupported', 'index: names as indices are not supported');
end
if any(v < 1 | v > n | v ~= round(v))
    error('ctrl:arg', 'index exceeds model dimensions');
end
end

function s = ctor(op, a)
% constructor data with numeric arguments (MATLAB forms used in practice)
if ~all(cellfun(@(x) isnumeric(x) || iscell(x), a))
    error('ctrl:unsupported', '%s: only numeric constructor arguments are supported', op);
end
switch op
    case 'ss'
        if numel(a) == 1
            D = a{1};
            s = struct('cls', 'ss', 'A', zeros(0), 'B', zeros(0, size(D, 2)), ...
                'C', zeros(size(D, 1), 0), 'D', D, 'E', [], 'Ts', 0);
            return;
        end
        if numel(a) ~= 4 && numel(a) ~= 5
            error('ctrl:arg', 'ss: invalid syntax');
        end
        [A, B, C, D] = a{1:4};
        Ts = 0;
        if numel(a) == 5
            Ts = a{5};
        end
        nx = size(A, 1);
        if isempty(A)
            nx = 0;
            A = zeros(0);
        end
        if ~isempty(B), nu = size(B, 2); else, nu = size(D, 2); end
        if ~isempty(C), ny = size(C, 1); else, ny = size(D, 1); end
        if isempty(B), B = zeros(nx, nu); end
        if isempty(C), C = zeros(ny, nx); end
        if isscalar(D) && (ny ~= 1 || nu ~= 1)
            D = D * ones(ny, nu);
        end
        s = struct('cls', 'ss', 'A', A, 'B', B, 'C', C, 'D', D, 'E', [], 'Ts', Ts);
    case 'tf'
        if numel(a) == 1 && isnumeric(a{1})
            D = a{1};
            s = struct('cls', 'tf', 'num', {num2cell(D)}, 'den', {num2cell(ones(size(D)))}, 'Ts', 0);
            return;
        end
        if numel(a) ~= 2 && numel(a) ~= 3
            error('ctrl:arg', 'tf: invalid syntax');
        end
        num = a{1};
        den = a{2};
        if ~iscell(num), num = {num}; end
        if ~iscell(den), den = {den}; end
        if isscalar(den) && ~isscalar(num)
            den = repmat(den, size(num));
        end
        num = cellfun(@(v) reshape(double(v), 1, []), num, 'UniformOutput', false);
        den = cellfun(@(v) reshape(double(v), 1, []), den, 'UniformOutput', false);
        Ts = 0;
        if numel(a) == 3
            Ts = a{3};
        end
        s = struct('cls', 'tf', 'num', {num}, 'den', {den}, 'Ts', Ts);
    case 'zpk'
        if numel(a) == 1 && isnumeric(a{1})
            D = a{1};
            e = repmat({zeros(0, 1)}, size(D));
            s = struct('cls', 'zpk', 'z', {e}, 'p', {e}, 'k', D, 'Ts', 0);
            return;
        end
        if numel(a) ~= 3 && numel(a) ~= 4
            error('ctrl:arg', 'zpk: invalid syntax');
        end
        [z, p, k] = a{1:3};
        if ~iscell(z), z = {z}; end
        if ~iscell(p), p = {p}; end
        z = cellfun(@(v) reshape(double(v), [], 1), z, 'UniformOutput', false);
        p = cellfun(@(v) reshape(double(v), [], 1), p, 'UniformOutput', false);
        Ts = 0;
        if numel(a) == 4
            Ts = a{4};
        end
        s = struct('cls', 'zpk', 'z', {z}, 'p', {p}, 'k', double(k), 'Ts', Ts);
end
end
