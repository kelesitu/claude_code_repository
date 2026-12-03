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
info = struct('InputName', {{}}, 'OutputName', {{}}, 'out', {{}});
a = varargin;
nout = 1;                         % 'op:n' = call with n outputs
k = find(op == ':', 1);
if ~isempty(k)
    nout = str2double(op(k+1:end));
    op = op(1:k-1);
end
lftops = {'plus', 'minus', 'mtimes', 'horzcat', 'vertcat', 'append', 'blkdiag', ...
    'series', 'parallel', 'feedback', 'uminus', 'index', 'getValue', 'nominal', ...
    'setBlockValue', 'setgain', 'getBlockValue', 'order', 'connect', 'genss', 'getprop', ...
    'size', 'length', 'numel', 'ndims', 'isempty', 'ss', 'tf', 'zpk', ...
    'pole', 'isstable', 'dcgain', 'evalfr', 'sigma', 'norm', 'gram', 'ctrb', 'obsv', ...
    'ssdata', 'dssdata', 'tfdata', 'zpkdata', 'isreal', 'isfinite', 'getPeakGain', ...
    'tzero', 'zero', 'damp'};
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
        if strcmp(op, 'ss') && numel(a) == 2 && ctrl_ismodel(a{1}) && ischar(a{2}) && ...
                strcmpi(a{2}, 'explicit') && ~islftlike(a{1})
            % ss(sys, 'explicit'): explicit model (singular E eliminated)
            [p, reg] = ctrl_pack(a{1}, reg);
            Rs = ctrl_mex('explicit', p);
        elseif numel(a) == 1 && ctrl_ismodel(a{1})
            % genss: current value; ss(uss): nominal value, class ss (R2019b)
            if isa(a{1}, 'ultidyn') || (isa(a{1}, 'uss') && ~strcmp(op, 'ss'))
                error('ctrl:unsupported', '%s of uncertain models is not supported', op);
            end
            [p, reg] = ctrl_pack(a{1}, reg);
            Rs = ctrl_mex(op, p);
        elseif ~isempty(a) && ischar(a{1})
            Rs = ctrl_mex(op, ctor_var(op, a));  % tf('s'), zpk('z', Ts), ...
        else
            [c, info] = ctor(op, a);
            Rs = ctrl_mex(op, c);
        end

    case 'tunableGain'
        % tunableGain(name, ny, nu) (value 0) | tunableGain(name, G)
        if numel(a) == 3 && isnumeric(a{2}) && isnumeric(a{3})
            val = zeros(a{2}, a{3});
        elseif numel(a) == 2 && isnumeric(a{2})
            val = double(a{2});
        else
            error('ctrl:unsupported', 'tunableGain: only (name, ny, nu) or (name, G)');
        end
        [id, reg] = ctrl_reg(reg, a{1}, []);
        Rs = ctrl_lftblock(1, id, val, 0);
        Rs.value = ctrl_mex('getValue', Rs);

    case 'AnalysisPoint'
        % AnalysisPoint(name) | AnalysisPoint(name, N)
        n = 1;
        if numel(a) == 2 && isnumeric(a{2})
            n = a{2};
        elseif numel(a) ~= 1
            error('ctrl:unsupported', 'AnalysisPoint: only (name) or (name, N)');
        end
        if n == 1
            locs = a(1);
        else
            locs = arrayfun(@(i) sprintf('%s(%d)', a{1}, i), 1:n, 'UniformOutput', false);
        end
        [id, reg] = ctrl_reg(reg, a{1}, struct('Location', {locs}));
        Rs = ctrl_lftblock(2, id, eye(n), 0);
        Rs.value = ctrl_mex('getValue', Rs);

    case 'ultidyn'
        % ultidyn(name, [ny nu]) with default properties
        if numel(a) == 2 && isnumeric(a{2}) && numel(a{2}) == 2
            sz = double(a{2}(:)).';
        elseif numel(a) == 1
            sz = [1 1];
        else
            error('ctrl:unsupported', 'ultidyn: only (name, [ny nu]) with default properties');
        end
        [id, reg] = ctrl_reg(reg, a{1}, []);
        Rs = ctrl_lftblock(3, id, zeros(sz), 0);
        Rs.value = ctrl_mex('getValue', Rs);

    case 'sumblk'
        [c, info] = sumblk_data(a);
        Rs = ctrl_mex('tf', c);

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
            if ~isscalar(den) || ~isstruct(num)
                error('ctrl:unsupported', 'division by a matrix is not supported');
            end
            % MATLAB: sys / k = sys * inv(k as a model of the same class)
            % (tf: the denominator is multiplied by k)
            iv = ctrl_mex('inv', ctor(num.cls, {den}));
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
        if isnumeric(a{1}) || islogical(a{1})
            if any(strcmp(op, {'uminus', 'inv'}))
                Rs = feval(op, double(a{1}));
                return;
            end
            error('ctrl:arg', 'Undefined function ''%s'' for input arguments of type ''double''.', op);
        end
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
        for i = 1:2
            if isstruct(P{i}) && any(strcmp(P{i}.cls, {'tf', 'zpk'}))
                P{i} = ctrl_mex('ss', P{i});   % MATLAB returns ss
            end
        end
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

    case 'getBlockValue'
        % val = getBlockValue(M, name): the block value as a static ss
        % (tunableGain/realp: current value, AnalysisPoint: I, ultidyn: 0)
        [p, reg] = ctrl_pack(a{1}, reg);
        if numel(a) ~= 2 || ~ischar(a{2})
            error('ctrl:unsupported', 'getBlockValue: only getBlockValue(M, name)');
        end
        id = find(strcmp(reg.names, a{2}), 1);
        if isempty(id) || ~isstruct(p) || ~isfield(p, 'M')
            error('ctrl:arg', 'getBlockValue: the model has no block named "%s"', a{2});
        end
        b = p.blk([p.blk.id] == id);
        Rs = ctrl_mex('copy', struct('cls', 'ss', 'A', zeros(0), 'B', zeros(0, b.nu), ...
            'C', zeros(b.ny, 0), 'D', b.value, 'E', [], 'Ts', p.M.Ts));

    case {'size', 'length', 'numel', 'ndims', 'isempty'}
        if isnumeric(a{1}) || islogical(a{1})
            Rs = feval(op, a{:});           % a matrix (e.g. T.A of a genss)
            return;
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        [ny, nu] = ctrl_dims(p);
        switch op
            case 'size'
                if numel(a) == 1 && nout >= 2
                    Rs = ny;
                    info.out = [{nu}, num2cell(ones(1, nout - 2))];
                elseif numel(a) == 1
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

    % ---------------------------------------------------- Faz0b -----
    case {'pole', 'isstable', 'dcgain'}
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        Rs = ctrl_mex(op, p);

    case 'evalfr'
        if numel(a) ~= 2
            error('ctrl:unsupported', 'evalfr: only evalfr(sys, s)');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        z = double(a{2});
        if ~isscalar(z)
            error('ctrl:unsupported', 'evalfr: only a scalar point');
        end
        Rs = ctrl_mex('evalfr', p, real(z), imag(z));
        if ~any(imag(Rs(:)))
            Rs = real(Rs);
        end

    case {'ctrb', 'obsv'}
        if numel(a) == 2 && isnumeric(a{1}) && isnumeric(a{2})
            A = full(double(a{1}));
            n = size(A, 1);
            if strcmp(op, 'ctrb')
                B = full(double(a{2}));
                p = struct('cls', 'ss', 'A', A, 'B', B, 'C', zeros(0, n), ...
                    'D', zeros(0, size(B, 2)), 'E', [], 'Ts', 0);
            else
                C = full(double(a{2}));
                p = struct('cls', 'ss', 'A', A, 'B', zeros(n, 0), 'C', C, ...
                    'D', zeros(size(C, 1), 0), 'E', [], 'Ts', 0);
            end
        else
            one(a, op);
            notclass(a{1}, op, {'tf', 'zpk'});
            [p, reg] = ctrl_pack(a{1}, reg);
        end
        Rs = ctrl_mex(op, p);

    case 'gram'
        types = struct('c', 'c', 'o', 'o', 'cf', 'C', 'of', 'O');
        if numel(a) ~= 2 || ~ischar(a{2}) || ~isfield(types, a{2})
            error('ctrl:unsupported', 'gram: only gram(sys, ''c''|''o''|''cf''|''of'')');
        end
        notclass(a{1}, op, {'tf', 'zpk'});
        if islftlike(a{1})
            % gram has no genss/uss method: MATLAB reaches the ss method
            % with an extra (block) argument
            error('MATLAB:TooManyInputs', 'Too many input arguments.');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        nosingular_e(ctrl_mex('ss', p), 'gram');
        Rs = ctrl_mex('gram', p, types.(a{2}));

    case 'norm'
        if isnumeric(a{1})
            Rs = norm(a{:});
            return;
        end
        if numel(a) == 1 || (numel(a) == 2 && isequal(a{2}, 2))
            [p, reg] = ctrl_pack(a{1}, reg);
            Rs = ctrl_mex('norm2', p);
        elseif numel(a) <= 3 && (isequal(a{2}, Inf) || (ischar(a{2}) && strcmpi(a{2}, 'inf')))
            tol = 1e-2;
            if numel(a) == 3
                tol = double(a{3});
            end
            [p, reg] = ctrl_pack(a{1}, reg);
            r = ctrl_mex('peakgain', p, tol, []);
            Rs = r{1};
            info.out = {r{2}};
        else
            error('ctrl:unsupported', 'norm: only norm(sys), norm(sys, 2), norm(sys, Inf[, tol])');
        end

    case 'getPeakGain'
        % getPeakGain(sys), (sys, tol), (sys, tol, [fmin fmax])
        if numel(a) > 3
            error('ctrl:unsupported', 'getPeakGain: unsupported argument form');
        end
        tol = 1e-2;  band = [];
        if numel(a) >= 2 && ~isempty(a{2})
            tol = double(a{2});
        end
        if numel(a) == 3
            band = double(a{3});
            if numel(band) ~= 2
                error('ctrl:arg', 'getPeakGain: the band must be [fmin fmax]');
            end
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        r = ctrl_mex('peakgain', p, tol, band);
        Rs = r{1};
        info.out = {r{2}};

    case 'tzero'
        % tzero(sys) or tzero(A, B, C, D[, E]); [z, nrank]
        if numel(a) >= 4 && all(cellfun(@isnumeric, a))
            A = full(double(a{1}));
            p = struct('cls', 'ss', 'A', A, 'B', full(double(a{2})), 'C', full(double(a{3})), ...
                'D', full(double(a{4})), 'E', [], 'Ts', 0);
            if numel(a) == 5
                p.E = full(double(a{5}));
            end
        else
            one(a, op);
            [p, reg] = ctrl_pack(a{1}, reg);
        end
        r = ctrl_mex('tzero', p);
        Rs = real_if(r{1});
        info.out = {r{2}};

    case 'zero'
        % SISO: zeros and gain of zpk(sys); MIMO: invariant zeros
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        [ny, nu] = ctrl_dims(p);
        if nout >= 2 && ~(ny == 1 && nu == 1)
            error('Control:analysis:zero3', ...
                'The second output argument (gain) of the "zero" command is only available for SISO models.');
        end
        if ny == 1 && nu == 1
            h = ctrl_mex('zpk', p);
            Rs = h.z{1};
            info.out = {h.k};
        else
            r = ctrl_mex('tzero', p);
            Rs = real_if(r{1});
            info.out = {[]};
        end

    case 'damp'
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        r = ctrl_mex('damp', p);
        Rs = r{1};
        info.out = {r{2}, real_if(r{3})};

    case {'lqr', 'dlqr'}
        if any(strcmp(class(a{1}), {'tf', 'zpk'}))
            % no tf/zpk method: MATLAB calls the matrix form lqr(A,B,Q,R)
            if numel(a) < 4
                error('MATLAB:narginchk:notEnoughInputs', 'Not enough input arguments.');
            end
            error('ctrl:unsupported', '%s: unsupported argument form', op);
        end
        if ctrl_ismodel(a{1})
            if strcmp(op, 'dlqr') || numel(a) < 3 || numel(a) > 4
                error('ctrl:unsupported', '%s: unsupported argument form', op);
            end
            [p, reg] = ctrl_pack(a{1}, reg);
            s = ctrl_mex('ss', p);
            if ~isempty(s.E)
                error('ctrl:unsupported', 'lqr of descriptor models is not supported');
            end
            A = s.A;  B = s.B;  q = a(2:end);  disc = s.Ts ~= 0;
        else
            if numel(a) < 4 || numel(a) > 5
                error('ctrl:unsupported', '%s: unsupported argument form', op);
            end
            A = full(double(a{1}));  B = full(double(a{2}));  q = a(3:end);
            disc = strcmp(op, 'dlqr');
        end
        N = [];
        if numel(q) == 3
            N = full(double(q{3}));
        end
        c = ctrl_mex('lqr', A, B, full(double(q{1})), full(double(q{2})), N, double(disc));
        Rs = c{1};
        info.out = c(2:3);

    case 'c2d'
        % c2d(sys, Ts) | c2d(sys, Ts, method) | c2d(sys, Ts, c2dOptions)
        if numel(a) < 2 || numel(a) > 3 || ~ctrl_ismodel(a{1}) || islftlike(a{1})
            error('ctrl:unsupported', 'c2d: only c2d(ss/tf/zpk, Ts[, method])');
        end
        method = 'zoh';  w0 = 0;
        if numel(a) == 3
            if ischar(a{3})
                method = a{3};
            else
                method = a{3}.Method;
                w0 = a{3}.PrewarpFrequency;
            end
        end
        codes = struct('zoh', 0, 'foh', 1, 'impulse', 2, 'tustin', 3);
        if ~isfield(codes, method)
            error('ctrl:unsupported', 'c2d: method %s is not supported yet', method);
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if nout >= 2
            % [sysd, G] = c2d(sys, Ts): G maps [x(0); u(0)] to xd[0]
            if ~strcmp(p.cls, 'ss') || ~strcmp(method, 'zoh')
                error('ctrl:unsupported', 'c2d: the second output only for ss models with zoh');
            end
            nosingular_e(ctrl_mex('ss', p), 'c2d');
        end
        Rs = ctrl_mex('c2d', p, double(a{2}), codes.(method), double(w0));
        if ~strcmp(p.cls, 'ss') && ~strcmp(Rs.cls, p.cls)
            Rs = ctrl_mex(p.cls, Rs);
        end
        if nout >= 2
            nd = size(Rs.A, 1);
            info.out = {[eye(nd), zeros(nd, size(Rs.B, 2))]};
        end

    case 'sigma'
        if numel(a) < 2 || ~isnumeric(a{2}) || numel(a) > 3
            error('ctrl:unsupported', 'sigma: only sigma(sys, w[, type]) with a frequency vector');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        type = 0;
        if numel(a) == 3
            type = a{3};
        end
        w = double(a{2}(:)');
        Rs = ctrl_mex('sigma', p, w, type);
        info.out = {w(:)};

    case {'db2mag', 'mag2db'}
        x = double(a{1});
        if strcmp(op, 'db2mag')
            Rs = 10 .^ (x / 20);
        else
            Rs = 20 * log10(x);
            Rs(x < 0) = NaN;
        end

    case {'isreal', 'isfinite'}
        if ~ctrl_ismodel(a{1})
            Rs = feval(op, a{:});
            return;
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if strcmp(op, 'isreal')
            Rs = true;                    % the C library has real data only
        else
            Rs = all(cellfun(@(v) all(isfinite(v(:))), model_data(p)));
        end

    case {'ssdata', 'dssdata'}
        one(a, op);
        [p, reg] = ctrl_pack(a{1}, reg);
        s = ctrl_mex('ss', p);
        if strcmp(op, 'ssdata')
            if ~isempty(s.E)
                s = ctrl_mex('explicit', s);   % MATLAB: the explicit form
            end
            Rs = s.A;
            info.out = {s.B, s.C, s.D, s.Ts};
        else
            E = s.E;
            if isempty(E)
                E = eye(size(s.A, 1));
            end
            Rs = s.A;
            info.out = {s.B, s.C, s.D, E, s.Ts};
        end

    case 'tfdata'
        [p, reg] = ctrl_pack(a{1}, reg);
        g = ctrl_mex('tf', p);
        num = g.num;  den = g.den;
        if numel(a) == 2 && strcmp(a{2}, 'v')
            if numel(num) ~= 1
                error('ctrl:arg', 'tfdata: ''v'' needs a SISO model');
            end
            num = num{1};  den = den{1};
        end
        Rs = num;
        info.out = {den, g.Ts};

    case 'zpkdata'
        [p, reg] = ctrl_pack(a{1}, reg);
        h = ctrl_mex('zpk', p);
        z = h.z;  pp = h.p;
        if numel(a) == 2 && strcmp(a{2}, 'v')
            if numel(z) ~= 1
                error('ctrl:arg', 'zpkdata: ''v'' needs a SISO model');
            end
            z = z{1};  pp = pp{1};
        end
        Rs = z;
        info.out = {pp, h.k, h.Ts};

    otherwise
        error('ctrl:unsupported', 'operation %s is not supported', op);
end
end

% ----------------------------------------------------------------------
function v = real_if(v)
% complex column with no imaginary part -> real (as eig/pole do)
if ~isreal(v) && ~any(imag(v(:)))
    v = real(v);
end
end

% ----------------------------------------------------------------------
function c = model_data(p)
% numeric arrays of a packed model (ctrl_pack)
switch p.cls
    case 'ss'
        c = {p.A, p.B, p.C, p.D, p.E};
    case 'tf'
        c = [p.num(:); p.den(:)]';
    case 'zpk'
        c = [p.z(:); p.p(:); {p.k}]';
    otherwise
        if isfield(p, 'M')
            c = {p.M.A, p.M.B, p.M.C, p.M.D, p.M.E};
        else
            c = {};
        end
end
end

% ----------------------------------------------------------------------
function b = islftlike(x)
b = any(strcmp(class(x), {'genss', 'uss', 'tunableGain', 'AnalysisPoint', 'ultidyn'}));
end

function nosingular_e(s, op)
% MATLAB: Control:general:NotSupportedSingularE (rank test of ctrl_ss_explicit)
n = size(s.A, 1);
if ~isempty(s.E) && n > 0 && min(svd(s.E)) <= ...
        100 * n * eps * max(norm(s.A, 'fro'), norm(s.E, 'fro'))
    error('Control:general:NotSupportedSingularE', ...
        ['The "%s" command cannot be used for models with a singular E matrix. ' ...
        'Use the "isproper" command to first derive an explicit representation of your model.'], op);
end
end

function notclass(x, op, classes)
% MATLAB: Control:general:NotSupportedModelsofClass for these classes
c = class(x);
if any(strcmp(c, classes))
    error('Control:general:NotSupportedModelsofClass', ...
        'The "%s" command cannot be used for models of class "%s".', op, c);
end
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

function [s, info] = ctor(op, a)
% constructor data with numeric arguments (MATLAB forms used in practice),
% optionally followed by name/value pairs E (ss), Ts, InputName, OutputName
info = struct('InputName', {{}}, 'OutputName', {{}});
E = [];
TsNV = [];
k = find(cellfun(@ischar, a), 1);
if ~isempty(k)
    nv = a(k:end);
    a = a(1:k-1);
    if mod(numel(nv), 2) ~= 0
        error('ctrl:arg', '%s: name/value arguments must come in pairs', op);
    end
    for i = 1:2:numel(nv)
        switch nv{i}
            case 'E'
                if ~strcmp(op, 'ss')
                    error('ctrl:arg', '%s has no property E', op);
                end
                E = nv{i + 1};
            case 'Ts'
                TsNV = nv{i + 1};
            case {'InputName', 'OutputName'}
                v = nv{i + 1};
                if ischar(v)
                    v = {v};
                end
                info.(nv{i}) = reshape(v, [], 1);
            otherwise
                error('ctrl:unsupported', '%s: property %s is not supported', op, nv{i});
        end
    end
end
if ~all(cellfun(@(x) isnumeric(x) || iscell(x), a))
    error('ctrl:unsupported', '%s: only numeric constructor arguments are supported', op);
end
s = ctor_num(op, a);
if ~isempty(E)
    s.E = E;
end
if ~isempty(TsNV)
    s.Ts = TsNV;
end
end

function s = ctor_var(op, a)
% tf('s'), tf('z'), tf('z', Ts), zpk('s'), zpk('z', Ts)
v = a{1};
if ~any(strcmp(op, {'tf', 'zpk'})) || ~any(strcmp(v, {'s', 'z', 'p', 'q'})) || numel(a) > 2
    error('ctrl:unsupported', '%s: unsupported argument form', op);
end
if any(strcmp(v, {'s', 'p'}))
    Ts = 0;
    if numel(a) == 2
        error('ctrl:arg', '%s(''%s'') takes no sample time', op, v);
    end
else
    Ts = -1;
    if numel(a) == 2
        Ts = a{2};
    end
end
if strcmp(op, 'tf')
    s = struct('cls', 'tf', 'num', {{[1 0]}}, 'den', {{1}}, 'Ts', Ts);
else
    s = struct('cls', 'zpk', 'z', {{0}}, 'p', {{zeros(0, 1)}}, 'k', 1, 'Ts', Ts);
end
end

function [s, info] = sumblk_data(a)
% sumblk('e = r - y'[, n]): static tf with named channels
if isempty(a) || ~ischar(a{1}) || numel(a) > 2 || (numel(a) == 2 && ~isnumeric(a{2}))
    error('ctrl:unsupported', 'sumblk: only sumblk(''out = in1 +/- in2 ...''[, n])');
end
n = 1;
if numel(a) == 2
    n = a{2};
end
expr = a{1};
eq = strfind(expr, '=');
if numel(eq) ~= 1
    error('ctrl:arg', 'sumblk: invalid expression "%s"', expr);
end
lhs = strtrim(expr(1:eq-1));
rhs = strtrim(expr(eq+1:end));
rhs = regexprep(rhs, '\s', '');
if ~isempty(rhs) && rhs(1) ~= '+' && rhs(1) ~= '-'
    rhs = ['+' rhs];
end
terms = regexp(rhs, '[+-][A-Za-z]\w*', 'match');
if isempty(terms) || ~strcmp([terms{:}], rhs) || isempty(regexp(lhs, '^[A-Za-z]\w*$', 'once'))
    error('ctrl:arg', 'sumblk: invalid expression "%s"', expr);
end
m = numel(terms);
D = zeros(n, m * n);
in = cell(m * n, 1);
for j = 1:m
    sg = 1;
    if terms{j}(1) == '-'
        sg = -1;
    end
    D(:, (j-1)*n + (1:n)) = sg * eye(n);
    in((j-1)*n + (1:n)) = vecnames(terms{j}(2:end), n);
end
s = struct('cls', 'tf', 'num', {num2cell(D)}, 'den', {num2cell(ones(size(D)))}, 'Ts', 0);
info = struct('InputName', {in}, 'OutputName', {vecnames(lhs, n)});
end

function c = vecnames(name, n)
if n == 1
    c = {name};
else
    c = arrayfun(@(i) sprintf('%s(%d)', name, i), (1:n).', 'UniformOutput', false);
end
end

function s = ctor_num(op, a)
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
