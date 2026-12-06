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
%   Robust: mussv, mussvextract, loopsens, diskmargin, robstab.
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
    'tzero', 'zero', 'damp', 'setValue', 'getLoopTransfer', 'getIOTransfer', ...
    'getSensitivity', 'getCompSensitivity', 'c2d', 'd2c', 'd2d', 'freqresp', 'step', ...
    'stepinfo', 'getGainCrossover', 'loopsens', 'robstab'};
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
        % getValue(M) | getValue(M, blockvalues struct)
        if numel(a) < 1 || numel(a) > 2 || (numel(a) == 2 && ~isstruct(a{2}))
            error('ctrl:unsupported', 'getValue: only getValue(M) and getValue(M, struct)');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if isstruct(p) && isfield(p, 'M')
            if numel(a) == 2
                p = set_values(p, reg, struct_pairs(a{2}), false);
            end
            Rs = ctrl_mex('getValue', p);
        else
            Rs = ctrl_mex('copy', p);          % getValue of a numeric model
        end

    case 'setValue'
        % setValue(blk, value): a tunable block with a new current value
        if numel(a) ~= 2
            error('ctrl:unsupported', 'setValue: only setValue(blk, value)');
        end
        if ~isa(a{1}, 'tunableGain')
            error('MATLAB:UndefinedFunction', ...
                'Undefined function ''setValue'' for input arguments of type ''%s''.', class(a{1}));
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        v = block_value_of(a{2});
        if ~isequal(size(v), size(p.blk(1).value))
            error('Control:lftmodel:setValue2', ...
                'I/O size of specified value for block "%s" does not match block I/O size.', a{1}.Name);
        end
        p.blk(1).value = v;
        Rs = p;
        Rs.value = ctrl_mex('getValue', Rs);

    case {'getLoopTransfer', 'getIOTransfer', 'getSensitivity', 'getCompSensitivity'}
        [Rs, reg] = ap_transfer(op, a, reg);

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
        % setBlockValue(M, name, value) | (M, struct) | (M, blk)
        [p, reg] = ctrl_pack(a{1}, reg);
        if ~isstruct(p) || ~isfield(p, 'M')
            error('ctrl:unsupported', '%s: the model has no blocks', op);
        end
        if numel(a) == 3 && ischar(a{2})
            Rs = set_values(p, reg, {a{2}, a{3}}, true);
        elseif numel(a) == 2 && isstruct(a{2})
            Rs = set_values(p, reg, struct_pairs(a{2}), false);
        elseif numel(a) == 2 && isa(a{2}, 'tunableGain')
            Rs = set_values(p, reg, {a{2}.Name, a{2}}, true);
        else
            error('ctrl:unsupported', '%s: unsupported argument form', op);
        end

    case 'getBlockValue'
        % val = getBlockValue(M, name) | [v1, v2, ...] = getBlockValue(M,
        % n1, n2, ...) | S = getBlockValue(M) (struct, all blocks). Values
        % are static ss (tunableGain: current value, AnalysisPoint: I with
        % 0 on open channels, ultidyn: 0)
        [p, reg] = ctrl_pack(a{1}, reg);
        if ~isstruct(p) || ~isfield(p, 'M') || ~all(cellfun(@ischar, a(2:end)))
            error('ctrl:unsupported', 'getBlockValue: only getBlockValue(M[, names...])');
        end
        if numel(a) == 1
            nm = reg.names([p.blk.id]);
            vals = cell(1, numel(p.blk));
            for i = 1:numel(p.blk)
                vals{i} = block_ss(p.blk(i), p.M.Ts);
            end
            Rs = struct('cls', 'fields', 'names', {nm}, 'vals', {vals});
        else
            vals = cell(1, numel(a) - 1);
            for i = 2:numel(a)
                k = block_index(p, reg, a{i});
                if isempty(k)
                    error('Control:lftmodel:BlockName3', ...
                        'The character vector "%s" does not match any block name.', a{i});
                end
                vals{i - 1} = block_ss(p.blk(k), p.M.Ts);
            end
            Rs = vals{1};
            info.out = vals(2:end);
        end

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

    case 'getGainCrossover'
        % getGainCrossover(sys, gain): MATLAB's (crossings of the largest
        % singular value). ctrl extension: [wc, k] = getGainCrossover(sys,
        % gain, 'all') lists the crossings of every singular value, k(i)
        % the index (1: largest) of the one that equals gain at wc(i).
        allsv = numel(a) == 3 && ischar(a{3}) && strcmpi(a{3}, 'all');
        if ~(numel(a) == 2 || allsv) || ~isnumeric(a{2}) || ~isscalar(a{2})
            error('ctrl:unsupported', 'getGainCrossover: only getGainCrossover(sys, gain[, ''all''])');
        end
        if isa(a{1}, 'uss') || isa(a{1}, 'ultidyn')
            error('ctrl:unsupported', 'getGainCrossover of uncertain models is not supported');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);        % genss: current value
        end
        if allsv
            r = ctrl_mex('gaincross', p, double(a{2}), 1);
            Rs = r{1};
            info.out = {r{2}};
        else
            Rs = ctrl_mex('gaincross', p, double(a{2}));
        end

    case 'bandwidth'
        if numel(a) > 2
            error('ctrl:unsupported', 'bandwidth: only bandwidth(sys[, dbdrop])');
        end
        drop = -3;
        if numel(a) == 2
            drop = double(a{2});
            if ~(isscalar(drop) && isreal(drop) && drop < 0)
                error('Control:analysis:bandwidth1', ...
                    'The second input argument of the "bandwidth" command must be a negative real number.');
            end
        end
        if ~isequal(size(a{1}), [1 1])
            error('Control:general:FirstArgSISOModel', ...
                'The first input argument of the "bandwidth" command must be a SISO model.');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        Rs = ctrl_mex('bandwidth', p, drop);

    case {'allmargin', 'margin'}
        % allmargin(L), [Gm, Pm, Wcg, Wcp] = margin(L) for models only
        if numel(a) ~= 1 || isnumeric(a{1})
            error('ctrl:unsupported', '%s: only %s(sys)', op, op);
        end
        if strcmp(op, 'margin') && ~isequal(size(a{1}), [1 1])
            error('Control:analysis:margin1', 'MARGIN requires a SISO model.');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        S = ctrl_mex('allmargin', p);
        if strcmp(op, 'allmargin')
            Rs = S;
        else
            % the gain margin closest to 1 (in log scale) and the smallest
            % phase margin; none: Inf and NaN
            [Gm, Wcg] = pickmargin(S.GainMargin, S.GMFrequency, abs(log(S.GainMargin)));
            [Pm, Wcp] = pickmargin(S.PhaseMargin, S.PMFrequency, abs(S.PhaseMargin));
            Rs = Gm;
            info.out = {Pm, Wcg, Wcp};
        end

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

    case 'pade'
        % [num, den] = pade(T, N) | [A, B, C, D] = pade(T, N) | pade(T, N)
        % with one output (MATLAB's pade.m: the numerator). Models with
        % delays do not exist here (no delay properties).
        if numel(a) ~= 2 || ~isnumeric(a{1}) || ~isnumeric(a{2}) || ~isscalar(a{1}) || ~isscalar(a{2})
            error('ctrl:unsupported', 'pade: only pade(T, N) with numeric T, N');
        end
        c = ctrl_mex('pade', double(a{1}), double(a{2}));
        if nout <= 2
            Rs = c{1};
            info.out = c(2);
        else
            s = ctrl_mex('ss', struct('cls', 'tf', 'num', {c(1)}, 'den', {c(2)}, 'Ts', 0));
            Rs = s.A;
            info.out = {s.B, s.C, s.D};
        end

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

    case {'c2d', 'd2c', 'd2d'}
        % c2d(sys, Ts[, method | c2dOptions]), d2c(sys[, method | d2cOptions]),
        % d2d(sys, Ts[, method | d2dOptions]); the result has the input class
        notclass(a{1}, op, {'genss'});
        nfix = 1 + ~strcmp(op, 'd2c');          % sys (and Ts)
        if numel(a) < nfix || numel(a) > nfix + 1 || ~ctrl_ismodel(a{1}) || islftlike(a{1})
            error('ctrl:unsupported', '%s: only %s(ss/tf/zpk%s[, method])', op, op, ...
                repmat(', Ts', 1, nfix - 1));
        end
        method = 'zoh';  w0 = 0;
        if numel(a) == nfix + 1
            if ischar(a{end})
                method = lower(a{end});
            else
                method = a{end}.Method;
                if isprop(a{end}, 'PrewarpFrequency') || isfield(a{end}, 'PrewarpFrequency')
                    w0 = a{end}.PrewarpFrequency;
                end
            end
        end
        codes = struct('zoh', 0, 'foh', 1, 'impulse', 2, 'tustin', 3, 'matched', 4);
        allowed = struct('c2d', {{'zoh', 'foh', 'impulse', 'tustin', 'matched'}}, ...
            'd2c', {{'zoh', 'tustin', 'matched'}}, 'd2d', {{'zoh', 'tustin'}});
        if ~any(strcmp(method, allowed.(op)))
            error('ctrl:unsupported', '%s: method %s is not supported', op, method);
        end
        if ~strcmp(method, 'tustin')
            w0 = 0;
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if strcmp(op, 'c2d') && nout >= 2
            % [sysd, G] = c2d(sys, Ts): G maps [x(0); u(0)] to xd[0]
            if ~strcmp(p.cls, 'ss') || ~strcmp(method, 'zoh')
                error('ctrl:unsupported', 'c2d: the second output only for ss models with zoh');
            end
            nosingular_e(ctrl_mex('ss', p), 'c2d');
        end
        if strcmp(op, 'd2c')
            Rs = ctrl_mex('d2c', p, codes.(method), double(w0));
        else
            Rs = ctrl_mex(op, p, double(a{2}), codes.(method), double(w0));
        end
        if isfield(Rs, 'cls') && isfield(p, 'cls') && ~strcmp(Rs.cls, p.cls)
            Rs = ctrl_mex(p.cls, Rs);
        end
        if strcmp(op, 'c2d') && nout >= 2
            nd = size(Rs.A, 1);
            info.out = {[eye(nd), zeros(nd, size(Rs.B, 2))]};
        end

    case 'freqresp'
        % [H, w] = freqresp(sys, w[, units]); H ny-by-nu-by-nw (ny-by-nu
        % for one frequency); MATLAB R2019b returns w in rad/TimeUnit
        % [H, w] = freqresp(sys): MATLAB's automatic grid (ctrl_fgrid.c)
        if numel(a) > 3 || (numel(a) >= 2 && ~isnumeric(a{2})) || ...
                (numel(a) == 3 && isempty(a{2}))
            error('ctrl:unsupported', 'freqresp: only freqresp(sys) and freqresp(sys, w[, units])');
        end
        scale = 1;
        if numel(a) == 3
            scale = freq_units(a{3});
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);
        end
        if numel(a) < 2 || isempty(a{2})
            w = ctrl_mex('freqgrid', p, [], 'freqresp')';
        else
            w = double(a{2}(:)') * scale;
        end
        Rs = ctrl_mex('freqresp', p, w);
        info.out = {w(:)};

    case 'step'
        % [y, t, x] = step(sys), step(sys, Tfinal), step(sys, t); y is
        % nt-by-ny-by-nu, t a column, x nt-by-nx-by-nu (ss models)
        if numel(a) > 2 || (numel(a) == 2 && ~isnumeric(a{2})) || isnumeric(a{1})
            error('ctrl:unsupported', 'step: only step(sys), step(sys, Tfinal) and step(sys, t)');
        end
        if nout >= 3 && ~isa(a{1}, 'ss')
            error('ctrl:unsupported', 'step: the state trajectory needs an ss model');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);
        end
        mode = [];
        if numel(a) == 2
            mode = double(a{2}(:));
        end
        c = ctrl_mex('step', p, mode, double(nout >= 3));
        Rs = c{1};
        info.out = c(2:3);

    case 'stepinfo'
        Rs = stepinfo_eval(a, reg);

    case 'prescale'
        % [scaledsys, info] = prescale(sys[, {fmin, fmax}]) for ss models;
        % info: SL, SR (scalings), Freqs, RelAcc (C's accuracy estimate)
        if numel(a) > 2 || ~isa(a{1}, 'ss') || islftlike(a{1}) || ...
                (numel(a) == 2 && ~(iscell(a{2}) && numel(a{2}) == 2))
            error('ctrl:unsupported', 'prescale: only prescale(ss[, {fmin, fmax}])');
        end
        band = [];
        if numel(a) == 2
            band = double([a{2}{:}]);
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        c = ctrl_mex('prescale', p, band);
        Rs = c{1};
        if nout >= 2
            info.out = {struct('SL', c{2}, 'SR', c{3}, 'Freqs', c{4}, 'RelAcc', c{5})};
        end

    case 'sigma'
        % sigma(sys), sigma(sys, {wmin, wmax}), sigma(sys, [], type): MATLAB's
        % automatic grid (ctrl_fgrid.c)
        if numel(a) > 3 || (numel(a) >= 2 && ~isnumeric(a{2}) && ...
                ~(iscell(a{2}) && numel(a{2}) == 2))
            error('ctrl:unsupported', 'sigma: only sigma(sys[, w | {wmin, wmax} | []][, type])');
        end
        [p, reg] = ctrl_pack(a{1}, reg);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);
        end
        type = 0;
        if numel(a) == 3
            type = a{3};
        end
        if numel(a) < 2 || (isnumeric(a{2}) && isempty(a{2}))
            w = ctrl_mex('freqgrid', p, [], 'sigma')';
        elseif iscell(a{2})
            w = ctrl_mex('freqgrid', p, double([a{2}{:}]), 'sigma')';
        else
            w = double(a{2}(:)');
        end
        Rs = ctrl_mex('sigma', p, w, type);
        info.out = {w(:)};

    case 'mussv'
        % [bounds, muinfo] = mussv(M, blk[, opt]); M: double (nr-by-nc or
        % nr-by-nc-by-N), frd, or ss/tf/zpk (MATLAB's grid; frd results:
        % bounds at the grid points only, as MATLAB).
        % opt: 'f' fast upper bound (with real blocks; complex structures
        % use the default path, which is fast there), 'U' cheap lower
        % bound; other option letters are accepted and have no effect.
        % ctrl extension for a model M (ss/tf/zpk):
        %   [bnds, wpk, cert] = mussv(M, blk[, opt], 'peak')
        % bnds = [ub lb] (1-by-2) brackets the peak over ALL frequencies
        % (w = Inf included): mu(M(jw)) <= ub at every w when cert is true
        % (complex blocks; frequency-interval certificate, ub at most
        % 1e-4 above the bound at wpk), lb = lower bound at wpk. With real
        % blocks cert is false and ub is the refined peak of the sweep.
        if numel(a) >= 3 && ischar(a{end}) && strcmpi(a{end}, 'peak')
            a(end) = [];
            if numel(a) < 2 || numel(a) > 3 || (numel(a) == 3 && ~ischar(a{3}))
                error('ctrl:unsupported', 'mussv: only mussv(M, blk[, opt], ''peak'')');
            end
            if ~ctrl_ismodel(a{1}) || islftlike(a{1}) || isa(a{1}, 'frd')
                error('ctrl:unsupported', 'mussv(..., ''peak''): M must be ss, tf or zpk');
            end
            blk = double(a{2});
            mu_checkblk(blk, 'mussv');
            [p, reg] = ctrl_pack(a{1}, reg);
            c = ctrl_mex('mupeak', p, blk);
            Rs = c{1};
            info.out = {c{2}, c{3}};
            return
        end
        if numel(a) < 2 || numel(a) > 3 || (numel(a) == 3 && ~ischar(a{3}))
            error('ctrl:unsupported', 'mussv: only mussv(M, blk[, opt])');
        end
        blk = double(a{2});
        mu_checkblk(blk, 'mussv');
        opt = '';
        if numel(a) == 3
            opt = a{3};
        end
        [H, fr, reg] = mu_resp(a{1}, reg);
        [nrb, ncb] = mu_size(blk);
        if size(H, 1) ~= nrb || size(H, 2) ~= ncb
            error('Robust:analysis:Mussvcalc2IncomBlk', ...
                'The dimensions of matrix are incompatible with the BLK dimensions.');
        end
        c = ctrl_mex('mussv', H, blk, opt);
        if isempty(fr)
            Rs = c{1};
            mi = {c{1}, c{2}, c{4}, c{3}, c{5}, blk};
        else
            Rs = frd_data(c{1}, fr);
            mi = {Rs, frd_data(c{2}, fr), frd_data(c{4}, fr), frd_data(c{3}, fr), ...
                frd_data(c{5}, fr), blk};
        end
        info.out = {struct('cls', 'fields', 'names', ...
            {{'bnds', 'dvec', 'pvec', 'gvec', 'sens', 'blk'}}, 'vals', {mi})};

    case 'loopsens'
        % loops = loopsens(P, C): struct with Si Ti Li So To Lo PSi CSo
        % Poles Stable. The closed-loop outputs are ss (genss/uss when an
        % operand is); Li = C*P and Lo = P*C keep MATLAB's product class.
        if numel(a) ~= 2
            error('ctrl:unsupported', 'loopsens: only loopsens(P, C)');
        end
        for i = 1:2
            if ~(isnumeric(a{i}) || ctrl_ismodel(a{i})) || isa(a{i}, 'frd')
                error('ctrl:unsupported', 'loopsens: P and C must be numeric, ss, tf, zpk, genss or uss');
            end
        end
        [P, reg] = pack_all(a, reg);
        c = ctrl_mex('loopsens', P{1}, P{2});
        Li = ctrl_mex('mtimes', P{2}, P{1});
        Lo = ctrl_mex('mtimes', P{1}, P{2});
        Rs = struct('cls', 'fields', 'names', ...
            {{'Si', 'Ti', 'Li', 'So', 'To', 'Lo', 'PSi', 'CSo', 'Poles', 'Stable'}}, ...
            'vals', {{c{1}, c{2}, Li, c{3}, c{4}, Lo, c{5}, c{6}, real_if(c{7}), c{8}}});

    case 'diskmargin'
        % [DM, MM] = diskmargin(L[, sigma]); MMIO = diskmargin(P, C[, sigma])
        % (R2019b: (P, C) has one output). A numeric scalar second argument
        % is the skew sigma (MATLAB's E).
        if isempty(a) || numel(a) > 3
            error('ctrl:unsupported', 'diskmargin: only (L[, sigma]) or (P, C[, sigma])');
        end
        for i = 1:numel(a)
            if ~(isnumeric(a{i}) || (ctrl_ismodel(a{i}) && ~islftlike(a{i}) && ~isa(a{i}, 'frd')))
                error('ctrl:unsupported', 'diskmargin: only ss, tf, zpk and numeric arguments');
            end
        end
        io = numel(a) == 3 || (numel(a) == 2 && ~(isnumeric(a{2}) && isscalar(a{2})));
        if io
            if nout > 2
                error('MATLAB:nargoutchk:tooManyOutputs', 'Too many output arguments.');
            elseif nout == 2
                error('ctrl:unsupported', 'diskmargin(P, C): one output (MMIO)');
            end
            sg = 0;
            if numel(a) == 3
                sg = dm_sigma(a{3});
            end
            [P, reg] = pack_all(a(1:2), reg);
            Rs = struct('cls', 'struct', 'val', ctrl_mex('diskmargin_io', P{1}, P{2}, sg));
        else
            if nout > 2
                error('MATLAB:nargoutchk:tooManyOutputs', 'Too many output arguments.');
            end
            sg = 0;
            if numel(a) == 2
                sg = dm_sigma(a{2});
            end
            [p, reg] = ctrl_pack(a{1}, reg);
            c = ctrl_mex('diskmargin', p, sg);
            Rs = struct('cls', 'struct', 'val', c{1});
            info.out = {struct('cls', 'struct', 'val', c{2})};
        end

    case 'robstab'
        % [stabmarg, wcu, info] = robstab(usys): uss with ultidyn blocks
        % (GainBounded), no options
        if numel(a) ~= 1
            error('ctrl:unsupported', 'robstab: only robstab(usys) (no options)');
        end
        x = a{1};
        if ~isa(x, 'uss')
            error('ctrl:unsupported', 'robstab: only uss models');
        end
        [p, reg] = ctrl_pack(x, reg);
        names = cell(1, numel(p.blk));
        bnd = ones(1, numel(p.blk));
        for i = 1:numel(p.blk)
            names{i} = reg.names{p.blk(i).id};
            ob = reg.objs{p.blk(i).id};
            if p.blk(i).type ~= 3 || ~isa(ob, 'ultidyn')
                error('ctrl:unsupported', 'robstab: only ultidyn uncertainty is supported');
            end
            if ~strcmpi(ob.Type, 'GainBounded')
                error('ctrl:unsupported', 'robstab: only GainBounded ultidyn blocks are supported');
            end
            bnd(i) = ob.Bound;
        end
        if numel(unique(p.occ)) ~= numel(p.occ)
            error('ctrl:unsupported', 'robstab: repeated uncertain blocks are not supported');
        end
        c = ctrl_mex('robstab', p, bnd);
        Rs = struct('cls', 'fields', 'names', {{'LowerBound', 'UpperBound', 'CriticalFrequency'}}, ...
            'vals', {{c{1}, c{2}, c{3}}});
        wcu = struct('cls', 'fields', 'names', {names}, 'vals', {c{4}});
        sens = struct('cls', 'fields', 'names', {names}, 'vals', {num2cell(NaN(1, numel(names)))});
        inf2 = struct('cls', 'fields', 'names', ...
            {{'Model', 'Frequency', 'Bounds', 'WorstPerturbation', 'Sensitivity'}}, ...
            'vals', {{1, c{3}, [c{1}, c{2}], wcu, sens}});
        info.out = {wcu, inf2};

    case 'mussvextract'
        % [VDelta, VSigma, VLmi] = mussvextract(muinfo), muinfo from mussv
        % (double arrays or frd)
        if numel(a) ~= 1 || ~isstruct(a{1}) || ...
                ~all(isfield(a{1}, {'bnds', 'dvec', 'pvec', 'gvec', 'blk'}))
            error('ctrl:unsupported', 'mussvextract: only mussvextract(muinfo)');
        end
        mi = a{1};
        blk = double(mi.blk);
        mu_checkblk(blk, 'mussvextract');
        fr = [];
        if isa(mi.bnds, 'frd')
            fr = struct('w', mi.bnds.Frequency, 'Ts', mi.bnds.Ts, 'unit', mi.bnds.FrequencyUnit);
            c = ctrl_mex('mussvextract', blk, mi.bnds.ResponseData, mi.dvec.ResponseData, ...
                mi.gvec.ResponseData, mi.pvec.ResponseData);
        else
            c = ctrl_mex('mussvextract', blk, double(mi.bnds), double(mi.dvec), ...
                double(mi.gvec), double(mi.pvec));
        end
        if ~isempty(fr)
            for k = 1:numel(c)
                c{k} = frd_data(c{k}, fr);
            end
        end
        Rs = c{1};
        info.out = {struct('cls', 'fields', 'names', ...
            {{'DLeft', 'DRight', 'GLeft', 'GMiddle', 'GRight'}}, 'vals', {c(2:6)}), ...
            struct('cls', 'fields', 'names', {{'Dr', 'Dc', 'Grc', 'Gcr'}}, 'vals', {c(7:10)})};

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
function [H, fr, reg] = mu_resp(x, reg)
% frequency response data of a mussv argument; fr: [] (double) or the
% frequency data of the frd results
fr = [];
if isnumeric(x)
    H = double(x);
elseif isa(x, 'frd')
    H = x.ResponseData;
    fr = struct('w', x.Frequency, 'Ts', x.Ts, 'unit', x.FrequencyUnit);
elseif ctrl_ismodel(x) && ~islftlike(x)
    [p, reg] = ctrl_pack(x, reg);
    w = ctrl_mex('mugrid', p);
    H = ctrl_mex('freqresp', p, w');
    fr = struct('w', w, 'Ts', x.Ts, 'unit', 'rad/TimeUnit');
else
    error('ctrl:unsupported', 'mussv: the matrix must be double, frd, ss, tf or zpk');
end
end

function sg = dm_sigma(v)
if ~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ~isfinite(v)
    error('ctrl:unsupported', 'diskmargin: the skew must be a real scalar');
end
sg = double(v);
end

function [nr, nc] = mu_size(blk)
% M is nr-by-nc for the block structure blk
r = abs(blk(:, 1));
c = blk(:, 2);
c(c == 0) = r(c == 0);
nr = sum(c);
nc = sum(r);
end

function mu_checkblk(blk, op)
if size(blk, 2) ~= 2 || isempty(blk) || any(blk(:) ~= round(blk(:)))
    error('ctrl:unsupported', '%s: the block structure must be an n-by-2 integer matrix', op);
end
if any(blk(:, 2) == 0 & abs(blk(:, 1)) > 1)
    error('ctrl:unsupported', '%s: repeated scalar blocks [k 0], k > 1, are not supported yet', op);
end
end

function s = frd_data(v, fr)
s = struct('cls', 'frd', 'resp', v, 'w', fr.w, 'Ts', fr.Ts, 'unit', fr.unit);
end

function k = freq_units(u)
% factor from the given frequency units to rad/TimeUnit (seconds)
if ~ischar(u)
    error('ctrl:unsupported', 'freqresp: the units must be a character vector');
end
switch lower(u)
    case {'rad/s', 'rad/timeunit'}
        k = 1;
    case {'hz', 'cycles/timeunit'}
        k = 2 * pi;
    case 'khz'
        k = 2e3 * pi;
    case 'mhz'
        k = 2e6 * pi;
    case 'ghz'
        k = 2e9 * pi;
    case 'rpm'
        k = 2 * pi / 60;
    otherwise
        error('ctrl:unsupported', 'freqresp: frequency units ''%s'' are not supported', u);
end
end

function [v, w] = pickmargin(vals, freqs, key)
% margin: the entry with the smallest key (the first on ties), as MATLAB
if isempty(vals)
    v = Inf;
    w = NaN;
    return;
end
[~, i] = min(key);
v = vals(i);
w = freqs(i);
end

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

% ---------------------------------------------------- block values ---
function k = block_index(p, reg, name)
% index into p.blk of the block called name ([] if none)
k = [];
id = find(strcmp(reg.names, name), 1);
if ~isempty(id)
    k = find([p.blk.id] == id, 1);
end
end

function s = block_ss(b, Ts)
s = ctrl_mex('copy', struct('cls', 'ss', 'A', zeros(0), 'B', zeros(0, b.nu), ...
    'C', zeros(b.ny, 0), 'D', b.value, 'E', [], 'Ts', Ts));
end

function v = block_value_of(x)
% numeric value of a block value argument: matrix, static model or
% tunable block
if isnumeric(x) || islogical(x)
    v = full(double(x));
    return;
end
if isa(x, 'tunableGain')
    q = ctrl_pack(x);
    v = q.blk(1).value;
    return;
end
if ctrl_ismodel(x) && ~islftlike(x)
    s = ctrl_mex('ss', ctrl_pack(x));
    if size(s.A, 1) ~= 0 || ~isempty(s.E)
        error('ctrl:unsupported', 'block values must be static');
    end
    v = s.D;
    return;
end
error('ctrl:unsupported', 'block value of class %s is not supported', class(x));
end

function c = struct_pairs(st)
f = fieldnames(st);
c = cell(1, 2 * numel(f));
for i = 1:numel(f)
    c{2*i-1} = f{i};
    c{2*i} = st.(f{i});
end
end

function p = set_values(p, reg, pairs, strict)
% setBlockValue for name/value pairs; unknown names error when strict
% (MATLAB: setBlockValue(M, name, v)) and are ignored otherwise (struct)
for i = 1:2:numel(pairs)
    k = block_index(p, reg, pairs{i});
    if isempty(k)
        if strict
            error('Control:lftmodel:BlockName3', ...
                'The character vector "%s" does not match any block name.', pairs{i});
        end
        continue;
    end
    v = block_value_of(pairs{i + 1});
    if ~isequal(size(v), [p.blk(k).ny, p.blk(k).nu])
        error('Control:lftmodel:setValue2', ...
            'I/O size of specified value for block "%s" does not match block I/O size.', pairs{i});
    end
    p = ctrl_mex('setBlockValue', p, p.blk(k).id, v);
end
end

% ----------------------------------------------- analysis-point transfers --
function [Rs, reg] = ap_transfer(op, a, reg)
% getLoopTransfer(T, locs[, sign[, openings]]), getIOTransfer(T, in, out
% [, openings]), getSensitivity / getCompSensitivity(T, locs[, openings])
x = a{1};
[p, reg] = ctrl_pack(x, reg);
if ~isstruct(p) || ~isfield(p, 'M') || ~strcmp(p.cls, 'genss')
    error('ctrl:unsupported', '%s is supported for genss models only', op);
end
switch op
    case 'getIOTransfer'
        if numel(a) < 3 || numel(a) > 4
            error('ctrl:unsupported', 'getIOTransfer: only (T, in, out[, openings])');
        end
        IN = ap_signals(x, p, reg, a{2}, 'in');
        OUT = ap_signals(x, p, reg, a{3}, 'out');
        OPEN = ap_signals(x, p, reg, optarg(a, 4), 'ap');
        Rs = ctrl_mex(op, p, IN, OUT, OPEN);
    case 'getLoopTransfer'
        if numel(a) < 2 || numel(a) > 4
            error('ctrl:unsupported', 'getLoopTransfer: only (T, locs[, sign[, openings]])');
        end
        sg = 1;
        if numel(a) >= 3 && ~isempty(a{3})
            sg = a{3};
            if ~isnumeric(sg) || ~isscalar(sg) || abs(sg) ~= 1
                error('ctrl:unsupported', 'getLoopTransfer: sign must be +1 or -1');
            end
        end
        LOC = ap_signals(x, p, reg, a{2}, 'ap');
        OPEN = ap_signals(x, p, reg, optarg(a, 4), 'ap');
        Rs = ctrl_mex(op, p, LOC, double(sg), OPEN);
    otherwise
        if numel(a) < 2 || numel(a) > 3
            error('ctrl:unsupported', '%s: only (T, locs[, openings])', op);
        end
        LOC = ap_signals(x, p, reg, a{2}, 'ap');
        OPEN = ap_signals(x, p, reg, optarg(a, 3), 'ap');
        Rs = ctrl_mex(op, p, LOC, OPEN);
end
end

function v = optarg(a, k)
v = {};
if numel(a) >= k
    v = a{k};
end
end

function S = ap_signals(x, p, reg, names, mode)
% I/O and analysis-point names -> n-by-3 [kind blockid ch] for ctrl_mex
%   'in'  : input names of x, else injection at an analysis point (kind 1)
%   'out' : output names of x, else measurement at a point (kind 2: the
%           signal arriving at the point)
%   'ap'  : analysis-point locations only (kind 1)
% A name selects one channel ('u', 'u(2)') or all channels of a vector
% signal ('u' for 'u(1)', 'u(2)').
if ischar(names)
    names = {names};
elseif isstring(names)
    names = cellstr(names);
end
S = zeros(0, 3);
kind = 1;
if strcmp(mode, 'out')
    kind = 2;
end
for i = 1:numel(names)
    n = names{i};
    hit = zeros(0, 3);
    if ~strcmp(mode, 'ap')
        if strcmp(mode, 'in')
            ext = x.InputName;
        else
            ext = x.OutputName;
        end
        k = match_names(n, ext);
        hit = [zeros(numel(k), 2), k(:)];
    end
    if isempty(hit)
        for b = 1:numel(p.blk)
            if p.blk(b).type ~= 2
                continue;
            end
            k = match_names(n, ap_locations(reg, p.blk(b)));
            if ~isempty(k)
                hit = [repmat([kind, p.blk(b).id], numel(k), 1), k(:)];
                break;
            end
        end
    end
    if isempty(hit)
        error('Control:lftmodel:getTransfer91', ...
            'The name "%s" does not match any analysis point location or I/O name of the model.', n);
    end
    S = [S; hit]; %#ok<AGROW>
end
end

function locs = ap_locations(reg, b)
obj = reg.objs{b.id};
if isa(obj, 'AnalysisPoint') || (isstruct(obj) && isfield(obj, 'Location'))
    locs = cellstr(obj.Location);
elseif b.ny == 1
    locs = reg.names(b.id);
else
    locs = arrayfun(@(i) sprintf('%s(%d)', reg.names{b.id}, i), 1:b.ny, 'UniformOutput', false);
end
locs = reshape(locs, 1, []);
end

function k = match_names(n, list)
% exact name, else the channels n(1), n(2), ... in index order
list = cellstr(list);
k = find(strcmp(list, n));
if ~isempty(k) || isempty(n)
    return;
end
tok = regexp(list, ['^' regexptranslate('escape', n) '\((\d+)\)$'], 'tokens', 'once');
idx = zeros(1, 0);
k = zeros(1, 0);
for i = 1:numel(tok)
    if ~isempty(tok{i})
        k(end+1) = i; %#ok<AGROW>
        idx(end+1) = str2double(tok{i}{1}); %#ok<AGROW>
    end
end
[~, o] = sort(idx);
k = k(o);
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
cplx = @(x) (isnumeric(x) && ~isreal(x)) || (iscell(x) && any(cellfun(@(y) ~isreal(y), x(:))));
if any(cellfun(cplx, a)) || ~isreal(E)
    error('ctrl:unsupported', '%s: models with complex data are not supported', op);
end
if strcmp(op, 'ss')
    % MATLAB rejects Inf and NaN in the state-space matrices
    names = {'a', 'b', 'c', 'd'};
    m = [a(1:min(4, numel(a))), {E}];
    names = [names(1:numel(m) - 1), {'e'}];
    for i = 1:numel(m)
        if isnumeric(m{i}) && ~all(isfinite(m{i}(:)))
            error('Control:ltiobject:ssProperties6', ...
                'The value of the "%s" property must be a numeric array without any Inf''s or NaN''s.', ...
                names{i});
        end
    end
end
s = ctor_num(op, a);
if strcmp(op, 'tf') && isfield(s, 'den')
    % MATLAB: a denominator with Inf/NaN coefficients gives NaN/1
    for i = 1:numel(s.den)
        if ~all(isfinite(s.den{i}(:)))
            s.num{i} = NaN;
            s.den{i} = 1;
        end
    end
end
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

% ------------------------------------------------------------------------
function S = stepinfo_eval(a, reg)
% stepinfo(sys, opts...) and stepinfo(y[, t[, yfinal]], opts...);
% opts: 'SettlingTimeThreshold', st, 'RiseTimeLimits', [lo hi];
% stepinfo(sys) gives the characteristics of the exact response (ctrl
% extension 'Method', 'grid': on MATLAB's time grid, as MATLAB)
k = find(cellfun(@ischar, a), 1);
if isempty(k)
    k = numel(a) + 1;
end
pos = a(1:k-1);
opt = a(k:end);
st = 0.02;
rt = [0.1 0.9];
mop = 'stepinfo';
if mod(numel(opt), 2) ~= 0
    error('ctrl:unsupported', 'stepinfo: options come in name/value pairs');
end
for i = 1:2:numel(opt)
    nm = lower(opt{i});
    if strcmp(nm, 'method') && ischar(opt{i+1}) && any(strcmpi(opt{i+1}, {'exact', 'grid'}))
        if strcmpi(opt{i+1}, 'grid')
            mop = 'stepinfo_grid';
        end
        continue;
    end
    v = double(opt{i+1});
    if strncmp(nm, 'settlingtimethreshold', max(numel(nm), 2)) && numel(nm) >= 2
        st = v;
    elseif strncmp(nm, 'risetimelimits', max(numel(nm), 2)) && numel(nm) >= 2
        rt = v(:)';
    else
        error('ctrl:unsupported', 'stepinfo: unknown option ''%s''', opt{i});
    end
end
if isnumeric(pos{1})
    % data form: y ns-by-... ; t ([] = 1:ns); yfinal (default y(end,:))
    y = double(pos{1});
    sz = size(y);
    ns = sz(1);
    Y = reshape(y, ns, []);
    if numel(sz) == 2
        osz = [sz(2) 1];
    else
        osz = sz(2:end);
    end
    t = [];
    if numel(pos) >= 2
        t = double(pos{2}(:));
    end
    if numel(pos) >= 3 && ~isempty(pos{3})
        yf = double(pos{3}(:)');
    else
        yf = Y(end, :);
    end
    if numel(yf) == 1 && size(Y, 2) > 1
        yf = repmat(yf, 1, size(Y, 2));
    end
    S = ctrl_mex('stepinfo_data', Y, t, yf, st, rt, 0);
    S = reshape(S, osz);
    if isvector(y) && size(y, 1) == 1      % a row vector is one response
        S = ctrl_mex('stepinfo_data', y(:), t, y(end), st, rt, 0);
    end
else
    if numel(pos) > 1
        error('ctrl:unsupported', 'stepinfo: only stepinfo(sys, options)');
    end
    [p, ~] = ctrl_pack(pos{1}, reg);
    if islftlike(pos{1})
        p = ctrl_mex('getValue', p);
    end
    S = ctrl_mex(mop, p, st, rt);
end
end
