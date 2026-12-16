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
op = char(op);
a = cellfun(@str2chr, varargin, 'UniformOutput', false);   % "..." as '...'
nout = 1;                         % 'op:n' = call with n outputs
k = find(op == ':', 1);
if ~isempty(k)
    nout = str2double(op(k+1:end));
    op = op(1:k-1);
end
% tzero(A, B, C, D[, E]): the transmission zeros of that state-space model
if strcmp(op, 'tzero') && any(numel(a) == [4 5]) && all(cellfun(@isnumeric, a))
    E = [];
    if numel(a) == 5
        E = double(a{5});
    end
    a = {ctrl_unpack(ctrl_mex('ss', struct('cls', 'ss', 'A', double(a{1}), 'B', double(a{2}), ...
        'C', double(a{3}), 'D', double(a{4}), 'E', E, 'Ts', 0)))};
end
% plain numeric operands (no model object): MATLAB's own double rules
% (round 19, classes/*/double)
if ~isempty(a) && all(cellfun(@(x) ~isobject(x), a)) && isnumeric(a{1})
    [done, Rs, info] = numeric_op(op, a, nout, info);
    if done
        return;
    end
end
lftops = {'plus', 'minus', 'mtimes', 'horzcat', 'vertcat', 'append', 'blkdiag', ...
    'series', 'parallel', 'feedback', 'uminus', 'index', 'getValue', 'nominal', ...
    'setBlockValue', 'setgain', 'getBlockValue', 'order', 'connect', 'genss', 'getprop', ...
    'size', 'length', 'numel', 'ndims', 'isempty', 'ss', 'tf', 'zpk', ...
    'pole', 'isstable', 'dcgain', 'evalfr', 'sigma', 'norm', 'gram', 'ctrb', 'obsv', ...
    'ssdata', 'dssdata', 'tfdata', 'zpkdata', 'isreal', 'isfinite', 'getPeakGain', ...
    'tzero', 'zero', 'damp', 'setValue', 'getLoopTransfer', 'getIOTransfer', ...
    'getSensitivity', 'getCompSensitivity', 'c2d', 'd2c', 'd2d', 'freqresp', 'step', ...
    'stepinfo', 'getGainCrossover', 'loopsens', 'robstab', 'diskmargin', 'allmargin', ...
    'margin', 'bandwidth', 'pade', 'hasdelay', 'hasInternalDelay', 'totaldelay'};
if any(strcmp(op, {'minreal', 'sminreal', 'inv'})) && ~isempty(a) && islftlike(a{1})
    [Rs, reg] = lft_reduce(op, a, reg);
    return;
end
if strcmp(op, 'prescale') && ~isempty(a) && ctrl_ismodel(a{1}) && ~isa(a{1}, 'ss')
    % prescale is an ss method only (N4 classes/prescale: tf, zpk, genss,
    % uss and lone blocks give MATLAB:UndefinedFunction)
    error('MATLAB:UndefinedFunction', ...
        'Undefined function ''prescale'' for input arguments of type ''%s''.', class(a{1}));
end
if any(cellfun(@islftlike, a)) && ~any(strcmp(op, lftops))
    error('ctrl:unsupported', '%s of genss/uss models is not supported', op);
end
% genss/uss with time delays (delay blocks in the C LFT data, ctrl_pack):
% the frequency and time functions work on the current value, a delayed ss
vops = {'freqresp', 'evalfr', 'step', 'stepinfo', 'dcgain', 'sigma', 'norm', 'getPeakGain', ...
    'bandwidth', 'getGainCrossover', 'margin', 'allmargin', 'pole', 'zero', 'tzero', 'damp', ...
    'isstable', 'hasInternalDelay', 'totaldelay'};
if ~isempty(a) && lft_dly(a{1}) && (any(strcmp(op, vops)) || ...
        (any(strcmp(op, {'ss', 'tf', 'zpk'})) && numel(a) == 1 && ...
        (isa(a{1}, 'genss') || strcmp(op, 'ss'))))
    [p, reg] = ctrl_pack(a{1}, reg);
    a{1} = ctrl_unpack(ctrl_mex('getValue', p), reg);
end
% time delays (ss/tf/zpk with InputDelay, OutputDelay, IODelay or
% internal delays): delay algebra in C (ctrl_dsys_ops.c)
dops = {'plus', 'minus', 'mtimes', 'horzcat', 'vertcat', 'append', 'blkdiag', ...
    'series', 'parallel', 'feedback', 'lft', 'uminus', 'index', 'ss', 'tf', 'zpk', ...
    'order', 'minreal', 'sminreal', 'inv', 'getValue', 'absorbDelay', 'mrdivide', ...
    'mldivide', 'mpower'};
% queries on the zero-delay model (MATLAB: pole, zero, ssdata, ... ignore
% the delays; tfdata/zpkdata absorb discrete internal delays)
qops = {'pole', 'zero', 'tzero', 'damp', 'dcgain', 'ssdata', 'dssdata', 'ctrb', 'obsv', ...
    'isproper', 'isreal', 'isfinite', 'isstable', 'tfdata', 'zpkdata', 'size', 'length', ...
    'numel', 'ndims', 'isempty', 'gram'};
if any(strcmp(op, qops)) && ~isempty(a) && has_dly(a{1})
    [p, reg] = ctrl_pack(a{1}, reg, true);
    if dint(p) && strcmp(op, 'gram')
        % classes/gram/ss_intdelay: MATLAB errors
        error('Control:general:NotSupportedInternalDelays', ['The "gram" command cannot be ' ...
            'used for models with internal delays.']);
    end
    if dint(p)
        if strcmp(op, 'isstable')
            error('Control:analysis:isstable1', ['The "isstable" command cannot assess the ' ...
                'stability of models with internal delays. Use the "step" or "impulse" ' ...
                'command to assess stability.']);
        end
        if any(strcmp(op, {'tfdata', 'zpkdata'}))
            if p.Ts == 0
                if strcmp(op, 'tfdata')
                    error('Control:transformation:tf3', ['State-space models with internal ' ...
                        'delays cannot be converted to transfer function form.']);
                end
                error('Control:transformation:zpk3', ['State-space models with internal ' ...
                    'delays cannot be converted to zero-pole-gain form.']);
            end
            p = ctrl_mex('dabsorb', p, 1);
        end
    end
    a{1} = ctrl_unpack(ctrl_mex('nodelay', p));
end
% frequency functions: discrete delays are absorbed; continuous I/O delays
% leave the gains unchanged; internal delays: exact (bandwidth, crossovers,
% sigma) or not supported (norm, getPeakGain, as in MATLAB)
fops = {'norm', 'getPeakGain', 'bandwidth', 'getGainCrossover', 'sigma'};
if any(strcmp(op, fops)) && ~isempty(a) && has_dly(a{1})
    [p, reg] = ctrl_pack(a{1}, reg, true);
    if p.Ts ~= 0
        a{1} = ctrl_unpack(ctrl_mex('dabsorb', p));
    elseif strcmp(op, 'sigma')
        [Rs, info] = dsigma(p, a, info);
        return;
    else
        q = ctrl_mex('dconvert', p, 'ss');
        if dint(q)
            if any(strcmp(op, {'norm', 'getPeakGain'}))
                error('Control:general:NotSupportedInternalDelaysC', ['The "%s" command cannot ' ...
                    'be used for continuous-time models with internal delays. Use the "pade" ' ...
                    'command to approximate such delays.'], op);
            end
            [Rs, info] = dcross(op, q, a, info);
            return;
        end
        a{1} = ctrl_unpack(ctrl_mex('nodelay', q));
    end
end
if strcmp(op, 'getDelayModel')
    % [H, tau] = getDelayModel(sys): H with inputs [u; w], outputs [y; z]
    % (I/O delays kept, zero on w and z; channel names w1.., z1..)
    if numel(a) ~= 1 || ~ctrl_ismodel(a{1}) || islftlike(a{1})
        error('ctrl:unsupported', 'getDelayModel: only [H, tau] = getDelayModel(sys)');
    end
    if ~isa(a{1}, 'ss')
        error('MATLAB:UndefinedFunction', ...
            'Undefined function ''getDelayModel'' for input arguments of type ''%s''.', class(a{1}));
    end
    [p, reg] = ctrl_pack(a{1}, reg, true);
    tau = zeros(0, 1);
    if isfield(p, 'delay')
        tau = p.delay.tau(:);
        nt = numel(tau);
        [ny, nu] = ctrl_dims(p);
        d = p.delay;
        Ti = zeros(nu, 1);
        To = zeros(ny, 1);
        if ~isempty(d.Ti), Ti = d.Ti(:); end
        if ~isempty(d.To), To = d.To(:); end
        p = rmfield(p, 'delay');
        if any(Ti) || any(To)
            p.delay = struct('Ti', [Ti; zeros(nt, 1)], 'To', [To; zeros(nt, 1)], ...
                'Tio', zeros(0, 0), 'tau', zeros(0, 1));
        end
        if nt > 0
            info.InputName = [repmat({''}, nu, 1); arrayfun(@(k) sprintf('w%d', k), (1:nt)', 'UniformOutput', false)];
            info.OutputName = [repmat({''}, ny, 1); arrayfun(@(k) sprintf('z%d', k), (1:nt)', 'UniformOutput', false)];
            info.InputName(1:nu) = a{1}.InputName;
            info.OutputName(1:ny) = a{1}.OutputName;
        end
    end
    Rs = p;
    info.out = {tau};
    return;
end
if any(strcmp(op, dops)) && any(cellfun(@has_dly, a)) && ~any(cellfun(@islftlike, a))
    [Rs, reg] = delay_op(op, a, reg);
    return;
end

switch op
    case 'connect'
        % connect(blocks..., inputs, outputs[, APs][, connectOptions]); the
        % options also as a struct with the field Simplify
        simp = true;
        if ~isempty(a) && (isstruct(a{end}) || (isobject(a{end}) && ~ctrl_ismodel(a{end})))
            o = ctrl_opts('connect', a(end), {'simp', {'Simplify'}, true});
            simp = logical(o.simp);
            a = a(1:end-1);
        end
        [P, nv, in_src, out_src, reg, vin, zout] = ctrl_connect_plan(a, reg);
        if any(cellfun(@(x) isstruct(x) && isfield(x, 'delay'), P))
            Rs = dconnect(P, nv, in_src, out_src, simp, numel(zout));
        else
            Rs = ctrl_mex('connect', P, nv, in_src, out_src, double(simp));
        end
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
            % tf(uss), zpk(uss), ss/tf/zpk(ultidyn): the nominal value
            % (classes/*/uss, ultidyn: MATLAB accepts them)
            [p, reg] = ctrl_pack(a{1}, reg);
            if isa(a{1}, 'ultidyn') || isa(a{1}, 'uss')
                p = ctrl_mex('getValue', p);
            end
            Rs = ctrl_mex(op, p);
        elseif ~isempty(a) && ischar(a{1})
            Rs = ctrl_mex(op, ctor_var(op, a));  % tf('s'), zpk('z', Ts), ...
        else
            [c, info] = ctor(op, a);
            Rs = ctrl_mex(op, c);
            [Rs, info] = ctor_delays(Rs, info, op);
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
        % time delays of ss/tf/zpk: delay blocks of the LFT data
        [p, reg] = ctrl_pack(a{1}, reg, 'lft');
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
        if numel(P) == 1
            Rs = ctrl_mex('copy', P{1});
        else
            % (not through 'copy': it would turn a delayed operand's LFT
            % data without blocks back into a delayed ss, delay/robust/uss/make)
            Rs = ctrl_mex(mop, P{1}, P{2});
            for i = 3:numel(P)
                Rs = ctrl_mex(mop, Rs, P{i});
            end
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
            error('Control:general:NotSupportedModelsofClass', ...
                'The "sminreal" command cannot be used for models of class "%s".', dclass(p));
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
            bl = p.blk([p.blk.type] ~= 5);      % not the time delays
            nm = reg.names([bl.id]);
            vals = cell(1, numel(bl));
            for i = 1:numel(bl)
                vals{i} = block_ss(bl(i), p.M.Ts);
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
        [p, reg] = ctrl_pack(a{1}, reg, true);
        z = double(a{2});
        if ~isscalar(z)
            error('ctrl:unsupported', 'evalfr: only a scalar point');
        end
        if isfield(p, 'delay')
            Rs = ctrl_mex('devalfr', p, real(z), imag(z));    % exp(-T s) exactly
        else
            Rs = ctrl_mex('evalfr', p, real(z), imag(z));
        end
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
            notclass(a{1}, op, {'tf', 'zpk', 'tunableGain', 'AnalysisPoint', 'ultidyn'});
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
        [p, reg] = ctrl_pack(a{1}, reg);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);        % genss: current value; uss: nominal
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
        [p, reg] = pack_value(a{1}, reg);       % genss/uss: current / nominal value
        Rs = ctrl_mex('bandwidth', p, drop);

    case {'allmargin', 'margin'}
        % allmargin(L), [Gm, Pm, Wcg, Wcp] = margin(L) for models, with the
        % R2024a option 'Focus', [fmin fmax] (rad/TimeUnit): only the
        % margins at frequencies in the band
        if isempty(a) || ~ctrl_ismodel(a{1})
            error('ctrl:unsupported', '%s: only %s(sys[, ''Focus'', [fmin fmax]])', op, op);
        end
        o = ctrl_opts(op, a(2:end), {'focus', {'Focus'}, []});
        if strcmp(op, 'margin') && ~isequal(size(a{1}), [1 1])
            error('Control:analysis:margin1', 'MARGIN requires a SISO model.');
        end
        if has_dly(a{1})
            [p, reg] = ctrl_pack(a{1}, reg, true);
            if p.Ts ~= 0
                S = ctrl_mex('allmargin', ctrl_mex('dabsorb', p));     % exact
                if dint(p)
                    [S.Stable] = deal(NaN);         % MATLAB: internal delays
                end
            else
                S = dmargins(p);
            end
        else
            [p, reg] = pack_value(a{1}, reg);   % genss/uss: current / nominal value
            S = ctrl_mex('allmargin', p);
        end
        if ~isempty(o.focus)
            f = double(o.focus);
            if numel(f) ~= 2 || ~isreal(f) || any(isnan(f)) || f(1) < 0 || f(2) <= f(1)
                error('ctrl:arg', '%s: Focus must be [fmin fmax] with 0 <= fmin < fmax', op);
            end
            S = focus_margins(S, f);
        end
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
        % with one output (MATLAB's pade.m: the numerator).
        % sysx = pade(sys[, N]), pade(sys, Ni, No, Nio) (tf/zpk),
        % pade(sys, Ni, No, Nu) (ss, Nu for the internal delays): every
        % delay replaced by its Pade approximation of that order (scalar
        % or one per delay; Inf keeps the delay); N defaults to 1, a
        % vector N gives the input-delay orders (the others Inf); the
        % result has the class of sys (ctrl_delay.c).
        if ~isempty(a) && ctrl_ismodel(a{1})
            [Rs, reg] = pade_sys(a, reg);
        else
            if numel(a) ~= 2 || ~isnumeric(a{1}) || ~isnumeric(a{2}) || ~isscalar(a{1}) || ~isscalar(a{2})
                error('ctrl:unsupported', 'pade: only pade(T, N) and pade(sys, N...)');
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
        end

    case 'exp'
        % exp(-T*s): a pure delay (tf with OutputDelay T, MATLAB)
        one(a, 'exp');
        Rs = exp_delay(a{1}, reg);

    case 'absorbDelay'
        one(a, 'absorbDelay');
        [Rs, reg] = ctrl_pack(a{1}, reg);     % no delays: the same model

    case 'hasdelay'
        one(a, 'hasdelay');
        if ~ctrl_ismodel(a{1})
            error('ctrl:unsupported', 'hasdelay: the argument must be a model');
        end
        if any(strcmp(class(a{1}), {'ss', 'tf', 'zpk'}))
            [p, reg] = ctrl_pack(a{1}, reg, true);
            Rs = ctrl_mex('hasdelay', p);
        elseif any(strcmp(class(a{1}), {'genss', 'uss'}))
            % delay blocks in the LFT data (ctrl_pack)
            [p, reg] = ctrl_pack(a{1}, reg);
            Rs = isfield(p, 'blk') && ~isempty(p.blk) && any([p.blk.type] == 5);
        else
            Rs = false;
        end

    case 'hasInternalDelay'
        one(a, 'hasInternalDelay');
        if ~ctrl_ismodel(a{1})
            error('ctrl:unsupported', 'hasInternalDelay: the argument must be a model');
        end
        if isa(a{1}, 'tf') || isa(a{1}, 'zpk')
            % MATLAB (ref_delay): true when an IODelay is nonzero
            [p, reg] = ctrl_pack(a{1}, reg, true);
            Rs = isfield(p, 'delay') && any(p.delay.Tio(:));
        elseif isa(a{1}, 'ss')
            [p, reg] = ctrl_pack(a{1}, reg, true);
            Rs = isfield(p, 'delay') && ~isempty(p.delay.tau);
        else
            ctrl_delays(a{1});
            Rs = false;
        end

    case 'totaldelay'
        % input + output (+ I/O) delays per channel; ss with internal
        % delays: not defined here
        one(a, 'totaldelay');
        if ~ctrl_ismodel(a{1}) || islftlike(a{1})
            error('ctrl:unsupported', 'totaldelay: only ss, tf and zpk models');
        end
        [p, reg] = ctrl_pack(a{1}, reg, true);
        if isfield(p, 'delay') && ~isempty(p.delay.tau)
            error('Control:general:NotSupportedInternalDelays', ...
                'The "totaldelay" command cannot be used for models with internal delays.');
        end
        Rs = ctrl_mex('totaldelay', p);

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
        % d2d(sys, Ts[, method | d2dOptions]); the options also as name/value
        % pairs or a struct, by every name used since R2019b. The result has
        % the input class. FractDelayApproxOrder / ThiranOrder, DelayModeling
        % and Consistency concern time delays, which ctrl does not model
        % (ctrl_pack rejects them), so they are accepted and have no effect.
        notclass(a{1}, op, {'genss'});
        if strcmp(op, 'c2d')
            % N4 classes/c2d: MATLAB rejects uss and lone blocks this way
            notclass(a{1}, op, {'uss', 'ultidyn', 'tunableGain'});
        end
        nfix = 1 + ~strcmp(op, 'd2c');          % sys (and Ts)
        if numel(a) < nfix || ~ctrl_ismodel(a{1}) || islftlike(a{1})
            error('ctrl:unsupported', '%s: only %s(ss/tf/zpk%s[, method | options])', op, op, ...
                repmat(', Ts', 1, nfix - 1));
        end
        rest = a(nfix+1:end);
        mth = {};
        if ~isempty(rest) && ischar(rest{1}) && mod(numel(rest), 2) == 1
            mth = rest(1);                      % (..., method[, name, value ...])
            rest = rest(2:end);
        end
        o = ctrl_opts(op, rest, {'method', {'Method'}, 'zoh'; ...
            'w0', {'PrewarpFrequency'}, 0; ...
            'thiran', {'ThiranOrder', 'FractDelayApproxOrder'}, 0; ...
            'dmodel', {'DelayModeling'}, ''; 'consist', {'Consistency'}, ''; ...
            'fitord', {'FitOrder'}, []});
        if ~isempty(mth)
            o.method = mth{1};
        end
        allowed = struct('c2d', {{'zoh', 'foh', 'impulse', 'tustin', 'matched'}}, ...
            'd2c', {{'zoh', 'tustin', 'matched'}}, 'd2d', {{'zoh', 'tustin'}});
        if ~ischar(o.method)
            error('ctrl:arg', '%s: the method must be a character vector', op);
        end
        method = lower(o.method);
        hit = find(strncmp(allowed.(op), method, max(numel(method), 1)));
        if numel(hit) == 1
            method = allowed.(op){hit};
        elseif any(strcmp(method, {'least-squares', 'lsq'}))
            error('ctrl:unsupported', '%s: method least-squares is not supported', op);
        else
            error('ctrl:unsupported', '%s: method %s is not supported', op, o.method);
        end
        w0 = double(o.w0);
        if ~(isscalar(w0) && isreal(w0) && w0 >= 0)
            error('ctrl:arg', '%s: PrewarpFrequency must be a nonnegative scalar', op);
        end
        codes = struct('zoh', 0, 'foh', 1, 'impulse', 2, 'tustin', 3, 'matched', 4);
        if ~strcmp(method, 'tustin')
            w0 = 0;
        end
        if has_dly(a{1})
            if nout >= 2
                error('ctrl:unsupported', 'c2d: the second output for models with time delays is not supported');
            end
            [p, reg] = ctrl_pack(a{1}, reg, true);
            Ts2 = [];
            if ~strcmp(op, 'd2c')
                Ts2 = double(a{2});
            end
            Rs = ddisc(op, p, Ts2, method, codes.(method), double(w0), double(o.thiran));
        else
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
        [p, reg] = ctrl_pack(a{1}, reg, true);
        if islftlike(a{1})
            p = ctrl_mex('getValue', p);
        end
        if numel(a) < 2 || isempty(a{2})
            if isfield(p, 'delay')
                % grid of the delay-free part (for ss: lft(H, I))
                w = ctrl_mex('freqgrid', ctrl_mex('nodelay', p), [], 'freqresp')';
            else
                w = ctrl_mex('freqgrid', p, [], 'freqresp')';
            end
        else
            w = double(a{2}(:)') * scale;
        end
        if isfield(p, 'delay')
            Rs = ctrl_mex('dfreqresp', p, w);     % exp(-T s) exactly
        else
            Rs = ctrl_mex('freqresp', p, w);
        end
        info.out = {w(:)};

    case 'step'
        % [y, t, x] = step(sys[, Tfinal | t][, config]); y is nt-by-ny-by-nu,
        % t a column, x nt-by-nx-by-nu (ss models). config in every form
        % MATLAB has accepted since R2019b: stepDataOptions (InputOffset,
        % StepAmplitude), RespConfig (Bias, Amplitude, Delay, InitialState)
        % or name/value pairs by any of these names (also Time,
        % InitialCondition). The response of input j is to U for t < Delay
        % and U + dU(j) e_j after, from InitialState or, by default, from
        % the steady state for U.
        k = find(cellfun(@(x) ischar(x) || isstring(x) || isstruct(x) || ...
            (isobject(x) && ~ctrl_ismodel(x)), a), 1);
        if isempty(k)
            k = numel(a) + 1;
        end
        pos = a(1:k-1);
        o = ctrl_opts('step', a(k:end), {'bias', {'Bias', 'InputOffset'}, 0; ...
            'amp', {'Amplitude', 'StepAmplitude'}, 1; 'delay', {'Delay'}, 0; ...
            'x0', {'InitialState', 'InitialCondition'}, []; 'time', {'Time'}, []; ...
            'ipar', {'InitialParameter', 'Parameter'}, []});
        legacy = false;
        if ~isempty(pos) && isnumeric(pos{1}) && ~isempty(pos{1}) && ismatrix(pos{1})
            % numeric first argument (classes/step/double), MATLAB's
            % numeric syntaxes: step(A, B, C, D[, iu[, t]]),
            % step(num, den[, t]) and step(D) of a static gain
            % (the numeric syntaxes return [y, x, t]: the state trajectory
            % of the realization second, [] without states; num/den are
            % realized as tf2ss, controller canonical form)
            nn = find(~cellfun(@isnumeric, pos), 1);
            if isempty(nn)
                nn = numel(pos) + 1;
            end
            if nn > 4
                q = ss(double(pos{1}), double(pos{2}), double(pos{3}), double(pos{4}));
                if numel(pos) >= 5
                    q = q(:, pos{5});
                end
                pos = [{q}, pos(6:end)];
                legacy = true;
            elseif nn > 2
                pos = [{tf2ss_sys(pos{1}, pos{2})}, pos(3:end)];
                legacy = true;
            else
                pos{1} = ss(double(pos{1}));
            end
        end
        if isempty(pos) || ~ctrl_ismodel(pos{1})
            error('ctrl:unsupported', 'step: the first argument must be a model');
        end
        if numel(pos) > 2 || (numel(pos) == 2 && ~isnumeric(pos{2}))
            error('ctrl:unsupported', ['step: only step(sys), step(sys, Tfinal) and ' ...
                'step(sys, t), with options (several models: one call per model)']);
        end
        sys = pos{1};
        if nout >= 3 && ~isa(sys, 'ss')
            error('ctrl:unsupported', 'step: the state trajectory needs an ss model');
        end
        mode = [];
        if numel(pos) == 2
            mode = double(pos{2}(:));
        end
        if ~isempty(o.time)
            if ~isempty(mode)
                error('ctrl:arg', 'step: the time is given twice');
            end
            mode = double(o.time(:));
        end
        if ~isempty(o.ipar)
            error('ctrl:unsupported', 'step: InitialParameter is for LPV/LTV models');
        end
        nu = size(sys, 2);
        U = step_vec('Bias', o.bias, nu, 0);
        dU = step_vec('Amplitude', o.amp, nu, 1);
        Td = double(o.delay);
        if ~(isscalar(Td) && isreal(Td) && Td >= 0 && isfinite(Td))
            error('ctrl:arg', 'step: Delay must be a nonnegative scalar');
        end
        x0 = o.x0;
        if ischar(x0) || isstring(x0) || isstruct(x0) || isobject(x0)
            error('ctrl:unsupported', ['step: InitialState must be a vector of state ' ...
                'values (operating points are not supported)']);
        end
        if ~isempty(x0)
            if ~isa(sys, 'ss')
                error('ctrl:arg', 'step: InitialState needs an ss model');
            end
            x0 = double(x0(:));
            if isscalar(x0)
                x0 = repmat(x0, size(sys.A, 1), 1);
            end
        end
        if has_dly(sys)
            if ~(all(U == 0) && all(dU == 1) && Td == 0 && isempty(x0))
                error('ctrl:unsupported', ['step: Bias, Amplitude, Delay and InitialState ' ...
                    'are not supported for models with time delays']);
            end
            [p, reg] = ctrl_pack(sys, reg, true);
            [Rs, info] = dstep_eval(p, mode, nout, info);
            return;
        end
        [p, reg] = ctrl_pack(sys, reg);
        if islftlike(sys)
            p = ctrl_mex('getValue', p);
        end
        wantx = nout >= 3 || (legacy && nout >= 2);
        if all(U == 0) && all(dU == 1) && Td == 0 && isempty(x0)
            c = ctrl_mex('step', p, mode, double(wantx));
        else
            c = ctrl_mex('step', p, mode, double(wantx), U, dU, Td, x0);
        end
        Rs = c{1};
        info.out = c(2:3);
        if legacy
            x = [];
            if numel(c) >= 3 && size(p.A, 1) > 0
                x = c{3};
            end
            info.out = {x, c{2}};
        end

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
        [p, reg] = ctrl_pack(a{1}, reg, true);
        dl = [];
        if isfield(p, 'delay')
            % time delays: the states of H (getDelayModel) are scaled, the
            % delays kept (classes/prescale/ss_intdelay)
            dl = p.delay;
            p = rmfield(p, 'delay');
        end
        c = ctrl_mex('prescale', p, band);
        Rs = c{1};
        if ~isempty(dl)
            Rs.delay = dl;
        end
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
            [p, reg] = ctrl_pack(a{1}, reg, true);
            if isfield(p, 'delay')
                p = mu_dropdelay(p, blk);
            end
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
        if any(cellfun(@has_dly, a))
            [P, reg] = dpack_all(a, reg);
            Rs = dloopsens(P{1}, P{2});
            return;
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
        % is the skew sigma (MATLAB's E). genss / uss operands: the current
        % / nominal value of their blocks (as MATLAB). From R2020a (by
        % ctrl_release) the structs have WorstPerturbation and gmin may be
        % negative.
        if isempty(a) || numel(a) > 3
            error('ctrl:unsupported', 'diskmargin: only (L[, sigma]) or (P, C[, sigma])');
        end
        for i = 1:numel(a)
            if ~(isnumeric(a{i}) || (ctrl_ismodel(a{i}) && ~isa(a{i}, 'frd')))
                error('ctrl:unsupported', 'diskmargin: only ss, tf, zpk, genss, uss and numeric arguments');
            end
        end
        r20 = double(ctrl_release() >= 2020);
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
            if any(cellfun(@has_dly, a(1:2)))
                [P, reg] = dpack_all(a(1:2), reg);
                Rs = struct('cls', 'struct', 'val', dm_wp(ddiskmargin_io(P{1}, P{2}, sg, r20)));
                return;
            end
            [P, reg] = pack_all(a(1:2), reg);
            Rs = struct('cls', 'struct', 'val', dm_wp(ctrl_mex('diskmargin_io', P{1}, P{2}, sg, r20)));
        else
            if nout > 2
                error('MATLAB:nargoutchk:tooManyOutputs', 'Too many output arguments.');
            end
            sg = 0;
            if numel(a) == 2
                sg = dm_sigma(a{2});
            end
            if has_dly(a{1})
                [p, reg] = ctrl_pack(a{1}, reg, true);
                c = ddiskmargin(p, sg, r20);
            else
                [p, reg] = ctrl_pack(a{1}, reg);
                c = ctrl_mex('diskmargin', p, sg, r20);
            end
            Rs = struct('cls', 'struct', 'val', dm_wp(c{1}));
            info.out = {struct('cls', 'struct', 'val', dm_wp(c{2}))};
        end

    case 'robstab'
        % [stabmarg, wcu, info] = robstab(usys[, w][, opts])
        %   usys : uss, genss (tunable blocks and analysis points at their
        %          current value, as MATLAB folds them into the known part)
        %          or a model without uncertainty; ultidyn uncertainty
        %          (GainBounded), each block once
        %   w    : {wmin, wmax} (margin over that band) or a frequency
        %          vector (= robstab(ufrd(usys, w)))
        %   opts : robOptions (Display, VaryFrequency, Sensitivity,
        %          SensitivityPercent, MussvOptions), a struct with these
        %          fields or name/value pairs
        if isempty(a) || ~ctrl_ismodel(a{1})
            error('ctrl:arg', 'robstab: the first argument must be a dynamic system');
        end
        x = a{1};
        rest = a(2:end);
        band = [];
        wv = [];
        if ~isempty(rest) && (iscell(rest{1}) || isnumeric(rest{1}))
            wa = rest{1};
            rest = rest(2:end);
            if iscell(wa)
                if numel(wa) ~= 2
                    error('ctrl:arg', 'robstab: the frequency range must be {wmin, wmax}');
                end
                band = [double(wa{1}), double(wa{2})];
                if ~(isscalar(wa{1}) && isscalar(wa{2}) && band(1) >= 0 && band(2) >= band(1))
                    error('ctrl:arg', 'robstab: {wmin, wmax} needs 0 <= wmin <= wmax');
                end
            elseif ~isempty(wa)
                wv = double(wa(:));
                if any(~isfinite(wv)) || any(wv < 0)
                    error('ctrl:arg', 'robstab: the frequencies must be finite and nonnegative');
                end
            end
        end
        o = ctrl_opts('robstab', rest, {'disp', {'Display'}, 'off'; ...
            'vary', {'VaryFrequency'}, 'off'; 'sens', {'Sensitivity'}, 'off'; ...
            'sensp', {'SensitivityPercent'}, 25; 'muopt', {'MussvOptions'}, ''});
        sensp = 0;
        if onoff(o.sens, 'Sensitivity')
            sensp = double(o.sensp);
            if ~(isscalar(sensp) && sensp > 0 && isfinite(sensp))
                error('ctrl:arg', 'robstab: SensitivityPercent must be a positive scalar');
            end
        end
        vary = onoff(o.vary, 'VaryFrequency') && isempty(wv);
        if ~(ischar(o.muopt) || (isstring(o.muopt) && isscalar(o.muopt)))
            error('ctrl:arg', 'robstab: MussvOptions must be a character vector');
        end
        if has_dly(x) && ~islftlike(x)
            % ss / tf / zpk with time delays: LFT data with delay blocks
            [p, reg] = ctrl_pack(x, reg, 'lft');
        else
            [p, reg] = ctrl_pack(x, reg);
        end
        names = {};
        bnd = ones(1, 0);
        uq = [];                          % the ultidyn blocks of p.blk
        if isstruct(p) && isfield(p, 'blk')
            bnd = ones(1, numel(p.blk));
            for i = 1:numel(p.blk)
                if p.blk(i).type ~= 3
                    continue;             % tunable / analysis point: folded; delay
                end
                ob = reg.objs{p.blk(i).id};
                if ~isa(ob, 'ultidyn')
                    error('ctrl:unsupported', 'robstab: only ultidyn uncertainty is supported');
                end
                if ~strcmpi(ob.Type, 'GainBounded')
                    error('ctrl:unsupported', 'robstab: only GainBounded ultidyn blocks are supported');
                end
                bnd(i) = ob.Bound;
                uq(end+1) = i; %#ok<AGROW>
                names{end+1} = reg.names{p.blk(i).id}; %#ok<AGROW>
            end
            if numel(unique(p.occ(ismember(p.occ, uq)))) ~= nnz(ismember(p.occ, uq))
                error('ctrl:unsupported', 'robstab: repeated uncertain blocks are not supported');
            end
        elseif isstruct(p) && isfield(p, 'cls') && any(strcmp(p.cls, {'tunableGain', 'AnalysisPoint', 'ultidyn'}))
            error('ctrl:unsupported', 'robstab: a lone control design block is not supported');
        end
        if isstruct(p) && isfield(p, 'blk') && ~isempty(p.blk) && any([p.blk.type] == 5)
            % time delays: exact frequency response, mussv per frequency
            if vary || sensp > 0
                error('ctrl:unsupported', ['robstab: VaryFrequency and Sensitivity are not ' ...
                    'supported for models with time delays']);
            end
            c = drobstab(p, bnd, band, wv);
        else
            c = ctrl_mex('robstab', p, bnd, band, wv, double(vary), sensp);
        end
        Rs = struct('cls', 'fields', 'names', {{'LowerBound', 'UpperBound', 'CriticalFrequency'}}, ...
            'vals', {{c{1}, c{2}, c{3}}});
        wcu = struct('cls', 'fields', 'names', {names}, 'vals', {c{4}(uq)});
        if isempty(wv) && ~vary
            wp = wcu;
        else
            W = c{7};
            wp = struct('cls', 'fields', 'names', {names}, 'vals', {W(:, uq)});
        end
        if sensp > 0
            sens = struct('cls', 'fields', 'names', {names}, 'vals', {num2cell(c{8}(uq))});
        else
            % off: NaN per element (what R2019b returns; the page says NaN)
            sens = struct('cls', 'fields', 'names', {names}, 'vals', {num2cell(NaN(1, numel(uq)))});
        end
        inf2 = struct('cls', 'fields', 'names', ...
            {{'Model', 'Frequency', 'Bounds', 'WorstPerturbation', 'Sensitivity'}}, ...
            'vals', {{1, c{5}, c{6}, wp, sens}});
        info.out = {wcu, inf2};
        if onoff(o.disp, 'Display')
            rob_report(c, x);
        end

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
                try
                    s = ctrl_mex('explicit', s);   % MATLAB: the explicit form
                catch err
                    if ~strcmp(err.identifier, 'Control:ltiobject:ssExplicit')
                        rethrow(err);
                    end
                    error('Control:ltiobject:ssdata1', ['Improper state-space models (models ' ...
                        'with infinite gain at s,z=Inf) do not have an explicit representation. ' ...
                        'Use the "dssdata" command to retrieve their descriptor representation.']);
                end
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
function [done, Rs, info] = numeric_op(op, a, nout, info)
% operations whose operands are all plain numeric arrays, as MATLAB
% (classes/*/double): the Control System Toolbox has no methods for
% double, so model functions are undefined; arithmetic stays numeric;
% damp(A) of a square matrix (eigenvalues); step(D, ...) and stepinfo(y)
% keep their numeric forms (static gain / data). Other ops: done = false.
done = true;
Rs = [];
undef = {'pole', 'zero', 'tzero', 'dcgain', 'evalfr', 'order', 'ssdata', 'dssdata', ...
    'tfdata', 'zpkdata', 'gram', 'getPeakGain', 'sigma', 'freqresp', 'getGainCrossover', ...
    'minreal', 'sminreal', 'loopsens', 'diskmargin', 'robstab', 'feedback', 'series', ...
    'parallel', 'getValue', 'allmargin', 'margin', 'prescale', 'c2d', 'd2c', 'd2d', ...
    'getBlockValue', 'setBlockValue', 'nominal', 'connect', 'getLoopTransfer', ...
    'getIOTransfer', 'hasInternalDelay', 'totaldelay', 'getDelayModel', 'absorbDelay', ...
    'isproper', 'lft', 'mussvextract'};
arith = {'plus', 'minus', 'mtimes', 'uminus', 'mrdivide', 'mldivide', 'mpower', 'inv', ...
    'horzcat', 'vertcat', 'blkdiag', 'append'};
if any(strcmp(op, undef))
    error('MATLAB:UndefinedFunction', ...
        'Undefined function ''%s'' for input arguments of type ''%s''.', op, class(a{1}));
end
if any(strcmp(op, {'ctrb', 'obsv'})) && numel(a) < 2
    error('MATLAB:minrhs', 'Not enough input arguments.');
end
if any(strcmp(op, arith))
    x = cellfun(@double, a, 'UniformOutput', false);
    switch op
        case 'plus', Rs = x{1} + x{2};
        case 'minus', Rs = x{1} - x{2};
        case 'mtimes', Rs = x{1} * x{2};
        case 'uminus', Rs = -x{1};
        case 'mrdivide', Rs = x{1} / x{2};
        case 'mldivide', Rs = x{1} \ x{2};
        case 'mpower', Rs = x{1} ^ x{2};
        case 'inv', Rs = inv(x{1});
        case 'horzcat', Rs = horzcat(x{:});
        case 'vertcat', Rs = vertcat(x{:});
        otherwise, Rs = blkdiag(x{:});
    end
    return;
end
if strcmp(op, 'bandwidth') && numel(a) <= 2
    % MATLAB's bandwidth(A[, type]) of a numeric matrix: lower / upper
    % bandwidth (0 for a scalar)
    [i, j] = find(double(a{1}));
    lo = max([i - j; 0]);
    up = max([j - i; 0]);
    if numel(a) == 2 && strcmpi(a{2}, 'upper')
        Rs = up;
    else
        Rs = lo;
        info.out = {up};
    end
    return;
end
if strcmp(op, 'damp') && numel(a) == 1
    A = double(a{1});
    if size(A, 1) == size(A, 2)
        r = eig(A);
    else
        r = roots(A(:)');
    end
    wn = abs(r);
    z = -cos(angle(r));
    z(wn == 0) = -1;
    [wn, k] = sort(wn);
    Rs = wn;
    info.out = {z(k), r(k)};
    return;
end
done = false;
end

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
    [p, reg] = ctrl_pack(x, reg, true);
    if isfield(p, 'delay')
        % time delays: MATLAB's grid is that of the delay-free model
        w = ctrl_mex('mugrid', ctrl_mex('nodelay', p));
        H = ctrl_mex('dfreqresp', p, w');
    else
        w = ctrl_mex('mugrid', p);
        H = ctrl_mex('freqresp', p, w');
    end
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

function p = mu_dropdelay(p, blk)
% mussv(sys, blk, 'peak') of a model with input / output delays: at each
% frequency the delays are unitary diagonal factors U M V; when U and V
% are a scalar phase on every complex block's rows / columns they belong
% to the structure and mu(U M V) = mu(M), so the peak is that of the
% delay-free model. Other cases (internal or entry delays, real blocks,
% unequal delays within a full block) are not supported.
d = p.delay;
bad = ~isempty(d.tau) || (~isempty(d.Tio) && any(d.Tio(:) ~= 0)) || any(blk(:, 1) < 0);
r = abs(blk(:, 1));
c = blk(:, 2);
rep = c == 0;
c(rep) = r(rep);
Ti = zeros(sum(r), 1);
To = zeros(sum(c), 1);
if ~isempty(d.Ti), Ti = d.Ti(:); end
if ~isempty(d.To), To = d.To(:); end
if ~bad && (numel(Ti) ~= sum(r) || numel(To) ~= sum(c))
    bad = true;
end
ci = 0;
ri = 0;
for k = 1:size(blk, 1)
    if bad
        break;
    end
    tin = Ti(ci + 1:ci + r(k));
    tout = To(ri + 1:ri + c(k));
    bad = any(tin ~= tin(1)) || any(tout ~= tout(1));
    ci = ci + r(k);
    ri = ri + c(k);
end
if bad
    error('ctrl:unsupported', ['mussv(..., ''peak''): only input / output delays that ' ...
        'are equal within each complex block']);
end
p = rmfield(p, 'delay');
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

function S = focus_margins(S, f)
% allmargin 'Focus': keep the margins at frequencies in [f(1), f(2)] (each
% loop of a MIMO result)
in = @(w) w >= f(1) & w <= f(2);
for i = 1:numel(S)
    k = in(S(i).GMFrequency);
    S(i).GainMargin = reshape(S(i).GainMargin(k), 1, []);
    S(i).GMFrequency = reshape(S(i).GMFrequency(k), 1, []);
    k = in(S(i).PMFrequency);
    S(i).PhaseMargin = reshape(S(i).PhaseMargin(k), 1, []);
    S(i).PMFrequency = reshape(S(i).PMFrequency(k), 1, []);
    k = in(S(i).DMFrequency);
    S(i).DelayMargin = reshape(S(i).DelayMargin(k), 1, []);
    S(i).DMFrequency = reshape(S(i).DMFrequency(k), 1, []);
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
function [Rs, reg] = lft_reduce(op, a, reg)
% minreal / sminreal / inv of genss, uss and lone blocks (classes/*):
% the operation acts on the fixed part M of lft(M, Delta) with all its
% channels (u, w in; y, z out), the blocks are kept. inv: M inverted on
% the external channels (needs D11 = M(y, u) invertible):
%   u = D11^-1 (y - C1 x - D12 w)
% A lone block becomes a genss (uss for ultidyn).
if strcmp(op, 'inv') && numel(a) ~= 1
    error('ctrl:unsupported', 'inv: only inv(sys)');
end
if strcmp(op, 'sminreal') && numel(a) ~= 1
    error('ctrl:unsupported', 'sminreal: only sminreal(sys)');
end
if strcmp(op, 'minreal') && (numel(a) > 2 || (numel(a) == 2 && ~isnumeric(a{2})))
    error('ctrl:unsupported', 'minreal: only minreal(sys[, tol]) is supported');
end
if has_dly(a{1})
    error('ctrl:unsupported', '%s of genss/uss models with time delays is not supported', op);
end
lone = ~any(strcmp(class(a{1}), {'genss', 'uss'}));
if lone && strcmp(op, 'sminreal')
    % classes/sminreal/<block>: MATLAB has no sminreal for blocks
    error('MATLAB:UndefinedFunction', ...
        'Undefined function ''sminreal'' for input arguments of type ''%s''.', class(a{1}));
end
[p, reg] = ctrl_pack(a{1}, reg);
pin = p;
if lone && strcmp(op, 'minreal')
    % classes/minreal/<block>: the block itself (MATLAB keeps its class)
    Rs = p;
    Rs.value = ctrl_mex('getValue', Rs);
    return;
end
M = p.M;
switch op
    case 'minreal'
        if numel(a) == 2
            p.M = ctrl_mex('minreal', M, a{2});
        else
            p.M = ctrl_mex('minreal', M);
        end
    case 'sminreal'
        p.M = ctrl_mex('sminreal', M);
    otherwise
        [ny, nu] = ctrl_dims(p);
        if ny ~= nu
            error('Control:transformation:inv1', 'Cannot invert non-square system.');
        end
        if ~isempty(M.E)
            error('ctrl:unsupported', 'inv of genss/uss models with a descriptor part is not supported');
        end
        % D11 = U S V' (rank r): u = V1 v1 + V2 v2, v1 = S1^-1 U1' (y - C1 x
        % - D12 w) eliminated, v2 (m - r) algebraic states (descriptor
        % part), as ctrl_ss_inv for ss models
        iy = 1:ny;
        iz = ny + 1:size(M.D, 1);
        iu = 1:nu;
        iw = nu + 1:size(M.D, 2);
        A = M.A; B = M.B; C = M.C; D = M.D;
        n = size(A, 1);
        [U, S, V] = svd(D(iy, iu));
        sv = diag(S);
        r = sum(sv > ny * eps * max([sv; 0]));
        G = V(:, 1:r) * diag(1 ./ sv(1:r)) * U(:, 1:r)';
        U2 = U(:, r + 1:end);
        V2 = V(:, r + 1:end);
        k = ny - r;
        B1 = B(:, iu); B2 = B(:, iw); C1 = C(iy, :); C2 = C(iz, :);
        D12 = D(iy, iw); D21 = D(iz, iu); D22 = D(iz, iw);
        R = struct('cls', 'ss', 'Ts', M.Ts);
        R.A = [A - B1 * G * C1, B1 * V2; -U2' * C1, zeros(k)];
        R.B = [B1 * G, B2 - B1 * G * D12; U2', -U2' * D12];
        R.C = [-G * C1, V2; C2 - D21 * G * C1, D21 * V2];
        R.D = [G, -G * D12; D21 * G, D22 - D21 * G * D12];
        if k > 0
            R.E = blkdiag(eye(n), zeros(k));
        else
            R.E = [];
        end
        p.M = R;
end
if any(strcmp(p.cls, {'tunableGain', 'AnalysisPoint', 'realp'}))
    p.cls = 'genss';
elseif strcmp(p.cls, 'ultidyn')
    p.cls = 'uss';
end
Rs = p;
Rs.value = ctrl_mex('getValue', Rs);
v = Rs.value;
if strcmp(op, 'inv') && ~isempty(v.E)
    % the fixed part alone may be a singular pencil (lone blocks: inv(K) is
    % not an LFT of K with a regular fixed part); the value: its algebraic
    % variables eliminated where they are solvable (classes/inv/
    % tunableGain: MATLAB order 0). A genss value must be regular; the
    % nominal value of a uss (ultidyn at 0) need not be (MATLAB accepts
    % inv(ultidyn)); a singular nominal value of a static uss: MATLAB's
    % result is a uss without blocks, the inverse of the nominal gain as
    % MATLAB's inv gives it (classes/inv/ultidyn: inv(0) = Inf, Blocks {})
    N = size(v.A, 1);
    v0 = ctrl_mex('getValue', pin);
    if strcmp(Rs.cls, 'uss') && isempty(v0.A) && N > 0 && ...
            rank(v.A - 0.7071 * v.E) < N && rank(v.A + 1.3 * v.E) < N
        ws = warning('off', 'all');
        Di = inv(v0.D);
        warning(ws);
        [ny, nu] = size(Di);
        v.A = zeros(0);
        v.B = zeros(0, nu);
        v.C = zeros(ny, 0);
        v.D = Di;
        v.E = [];
        Rs = struct('cls', 'uss', 'M', v, 'blk', {emptyblk()}, 'occ', zeros(1, 0), 'kind', 1);
    else
        v = elim_av(v);
    end
    Rs.value = v;
    N = size(v.A, 1);
    if ~isempty(v.E) && strcmp(Rs.cls, 'genss') && N > 0 && ...
            rank(v.A - 0.7071 * v.E) < N && rank(v.A + 1.3 * v.E) < N
        error('ctrl:unsupported', 'inv: the inverse of this genss model is not supported');
    end
end
end

function q = tf2ss_sys(num, den)
% the realization of MATLAB's numeric step(num, den): tf2ss (controller
% canonical form; rows of num are outputs)
num = double(num);
den = double(den(:)');
k = find(den ~= 0, 1);
if isempty(k)
    error('Control:general:InvalidSyntax', 'The denominator must be nonzero.');
end
den = den(k:end);
n = numel(den) - 1;
if isvector(num)
    num = num(:)';
end
if size(num, 2) > n + 1
    j = find(any(num ~= 0, 1), 1);
    if isempty(j) || size(num, 2) - j > n
        error('Control:general:InvalidSyntax', 'The model must be proper.');
    end
    num = num(:, j:end);
end
num = [zeros(size(num, 1), n + 1 - size(num, 2)), num] / den(1);
den = den / den(1);
if n == 0
    q = ss(num(:, 1));
    return;
end
A = [-den(2:end); eye(n - 1, n)];
B = eye(n, 1);
C = num(:, 2:end) - num(:, 1) * den(2:end);
q = ss(A, B, C, num(:, 1));
end

function v = elim_av(v)
% descriptor value: the variables whose rows and columns of E are zero and
% whose block A22 is invertible eliminated (x_z = -A22 \ (A21 x + B2 u))
N = size(v.A, 1);
z = find(all(v.E == 0, 1) & all(v.E == 0, 2)');
if isempty(z)
    return;
end
% variables in no row or column of E and A (a singular pencil: the nominal
% value of inv(ultidyn), Delta = 0) dropped, as MATLAB's order 0
dz = z(all(v.A(z, :) == 0, 2)' & all(v.A(:, z) == 0, 1));
if ~isempty(dz)
    f = setdiff(1:N, dz);
    v.A = v.A(f, f);
    v.B = v.B(f, :);
    v.C = v.C(:, f);
    v.E = v.E(f, f);
    if isempty(f) || isequal(v.E, eye(numel(f)))
        v.E = [];
        return;
    end
    v = elim_av(v);
    return;
end
A22 = v.A(z, z);
if rcond(A22) < 1e-12
    return;
end
f = setdiff(1:N, z);
nf = numel(f);
X = A22 \ [v.A(z, f), v.B(z, :)];
Afz = v.A(:, z);
Cz = v.C(:, z);
v.A = v.A(f, f) - Afz(f, :) * X(:, 1:nf);
v.B = v.B(f, :) - Afz(f, :) * X(:, nf + 1:end);
v.D = v.D - Cz * X(:, nf + 1:end);
v.C = v.C(:, f) - Cz * X(:, 1:nf);
v.E = v.E(f, f);
if isequal(v.E, eye(nf))
    v.E = [];
end
end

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

function [Rs, reg] = pade_sys(a, reg)
% pade(sys[, N]) / pade(sys, Ni, No, Nio|Nu): see the 'pade' case
sys = a{1};
if numel(a) > 2 && numel(a) ~= 4
    error('ctrl:arg', 'pade: use pade(sys, N) or pade(sys, Ni, No, Nio)');
end
if ~any(strcmp(class(sys), {'ss', 'tf', 'zpk'}))
    % genss, uss, blocks: no delays (ctrl_delays rejects delayed ones), as is
    ctrl_delays(sys);
    [Rs, reg] = ctrl_pack(sys, reg);
    if isstruct(Rs) && isfield(Rs, 'M') && ~isfield(Rs, 'value')
        Rs.value = ctrl_mex('getValue', Rs);   % as the other LFT results
    end
    return;
end
[p, reg] = ctrl_pack(sys, reg, true);
if ~isfield(p, 'delay')
    Rs = p;
    return;
end
d = p.delay;
if sys.Ts ~= 0
    % discrete: MATLAB returns the model with its delays absorbed
    Rs = ctrl_mex('dabsorb', p);
    return;
end
if numel(a) == 1
    N = {1, 1, 1};
elseif numel(a) == 2 && isscalar(a{2})
    N = {a{2}, a{2}, a{2}};
elseif numel(a) == 2
    N = {a{2}, Inf, Inf};       % a vector: the input delays only
else
    N = a(2:4);
end
Ni = pade_ord(N{1}, size(d.Ti));
No = pade_ord(N{2}, size(d.To));
if isa(sys, 'ss')
    Nx = pade_ord(N{3}, size(d.tau));
else
    Nx = pade_ord(N{3}, size(d.Tio));
end
% Inf keeps the delay (C: negative order)
Ni(isinf(Ni)) = -1;
No(isinf(No)) = -1;
Nx(isinf(Nx)) = -1;
Rs = ctrl_mex('dpade', p, Ni(:), No(:), Nx(:));
end

function N = pade_ord(N, sz)
% pade orders: a scalar for all delays or one per delay
N = double(N);
if isscalar(N)
    N = repmat(N, sz);
elseif numel(N) == prod(sz)
    N = reshape(N, sz);
else
    error('ctrl:arg', 'pade: give one order or one per delay');
end
if any(N(:) < 0 | (N(:) ~= round(N(:)) & ~isinf(N(:))))
    error('ctrl:arg', 'pade: the orders must be nonnegative integers');
end
end

function [P, reg] = pack_all(a, reg)
P = cell(1, numel(a));
lf = any(cellfun(@islftlike, a));
for i = 1:numel(a)
    if lf && has_dly(a{i})
        % delays of an ss/tf/zpk operand of an LFT operation: delay blocks
        [P{i}, reg] = ctrl_pack(a{i}, reg, 'lft');
    else
        [P{i}, reg] = ctrl_pack(a{i}, reg);
    end
end
end

function t = lft_dly(x)
% genss/uss with time delays
t = false;
if any(strcmp(class(x), {'genss', 'uss'}))
    try
        t = logical(hasdelay(x));
    catch
        t = false;
    end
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
            case {'InputDelay', 'OutputDelay', 'IODelay'}
                v = nv{i + 1};
                if ~isnumeric(v) || ~isreal(v) || any(~isfinite(v(:))) || any(v(:) < 0)
                    error('ctrl:arg', '%s: %s must be nonnegative real numbers', op, nv{i});
                end
                info.(nv{i}) = double(v);
            otherwise
                error('ctrl:unsupported', '%s: property %s is not supported', op, nv{i});
        end
    end
end
if ~all(cellfun(@(x) isnumeric(x) || iscell(x), a))
    error('ctrl:unsupported', '%s: only numeric constructor arguments are supported', op);
end
cplx = @(x) (isnumeric(x) && ~isreal(x)) || (iscell(x) && any(cellfun(@(y) ~isreal(y), x(:))));
ca = a;
if strcmp(op, 'zpk') && numel(a) >= 3 && all(cellfun(@conj_pairs, a(1:2)))
    ca = a(3:end);              % complex zeros / poles in conjugate pairs
end
if any(cellfun(cplx, ca)) || ~isreal(E)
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

function tf = conj_pairs(x)
% zeros or poles (a vector, or a cell of vectors) that come in complex
% conjugate pairs: the zpk model is real
if ~iscell(x)
    x = {x};
end
tf = true;
for i = 1:numel(x)
    v = x{i};
    if ~isnumeric(v)
        tf = false;
        return;
    end
    v = v(:);
    c = find(imag(v) ~= 0);
    used = false(size(v));
    for j = c.'
        if used(j)
            continue;
        end
        k = find(~used & v == conj(v(j)) & (1:numel(v)).' ~= j, 1);
        if isempty(k)
            tf = false;
            return;
        end
        used([j, k]) = true;
    end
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
function v = step_vec(name, v, nu, def)
% Bias / Amplitude of step: a scalar for all inputs or one value per input
if isempty(v)
    v = def;
end
if ~isnumeric(v) && ~islogical(v)
    error('ctrl:arg', 'step: %s must be numeric', name);
end
v = double(v(:));
if isscalar(v)
    v = repmat(v, nu, 1);
end
if numel(v) ~= nu || ~isreal(v) || any(~isfinite(v))
    error('ctrl:arg', 'step: %s must be a scalar or have one finite value per input', name);
end
end

function S = stepinfo_eval(a, reg)
% stepinfo(sys, opts...) and stepinfo(y[, t[, yfinal[, yinit]]], opts...);
% opts by any name MATLAB has used since R2019b: 'SettlingTimeThreshold',
% 'RiseTimeLimits' (also 'RiseTimeThreshold'), any letter case or a unique
% prefix. Definitions and fields follow ctrl_release(): from R2021b
% TransientTime, SettlingTime of the band ST |yfinal - yinit|, rise and
% peak from yinit (stepinfo(y, t, yfinal, yinit) is R2021b syntax).
% stepinfo(sys) gives the characteristics of the exact response (ctrl
% extension 'Method', 'grid': on MATLAB's time grid, as MATLAB; also the
% default under ctrl_uyum('matlab'))
k = find(cellfun(@(x) ischar(x) || isobject(x) && ~ctrl_ismodel(x), a), 1);
if isempty(k)
    k = numel(a) + 1;
end
pos = a(1:k-1);
o = ctrl_opts('stepinfo', a(k:end), {'st', {'SettlingTimeThreshold'}, 0.02; ...
    'rt', {'RiseTimeLimits', 'RiseTimeThreshold'}, [0.1 0.9]; 'method', {'Method'}, ''});
st = double(o.st);
rt = double(o.rt(:)');
if ~(isscalar(st) && st > 0 && st < 1)
    error('ctrl:arg', 'stepinfo: SettlingTimeThreshold must be a scalar between 0 and 1');
end
if numel(rt) ~= 2 || any(rt < 0 | rt > 1) || rt(2) < rt(1)
    error('ctrl:arg', 'stepinfo: RiseTimeLimits must be [lo hi] with 0 <= lo <= hi <= 1');
end
if ischar(o.method) && isempty(o.method)
    % no 'Method': ctrl_uyum('matlab') follows MATLAB's grid
    if strcmp(ctrl_uyum(), 'matlab')
        o.method = 'grid';
    else
        o.method = 'exact';
    end
end
if ~ischar(o.method) || ~any(strcmpi(o.method, {'exact', 'grid'}))
    error('ctrl:arg', 'stepinfo: Method must be ''exact'' or ''grid'' (ctrl extension)');
end
mop = 'stepinfo';
if strcmpi(o.method, 'grid')
    mop = 'stepinfo_grid';
end
mode = double(ctrl_release() >= 2021.5);
if isempty(pos)
    error('MATLAB:minrhs', 'Not enough input arguments.');
end
if isnumeric(pos{1})
    % data form: y ns-by-... ; t ([] = 1:ns); yfinal (default y(end,:));
    % yinit (default 0)
    if numel(pos) > 4
        error('MATLAB:TooManyInputs', 'Too many input arguments.');
    end
    y = double(pos{1});
    if isvector(y)
        y = y(:);
    end
    sz = size(y);
    ns = sz(1);
    Y = reshape(y, ns, []);
    K = size(Y, 2);
    if numel(sz) == 2
        osz = [sz(2) 1];
    else
        osz = sz(2:end);
    end
    t = [];
    if numel(pos) >= 2
        t = double(pos{2}(:));
    end
    yf = Y(end, :);
    if numel(pos) >= 3 && ~isempty(pos{3})
        yf = double(pos{3}(:)');
    end
    yi = zeros(1, K);
    if numel(pos) >= 4 && ~isempty(pos{4})
        if ~mode
            error('ctrl:arg', ['stepinfo: stepinfo(y, t, yfinal, yinit) is R2021b syntax; ' ...
                'call ctrl_release(''R2021b'') to use the R2021b definitions']);
        end
        yi = double(pos{4}(:)');
    end
    if numel(yf) == 1 && K > 1
        yf = repmat(yf, 1, K);
    end
    if numel(yi) == 1 && K > 1
        yi = repmat(yi, 1, K);
    end
    % data form (mode + 2: a response that does not rise has RiseTime NaN)
    S = ctrl_mex('stepinfo_data', Y, t, yf, st, rt, 0, yi, mode + 2);
    S = reshape(S, osz);
else
    if numel(pos) > 1
        error('ctrl:unsupported', 'stepinfo: only stepinfo(sys, options) for models');
    end
    if ~ctrl_ismodel(pos{1})
        error('ctrl:unsupported', 'stepinfo: models of class %s are not supported', class(pos{1}));
    end
    if has_dly(pos{1})
        S = dstepinfo(pos{1}, reg, mop, st, rt, mode);
        return;
    end
    % genss: current value of the tunable blocks; uss: nominal value
    [p, ~] = ctrl_pack(pos{1}, reg);
    if islftlike(pos{1})
        p = ctrl_mex('getValue', p);
    end
    S = ctrl_mex(mop, p, st, rt, mode);
end
end

function x = str2chr(x)
% MATLAB strings (also Name=Value names) as char; cells of strings as
% cellstr
if isstring(x)
    if isscalar(x)
        x = char(x);
    else
        x = cellstr(x);
    end
elseif iscell(x)
    for i = 1:numel(x)
        if isstring(x{i}) && isscalar(x{i})
            x{i} = char(x{i});
        end
    end
end
end

function tf = onoff(v, name)
% 'on' / 'off' option value (char, string, logical, numeric or an on/off
% switch state, as the option objects of the releases since R2019b store it)
if isstring(v) && isscalar(v)
    v = char(v);
end
if ischar(v)
    if strcmpi(v, 'on')
        tf = true;
    elseif strcmpi(v, 'off')
        tf = false;
    else
        error('ctrl:arg', '%s must be ''on'' or ''off''', name);
    end
elseif (islogical(v) || isnumeric(v)) && isscalar(v)
    tf = v ~= 0;
else
    try
        tf = onoff(char(v), name);        % matlab.lang.OnOffSwitchState
    catch
        error('ctrl:arg', '%s must be ''on'' or ''off''', name);
    end
end
end

function rob_report(c, x)
% the summary robOptions('Display', 'on') prints
lb = c{1};
ub = c{2};
try
    tu = x.TimeUnit;
catch
    tu = 'seconds';
end
if lb == 0 && ub == 0 && isnan(c{3})
    fprintf('System is not nominally stable.\n');
    return;
end
if isinf(lb)
    fprintf('System is robustly stable for the modeled uncertainty.\n');
    fprintf(' -- It can tolerate any amount of the modeled uncertainty.\n');
    return;
end
if lb >= 1
    fprintf('System is robustly stable for the modeled uncertainty.\n');
elseif ub < 1
    fprintf('System is not robustly stable for the modeled uncertainty.\n');
else
    fprintf('Robust stability of the system for the modeled uncertainty is not determined.\n');
end
fprintf(' -- It can tolerate up to %s%% of the modeled uncertainty.\n', num2str(100 * lb, 3));
if isfinite(ub)
    fprintf(' -- There is a destabilizing perturbation amounting to %s%% of the modeled uncertainty.\n', ...
        num2str(100 * ub, 3));
    fprintf(' -- This perturbation causes an instability at the frequency %s rad/%s.\n', ...
        num2str(c{3}, 3), tu);
end
end

function S = dm_wp(S)
% WorstPerturbation fields of diskmargin structs: ctrl data -> ss
if ~isfield(S, 'WorstPerturbation')
    return;
end
for i = 1:numel(S)
    w = S(i).WorstPerturbation;
    if isfield(w, 'cls')
        S(i).WorstPerturbation = ctrl_unpack(w);
    else
        S(i).WorstPerturbation = struct('Input', ctrl_unpack(w.Input), ...
            'Output', ctrl_unpack(w.Output));
    end
end
end

function [p, reg] = pack_value(x, reg)
% packed model; genss / uss data replaced by the current / nominal value
[p, reg] = ctrl_pack(x, reg);
if isstruct(p) && isfield(p, 'M') && isfield(p, 'blk')
    p = ctrl_mex('getValue', p);
end
end


% ------------------------------------------------------------------------
% time delays
function t = has_dly(x)
t = false;
if any(strcmp(class(x), {'ss', 'tf', 'zpk'})) && ismatrix(x)
    [~, d] = ctrl_delays(x);
    t = any(d.Ti) || any(d.To) || any(d.Tio(:)) || ~isempty(d.tau);
end
end

function [P, reg] = dpack_all(a, reg)
P = cell(1, numel(a));
for i = 1:numel(a)
    if islftlike(a{i})
        error('ctrl:unsupported', 'genss/uss operands with time-delay models are not supported');
    end
    if ~(isnumeric(a{i}) || islogical(a{i}) || any(strcmp(class(a{i}), {'ss', 'tf', 'zpk'})))
        error('ctrl:unsupported', 'operands of class %s with time-delay models are not supported', ...
            class(a{i}));
    end
    [P{i}, reg] = ctrl_pack(a{i}, reg, true);
end
end

function Rs = ddisc(op, p, Ts, method, code, w0, thiran)
% c2d / d2c / d2d of a model with time delays (round-16 reference):
%   integer delays (within 1e4 eps) map unchanged (in samples / seconds);
%   zoh / foh: fractional delays exactly (ctrl_dsys_c2d_frac; tf / zpk
%     entry by entry: InputDelay and OutputDelay keep their integer parts,
%     the fractions join the IODelay of each entry, which is discretized
%     with that delay at its output: zoh IODelay + 1 and the same order,
%     foh one more state);
%   tustin / matched: fractional delays rounded (tf / zpk: the IODelay
%     with the fractions of InputDelay / OutputDelay; ss: each delay);
%     ThiranOrder > 0 (Thiran filters) is not supported;
%   matched with internal delays: Control:transformation:c2d11.
dl = p.delay;
p0 = rmfield(p, 'delay');
Ts0 = p.Ts;
if strcmp(op, 'd2c')
    Rs = dplain(op, p0, Ts, code, w0);
    Rs = dset(Rs, p, dl.Ti * Ts0, dl.To * Ts0, dl.Tio * Ts0, dl.tau * Ts0);
    return;
end
if strcmp(op, 'd2d')
    sc = Ts0;           % the delays in seconds
else
    sc = 1;
end
if strcmp(method, 'matched') && ~isempty(dl.tau)
    error('Control:transformation:c2d11', ...
        'The "matched" method cannot be used to discretize models with internal delays.');
end
rnd = any(strcmp(method, {'tustin', 'matched'}));
[kTi, fTi] = dsplit(dl.Ti * sc, Ts);
[kTo, fTo] = dsplit(dl.To * sc, Ts);
[ktau, ftau] = dsplit(dl.tau * sc, Ts);
if strcmp(p.cls, 'ss')
    frac = any(fTi) || any(fTo) || any(ftau);
    if frac && rnd && thiran > 0
        Rs = dthiran_ss(dplain(op, p0, Ts, code, w0), dl, sc, Ts, thiran, p);
    elseif frac && rnd
        Rs = dplain(op, p0, Ts, code, w0);
        Rs = dset(Rs, p, round(dl.Ti * sc / Ts), round(dl.To * sc / Ts), [], ...
            round(dl.tau * sc / Ts));
        if isfield(Rs, 'delay') && any(Rs.delay.tau == 0)
            % internal delays rounded to 0 are closed (probe7 tie/base:
            % 0.5 - 2.5e-16 samples -> none left)
            Rs = ctrl_mex('ddropzero', Rs);
        end
    elseif frac && strcmp(method, 'impulse')
        Rs = dimpfrac(p0, dl, Ts);
    elseif frac
        dfracok(method);
        if strcmp(op, 'd2d')
            q = ctrl_mex('d2c', p0, 0, 0);
            q.delay = struct('Ti', dl.Ti * sc, 'To', dl.To * sc, 'Tio', zeros(0), 'tau', dl.tau * sc);
        else
            q = p;
        end
        Rs = ctrl_mex('dc2dfrac', q, Ts, double(strcmp(method, 'foh')));
    else
        Rs = dplain(op, p0, Ts, code, w0);
        Rs = dset(Rs, p, kTi, kTo, [], ktau);
    end
    return;
end
% tf / zpk
ny = numel(dl.To);
nu = numel(dl.Ti);
R = reshape(fTi, 1, []) + reshape(fTo, [], 1) + reshape(dl.Tio, ny, nu) * sc / Ts;
[kR, fR] = dsplit(R, 1);
if ~any(fR(:))
    Rs = dset(dplain(op, p0, Ts, code, w0), p, kTi, kTo, kR, []);
    return;
end
if rnd && thiran > 0
    % each fractional entry delay R: floor(R) - (N - 1) samples and the
    % Thiran filter of order N for the rest (probe6 thiran_*: the product
    % with the plain discretization); the N - 1 samples come from the
    % IODelay, for SISO models also from the InputDelay / OutputDelay
    N = thiran;
    G = dplain(op, p0, Ts, code, w0);
    E = cell(ny, nu);
    for i = 1:ny
        for j = 1:nu
            e = ctrl_mex('subsys', G, i, j);
            if fR(i, j) == 0
                E{i, j} = e;
                continue;
            end
            need = N - 1;
            take = min(need, kR(i, j));
            kR(i, j) = kR(i, j) - take;
            need = need - take;
            if need > 0 && ny == 1 && nu == 1
                take = min(need, kTi(1));
                kTi(1) = kTi(1) - take;
                need = need - take;
                take = min(need, kTo(1));
                kTo(1) = kTo(1) - take;
                need = need - take;
            end
            if need > 0
                error('ctrl:unsupported', ['c2d: the delay of entry (%d, %d) is too short for ' ...
                    'a Thiran filter of order %d'], i, j, N);
            end
            E{i, j} = ctrl_mex('mtimes', e, ctrl_mex(p.cls, dthiran_tf(fR(i, j) + N - 1, N, Ts)));
        end
    end
    Rs = dassemble(p.cls, E, ny, nu, Ts);
    Rs = dset(Rs, p, kTi, kTo, kR, []);
    return;
end
if rnd
    Rs = dset(dplain(op, p0, Ts, code, w0), p, kTi, kTo, dtieround(R), []);
    return;
end
if ~strcmp(method, 'impulse')
    dfracok(method);
end
q0 = p0;
if strcmp(op, 'd2d')
    q0 = ctrl_mex(p.cls, ctrl_mex('d2c', p0, 0, 0));
end
E = cell(ny, nu);
for i = 1:ny
    for j = 1:nu
        e = ctrl_mex('subsys', p0, i, j);
        if fR(i, j) == 0
            E{i, j} = dplain(op, e, Ts, code, w0);
            continue;
        end
        es = ctrl_mex('ss', ctrl_mex('subsys', q0, i, j));
        dle = struct('Ti', 0, 'To', R(i, j) * Ts, 'Tio', zeros(0), 'tau', zeros(0, 1));
        if strcmp(method, 'impulse')
            % the sample delay k + 1 of the fraction: k as IODelay, the
            % one sample in the numerator (its constant term is zero)
            r = dimpfrac(es, dle, Ts);
            kR(i, j) = r.delay.To - 1;
            r = ctrl_mex('tf', rmfield(r, 'delay'));
            r.num{1} = [0, r.num{1}(1:end - 1)];
            E{i, j} = ctrl_mex(p.cls, r);
            continue;
        end
        es.delay = dle;
        r = ctrl_mex('dc2dfrac', es, Ts, double(strcmp(method, 'foh')));
        kR(i, j) = 0;
        if isfield(r, 'delay')
            kR(i, j) = r.delay.To;
            r = rmfield(r, 'delay');
        end
        E{i, j} = ctrl_mex(p.cls, r);
    end
end
Rs = dassemble(p.cls, E, ny, nu, Ts);
Rs = dset(Rs, p, kTi, kTo, kR, []);
end

function Rs = dassemble(cls, E, ny, nu, Ts)
% tf / zpk data from SISO entries E (ny-by-nu cell)
Rs = E{1, 1};
Rs.Ts = Ts;
if strcmp(cls, 'tf')
    Rs.num = cell(ny, nu);
    Rs.den = cell(ny, nu);
    for k = 1:ny * nu
        Rs.num{k} = E{k}.num{1};
        Rs.den{k} = E{k}.den{1};
    end
else
    Rs.z = cell(ny, nu);
    Rs.p = cell(ny, nu);
    Rs.k = zeros(ny, nu);
    for k = 1:ny * nu
        Rs.z{k} = E{k}.z{1};
        Rs.p{k} = E{k}.p{1};
        Rs.k(k) = E{k}.k(1);
    end
end
end

function Rs = dplain(op, p0, Ts, code, w0)
% the delay-free discretization (the paths of the c2d case)
if strcmp(op, 'd2c')
    Rs = ctrl_mex('d2c', p0, code, w0);
else
    Rs = ctrl_mex(op, p0, Ts, code, w0);
end
if isfield(Rs, 'cls') && isfield(p0, 'cls') && ~strcmp(Rs.cls, p0.cls)
    Rs = ctrl_mex(p0.cls, Rs);
end
end

function Rs = dset(Rs, p, Ti, To, Tio, tau)
nt = numel(p.delay.tau);
if ~strcmp(p.cls, 'ss')
    Tio = reshape(Tio, numel(To), numel(Ti));
else
    Tio = zeros(0);
end
Rs.delay = struct('Ti', reshape(Ti, [], 1), 'To', reshape(To, [], 1), 'Tio', Tio, ...
    'tau', reshape(tau, nt, 1));
end

function [k, f] = dsplit(T, Ts)
% T = (k + f) Ts, f = 0 within 1e4 eps of an integer (ctrl_delay_split)
x = T / Ts;
r = round(x);
near = abs(x - r) <= 1e4 * eps * max(x, 1);
k = floor(x);
k(near) = r(near);
f = x - k;
f(near) = 0;
end

function k = dtieround(R)
% tustin / matched rounding of the entry delays R (samples, tf / zpk):
% to the nearest integer, half-sample ties up, except in MIMO models an
% exact tie whose model has no other fractional entry goes down (probe6
% tie_*, probe7 tie/*: [0 2; 0.5 3] -> [0 2; 0 3], [0 2; 0.5 3.5] ->
% [0 2; 1 3], [0 2.5; 0.5 3] -> [0 3; 1 3]; SISO, row and column
% models: 0.5 -> 1)
k = round(R);
if size(R, 1) < 2 || size(R, 2) < 2
    return;
end
[kk, f] = dsplit(R, 1);
fr = f ~= 0;
tie = abs(f - 0.5) <= 1e-9;
for t = reshape(find(tie), 1, [])
    other = fr;
    other(t) = false;
    if ~any(other(:))
        k(t) = kk(t);
    end
end
end

function th = dthiran_tf(D, N, Ts)
% Thiran all-pass filter of order N for a delay of D samples (tf data):
% den 1 + a_1 z^-1 + ... + a_N z^-N, num its reverse,
% a_k = (-1)^k C(N, k) prod_{i=0}^{N} (D - N + i) / (D - N + k + i)
a = zeros(1, N + 1);
a(1) = 1;
for k = 1:N
    v = 1;
    for i = 0:N
        v = v * (D - N + i) / (D - N + k + i);
    end
    a(k + 1) = (-1)^k * nchoosek(N, k) * v;
end
th = struct('cls', 'tf', 'num', {{fliplr(a)}}, 'den', {{a}}, 'Ts', Ts);
end

function Rs = dthiran_ss(R, dl, sc, Ts, N, p)
% ss data R (plain discretization of H) with every fractional delay x
% samples (input, output, internal) as floor(x) - (N - 1) samples and a
% Thiran filter of order N for the rest on that channel (internal: on the
% z output of H, inside the delay loop)
nt = numel(dl.tau);
[pp, mm] = size(R.D);
xi = [reshape(dl.Ti * sc / Ts, [], 1); zeros(nt, 1)];
xo = [reshape(dl.To * sc / Ts, [], 1); reshape(dl.tau * sc / Ts, [], 1)];
ki = zeros(mm, 1);
ko = zeros(pp, 1);
[ki(:), fi] = dsplit(xi, 1);
[ko(:), fo] = dsplit(xo, 1);
Fi = dthiran_bank(fi, ki, N, Ts);
Fo = dthiran_bank(fo, ko, N, Ts);
ki(fi > 0) = ki(fi > 0) - (N - 1);
ko(fo > 0) = ko(fo > 0) - (N - 1);
if any(ki < 0) || any(ko < 0)
    error('ctrl:unsupported', 'c2d: a delay is too short for a Thiran filter of order %d', N);
end
Rs = ctrl_mex('ss', ctrl_mex('mtimes', Fo, ctrl_mex('mtimes', R, Fi)));
ny = pp - nt;
nu = mm - nt;
Rs = dset(Rs, p, ki(1:nu), ko(1:ny), [], ko(ny + 1:end));
end

function F = dthiran_bank(f, k, N, Ts)
% diagonal ss: Thiran filter (order N, delay f + N - 1) where f > 0, else 1
F = [];
for i = 1:numel(f)
    if f(i) > 0
        e = ctrl_mex('ss', dthiran_tf(f(i) + N - 1, N, Ts));
    else
        e = struct('cls', 'ss', 'A', zeros(0), 'B', zeros(0, 1), 'C', zeros(1, 0), 'D', 1, ...
            'E', [], 'Ts', Ts);
    end
    if isempty(F)
        F = e;
    else
        F = ctrl_mex('append', F, e);
    end
end
end

function Rs = dimpfrac(p0, dl, Ts)
% c2d impulse of ss data p0 with delays dl (seconds), some not multiples
% of Ts: the samples Ts h(n Ts - T) exactly (probe6 imp_*). The delay
% (k + f) Ts becomes k + 1 samples and the fraction e^{A (1 - f) Ts}
% enters the delayed side: output i: C_i P, D_i = Ts C_i P B; input j:
% B_j = Ts Phi P B_j, D_j = Ts C P B_j (Phi = e^{A Ts}; the continuous D
% is not used, as in the plain impulse method). Fractions on inputs and
% outputs at once: SISO only (their sum on the output).
if ~isempty(dl.tau)
    [~, ft] = dsplit(dl.tau, Ts);
    if any(ft)
        error('Control:transformation:c2d04', ['The "impulse" method cannot be used to ' ...
            'discretize models with fractional internal delays.']);
    end
    error('ctrl:unsupported', ['c2d impulse: internal delays together with fractional ' ...
        'input/output delays are not supported']);
end
q = ctrl_mex('ss', p0);
if ~isempty(q.E)
    error('ctrl:unsupported', 'c2d impulse: descriptor models with fractional delays are not supported');
end
[ny, nu] = size(q.D);
Ti = zeros(nu, 1);
To = zeros(ny, 1);
if ~isempty(dl.Ti), Ti = dl.Ti(:); end
if ~isempty(dl.To), To = dl.To(:); end
[kTi, fTi] = dsplit(Ti, Ts);
[kTo, fTo] = dsplit(To, Ts);
if any(fTi) && any(fTo)
    if ny ~= 1 || nu ~= 1
        error('ctrl:unsupported', ['c2d impulse: fractional input and output delays ' ...
            'together are supported for SISO models only']);
    end
    [kTo, fTo] = dsplit(Ti + To, Ts);
    kTi = 0;
    fTi = 0;
end
R = ctrl_mex('c2d', q, Ts, 2, 0);
A = q.A;
B = q.B;
C = q.C;
Phi = R.A;
for i = 1:ny
    if fTo(i) > 0
        P = expm(A * ((1 - fTo(i)) * Ts));
        R.C(i, :) = C(i, :) * P;
        R.D(i, :) = Ts * C(i, :) * P * B;
        kTo(i) = kTo(i) + 1;
    end
end
for j = 1:nu
    if fTi(j) > 0
        P = expm(A * ((1 - fTi(j)) * Ts));
        R.B(:, j) = Ts * Phi * P * B(:, j);
        R.D(:, j) = Ts * C * P * B(:, j);
        kTi(j) = kTi(j) + 1;
    end
end
R.delay = struct('Ti', kTi, 'To', kTo, 'Tio', zeros(0), 'tau', zeros(0, 1));
Rs = R;
end

function dfracok(method)
if ~any(strcmp(method, {'zoh', 'foh'}))
    error('ctrl:unsupported', 'method %s with delays that are not multiples of the sample time is not supported', method);
end
end

function Rs = dconnect(P, nv, in_src, out_src, simp, nz)
% connect with time-delay blocks: every delay of a block (input, internal,
% output, in this order; blocks in order) becomes an internal delay of the
% result. Each block is made delay-free with one extra input w and output
% z per delay (w = z delayed), these channels are made external, and the
% delay-free connect closes the loops (round-16 reference: plant_delay,
% ctrl_delay, both, ss_delay).
nb = numel(P);
nin = zeros(1, nb);
nout = zeros(1, nb);
nw = zeros(1, nb);
tau = zeros(0, 1);
for k = 1:nb
    if isstruct(P{k}) && isfield(P{k}, 'M') && isfield(P{k}, 'blk')
        error('ctrl:unsupported', 'connect: genss blocks (tunable blocks, analysis points) with time-delay models are not supported');
    end
    if isstruct(P{k}) && isfield(P{k}, 'delay')
        ny = numel(P{k}.delay.To);      % (ss with internal delays: P{k} is H)
        nu = numel(P{k}.delay.Ti);
    else
        [ny, nu] = ctrl_dims(P{k});
    end
    nin(k) = nu;
    nout(k) = ny;
    if isstruct(P{k}) && isfield(P{k}, 'delay')
        [P{k}, tk] = daugment(ctrl_mex('dconvert', P{k}, 'ss'));
        nw(k) = numel(tk);
        tau = [tau; tk]; %#ok<AGROW>
    end
end
off = [0, cumsum(nout + nw)];           % new first output index per block
oldoff = [0, cumsum(nout)];
map = zeros(1, sum(nout));
for k = 1:nb
    map(oldoff(k) + (1:nout(k))) = off(k) + (0:nout(k) - 1);
end
src = in_src;
src(src >= 0) = map(src(src >= 0) + 1);
osrc = out_src;
osrc(osrc >= 0) = map(osrc(osrc >= 0) + 1);
in2 = [];
p = 0;
kw = 0;
for k = 1:nb
    in2 = [in2, src(p + (1:nin(k))), -2 - (nv + kw + (0:nw(k) - 1))]; %#ok<AGROW>
    p = p + nin(k);
    kw = kw + nw(k);
end
in2 = [in2, src(p + 1:end)];
zsrc = [];
for k = 1:nb
    zsrc = [zsrc, off(k) + nout(k) + (0:nw(k) - 1)]; %#ok<AGROW>
end
Rs = ctrl_mex('connect', P, nv + numel(tau), in2, [osrc, zsrc], double(simp));
if isfield(Rs, 'M')
    error('ctrl:unsupported', 'connect: genss results with time delays are not supported');
end
Rs.delay = struct('Ti', zeros(nv, 1), 'To', zeros(nz, 1), 'Tio', zeros(0), 'tau', tau);
end

function [q, tk] = daugment(h)
% ss block with delays -> delay-free ss with inputs [u; w] and outputs
% [y; z], w = z delayed by tk = [Ti(Ti > 0); tau; To(To > 0)]
d = h.delay;
nu = numel(d.Ti);
ny = numel(d.To);
ni = numel(d.tau);
n = size(h.A, 1);
Bu = h.B(:, 1:nu);  Bw = h.B(:, nu+1:end);
Cy = h.C(1:ny, :);  Cz = h.C(ny+1:end, :);
Duu = h.D(1:ny, 1:nu);  Dyw = h.D(1:ny, nu+1:end);
Dzu = h.D(ny+1:end, 1:nu);  Dzw = h.D(ny+1:end, nu+1:end);
SI = find(d.Ti(:)' > 0);
SO = find(d.To(:)' > 0);
mi = numel(SI);
mo = numel(SO);
KI = ones(nu, 1);
KI(SI) = 0;
KO = ones(ny, 1);
KO(SO) = 0;
EI = zeros(mi, nu);
for i = 1:mi
    EI(i, SI(i)) = 1;
end
EO = zeros(ny, mo);
for i = 1:mo
    EO(SO(i), i) = 1;
end
B = [Bu .* KI', Bu(:, SI), Bw, zeros(n, mo)];
C = [Cy .* KO; zeros(mi, n); Cz; Cy(SO, :)];
D = [KO .* Duu .* KI', KO .* Duu(:, SI), KO .* Dyw, EO; ...
    EI, zeros(mi, mi + ni + mo); ...
    Dzu .* KI', Dzu(:, SI), Dzw, zeros(ni, mo); ...
    Duu(SO, :) .* KI', Duu(SO, SI), Dyw(SO, :), zeros(mo, mo)];
q = rmfield(h, 'delay');
q.B = B;
q.C = C;
q.D = D;
tk = [reshape(d.Ti(SI), [], 1); reshape(d.tau, [], 1); reshape(d.To(SO), [], 1)];
end

function Rs = dloopsens(P, C)
% loopsens with time delays: the closed loops by the delay algebra (ss
% with internal delays), Li = C*P and Lo = P*C in their product class;
% Poles and Stable are NaN (MATLAB, round-14 reference)
nu = dnio(P, 2);
ny = dnio(P, 1);
Li = ctrl_mex('dmtimes', C, P);
Lo = ctrl_mex('dmtimes', P, C);
f = @(x, y) ctrl_mex('dconvert', ctrl_mex('dfeedback', x, y, -1), 'ss');
Rs = struct('cls', 'fields', 'names', ...
    {{'Si', 'Ti', 'Li', 'So', 'To', 'Lo', 'PSi', 'CSo', 'Poles', 'Stable'}}, ...
    'vals', {{f(eye(nu), Li), f(Li, eye(nu)), Li, f(eye(ny), Lo), f(Lo, eye(ny)), Lo, ...
    f(P, C), f(C, P), NaN, NaN}});
end

function n = dnio(p, k)
% outputs (k = 1) / inputs (k = 2) of packed data that may carry delays
if isstruct(p) && isfield(p, 'delay')
    if k == 1
        n = numel(p.delay.To);
    else
        n = numel(p.delay.Ti);
    end
else
    [ny, nu] = ctrl_dims(p);
    n = ny * (k == 1) + nu * (k == 2);
end
end

function c = ddiskmargin(p, sg, r20)
% [DM, MM] = diskmargin(L) with time delays. Discrete: absorbed (exact).
% Continuous: from the exact response on a grid that resolves the delays
% (dmargins' grid), peaks refined by golden-section search; loop k alone:
% 1/max|S_kk - a|, all loops: 1/peak of the mussv bounds of S - aI
% (a = (1 - sigma)/2, S = (I + L)^-1). An unstable closed loop (Nyquist
% count of det(I + L), input/output delays only) gives zero margins.
if p.Ts ~= 0
    c = ctrl_mex('diskmargin', ctrl_mex('dabsorb', p), sg, r20);
    return;
end
q = ctrl_mex('dconvert', p, 'ss');
n = numel(q.delay.To);
if n ~= numel(q.delay.Ti)
    error('Robust:analysis:diskmargin1', 'The open-loop response L must be square.');
end
a = (1 - sg) / 2;
Sf = @(w) dsens(ctrl_mex('dfreqresp', q, w));
w = ddmgrid(q);
st = ddmstable(q, w);
DM = repmat(ddmzero(sg, r20, n), n, 1);
MM = ddmzero(sg, r20, n);
if ~st
    c = {DM, MM};
    return;
end
S = Sf(w);
for k = 1:n
    v = abs(reshape(S(k, k, :), 1, []) - a);
    [pk, wk] = ddmpeak(@(x) abs(dpage(Sf(x), k, k) - a), w, v);
    d = zeros(n, 1);
    if pk > 0
        d(k) = 1 / (dpage(Sf(wk), k, k) - a);
    end
    DM(k) = ddmfill(1 / pk, 1 / pk, wk, sg, r20, d, 0);
end
if n == 1
    MM = DM(1);
else
    blk = repmat([1 1], n, 1);
    mu = @(x) ddmmu(dsubI(Sf(x), a), blk);
    [pk, wk] = ddmpeak(@(x) mu(x), w, mu(w));
    c1 = ctrl_mex('mussv', dsubI(Sf(wk), a), blk);
    lb = c1{1}(2);
    d = reshape(c1{4}, [], 1);
    MM = ddmfill(1 / pk, 1 / max(lb, eps), wk, sg, r20, d, 0);
end
c = {DM, MM};
end

function R = ddiskmargin_io(P, C, sg, r20)
% MMIO = diskmargin(P, C) with time delays: all plant inputs and outputs
% at once, mussv of [Si, -C So; P Si, So] - aI on the exact response
if P.Ts ~= 0 || (isstruct(C) && C.Ts ~= 0)
    R = ctrl_mex('diskmargin_io', ctrl_mex('dabsorb', P), ddabs(C), sg, r20);
    return;
end
nu = dnio(P, 2);
ny = dnio(P, 1);
a = (1 - sg) / 2;
L = ctrl_mex('dconvert', ctrl_mex('dmtimes', P, C), 'ss');
w = ddmgrid(L);
blk = repmat([1 1], nu + ny, 1);
Mf = @(x) dsubI(dioM(ctrl_mex('dfreqresp', P, x), dcfr(C, x, nu, ny)), a);
if ~ddmstable(L, w)
    R = ddmzero(sg, r20, [nu, ny]);
    return;
end
mu = @(x) ddmmu(Mf(x), blk);
[pk, wk] = ddmpeak(mu, w, mu(w));
c1 = ctrl_mex('mussv', Mf(wk), blk);
d = reshape(c1{4}, [], 1);
R = ddmfill(1 / pk, 1 / max(c1{1}(2), eps), wk, sg, r20, d, [nu, ny]);
end

function q = ddabs(C)
q = C;
if isstruct(C) && isfield(C, 'delay')
    q = ctrl_mex('dabsorb', C);
end
end

function H = dcfr(C, w, nu, ny)
% frequency response of C (a numeric matrix: constant)
if isnumeric(C)
    H = repmat(double(C), [1, 1, numel(w)]);
    if isscalar(C) && nu * ny > 1
        H = repmat(double(C) * eye(nu, ny), [1, 1, numel(w)]);
    end
else
    H = ctrl_mex('dfreqresp', C, w);
end
end

function M = dioM(P, C)
[ny, nu, N] = size(P);
M = zeros(nu + ny, nu + ny, N);
for i = 1:N
    Pi = P(:, :, i);
    Ci = C(:, :, i);
    Si = inv(eye(nu) + Ci * Pi);
    So = inv(eye(ny) + Pi * Ci);
    M(:, :, i) = [Si, -Ci * So; Pi * Si, So];
end
end

function M = dsubI(M, a)
% M(:, :, i) - a I on every page
for i = 1:size(M, 3)
    M(:, :, i) = M(:, :, i) - a * eye(size(M, 1));
end
end

function S = dsens(H)
[n, ~, N] = size(H);
S = zeros(n, n, N);
for i = 1:N
    S(:, :, i) = inv(eye(n) + H(:, :, i));
end
end

function v = dpage(S, i, j)
v = S(i, j, 1);
end

function m = ddmmu(M, blk)
c = ctrl_mex('mussv', M, blk);
m = reshape(c{1}(1, 1, :), 1, []);
end

function w = ddmgrid(q)
% dmargins' grid: delays resolved (spacing pi/(16 T)) up to
% max(110 max|pole, zero|, 10 pi/T)
d = q.delay;
p0 = ctrl_mex('nodelay', q);
T = max(sum([max([d.To(:); 0]), max([d.Ti(:); 0]), sum(d.tau(:))]), eps);
r = ctrl_mex('pole', p0);
if size(p0.D, 1) == size(p0.D, 2)
    r = [r; dzeros(p0)];
end
r = abs(r(isfinite(r) & abs(r) > 0));
wmax = max([110 * max([r; 0]), 10 * pi / T]);
wmin = 1e-3;
if ~isempty(r)
    wmin = min(r) / 100;
end
w = unique([0, logspace(log10(wmin) - 2, log10(wmax), 4000), wmin:pi / (16 * T):wmax]);
end

function [pk, wk] = ddmpeak(f, w, v)
% largest value of f on the grid w (values v), the five largest local
% maxima refined by golden-section search between their neighbours
v(isnan(v)) = -Inf;              % undefined points (0*Inf at a pole on the axis)
[~, o] = sort(v, 'descend');
loc = find([true, v(2:end-1) >= v(1:end-2) & v(2:end-1) >= v(3:end), true]);
loc = intersect(o, loc, 'stable');
pk = v(o(1));
wk = w(o(1));
if ~isfinite(pk)
    return;
end
g = (sqrt(5) - 1) / 2;
for i = loc(1:min(5, end))
    lo = w(max(i - 1, 1));
    hi = w(min(i + 1, numel(w)));
    x1 = hi - g * (hi - lo);
    x2 = lo + g * (hi - lo);
    f1 = f(x1);
    f2 = f(x2);
    for it = 1:80
        if f1 >= f2
            hi = x2; x2 = x1; f2 = f1;
            x1 = hi - g * (hi - lo); f1 = f(x1);
        else
            lo = x1; x1 = x2; f1 = f2;
            x2 = lo + g * (hi - lo); f2 = f(x2);
        end
        if hi - lo <= 1e-12 * max(hi, 1e-300)
            break;
        end
    end
    [fm, j] = max([f1, f2, v(i)]);
    xs = [x1, x2, w(i)];
    if fm > pk
        pk = fm;
        wk = xs(j);
    end
end
end

function st = ddmstable(q, w)
% closed-loop stability of feedback(L, I) with time delays: Nyquist count
% of det(I + L(jw)) (open-loop poles: those of the zero-delay model;
% input/output delays). Internal delays: the closed loop's
% characteristic roots (dlstable).
st = true;
if dint(q)
    n = numel(q.delay.To);
    st = dlstable(ctrl_mex('dfeedback', q, eye(n), -1));
    return;
end
p0 = ctrl_mex('nodelay', q);
pl = ctrl_mex('pole', p0);
sc = max([abs(pl); 1]);
if any(abs(real(pl)) <= 1e-10 * sc & abs(pl) > 1e-10 * sc)
    return;
end
m = nnz(abs(pl) <= 1e-10 * sc);
P = nnz(real(pl) > 1e-10 * sc);
lo = max(min(w(w > 0)) * 1e-3, 1e-9);
W = max(w) * 10;
T = max(sum([max([q.delay.To(:); 0]), max([q.delay.Ti(:); 0])]), eps);
ww = unique([logspace(log10(lo), log10(W), 20000), lo:pi / (32 * T):W]);
H = ctrl_mex('dfreqresp', q, ww);
n = size(H, 1);
g = zeros(1, numel(ww));
for i = 1:numel(ww)
    g(i) = det(eye(n) + H(:, :, i));
end
D1 = sum(angle(g(2:end) ./ g(1:end-1)));
Z = P - (2 * D1 - m * pi) / (2 * pi);
st = abs(Z) < 0.25;
end

function c = drobstab(p, bnd, band, wv)
% robstab of genss/uss data p with delay blocks (continuous): the cell of
% ctrl_mex('robstab') (bounds, wcu, Frequency, Bounds, worst
% perturbations, [], nominal stability). The uncertain channels' response
% M(jw) (tunable and analysis-point blocks at their value, delays exact)
% scaled by the ultidyn bounds; mu bounds by mussv on dmargins' grid, the
% largest peaks refined by golden-section search. Margin = 1/peak of the
% upper bound (LowerBound) and 1/lower bound there (UpperBound). Nominal
% stability: Nyquist count with the internal delays (dstable).
if p.M.Ts ~= 0
    error('ctrl:unsupported', 'robstab: discrete-time models with time delays are not supported');
end
nb = numel(p.blk);
types = [p.blk(p.occ).type];
U = find(types == 3);
q = ctrl_mex('getValue', p);
if ~isfield(q, 'delay')
    q.delay = struct('Ti', [], 'To', [], 'Tio', [], 'tau', zeros(0, 1));
end
[ny0, nu0] = ctrl_dims(q);
if isempty(q.delay.Ti), q.delay.Ti = zeros(nu0, 1); end
if isempty(q.delay.To), q.delay.To = zeros(ny0, 1); end
blk = zeros(numel(U), 2);
for k = 1:numel(U)
    b = p.blk(p.occ(U(k)));
    blk(k, :) = [b.ny, b.nu];
end
wz = cell(1, nb);
for i = 1:nb
    wz{i} = ctrl_mex('rsinterp', zeros(p.blk(i).ny, p.blk(i).nu), 0, 0);
end
Mf = @(w) drsM(p, bnd, w);
if ~isempty(wv)
    % frequency by frequency (robstab(usys, w))
    nf = numel(wv);
    lbw = Inf(nf, 1);
    ubw = Inf(nf, 1);
    W = repmat(wz, nf, 1);
    for k = 1:nf
        [lbw(k), ubw(k), W(k, :)] = drspoint(p, bnd, blk, U, Mf, wv(k), wz);
    end
    [UB, kc] = min(ubw);
    LB = min(lbw);
    cf = NaN;
    wcu = wz;
    if isfinite(UB)
        cf = wv(kc);
        wcu = W(kc, :);
    end
    c = {LB, UB, cf, wcu, wv(:), [lbw, ubw], W, [], dlstable(q)};
    return;
end
if ~dlstable(q)
    c = {0, 0, NaN, wz, NaN, [0 0], wz, [], false};
    return;
end
if isempty(U)
    % no uncertain block: infinite margins, CriticalFrequency NaN (MATLAB,
    % classes/robstab/tf_delay)
    c = {Inf, Inf, NaN, wz, NaN, [Inf Inf], wz, [], true};
    return;
end
w = ddmgrid(q);
if ~isempty(band)
    w = unique([band(1), w(w >= band(1) & w <= band(2)), band(2)]);
end
mu = @(x) ddmmu(Mf(x), blk);
f = @(x) mu(min(max(x, w(1)), w(end)));
[pk, wk] = ddmpeak(f, w, mu(w));
[LB, UB, wcu] = drspoint(p, bnd, blk, U, Mf, wk, wz);
if pk > 0 && isfinite(pk)
    LB = 1 / pk;
end
cf = wk;
if ~isfinite(UB)
    cf = 0;                     % stable for every perturbation (MATLAB)
end
c = {LB, UB, cf, wcu, cf, [LB, UB], wcu, [], true};
end

function [lb, ub, wcu] = drspoint(p, bnd, blk, U, Mf, w0, wz)
% margins at w0 (1/mu upper, 1/mu lower) and the worst-case blocks there
wcu = wz;
c1 = ctrl_mex('mussv', Mf(w0), blk);
mub = c1{1}(1, 1, 1);
mlb = c1{1}(1, 2, 1);
lb = 1 / mub;
ub = 1 / mlb;
if ~(mlb > 0)
    lb = Inf;
    ub = Inf;
    return;
end
v = ctrl_mex('mussvextract', blk, c1{1}, c1{2}, c1{3}, c1{4});
VD = v{1};
r = 0;
cc = 0;
for k = 1:numel(U)
    i = p.occ(U(k));
    b = p.blk(i);
    d = VD(r + (1:b.ny), cc + (1:b.nu)) * bnd(i);
    wcu{i} = ctrl_mex('rsinterp', d, w0, 0);
    r = r + b.ny;
    cc = cc + b.nu;
end
end

function MU = drsM(p, bnd, w)
% uncertain-channel response (z_U <- w_U) of LFT data p at w: tunable /
% analysis-point blocks at value - offset, delay blocks e^{-j w tau},
% ultidyn columns scaled by their bounds
P = ctrl_mex('freqresp', p.M, w(:).');
nocc = numel(p.occ);
[pp, mm] = size(p.M.D);
NW = 0;
NZ = 0;
for q = 1:nocc
    NW = NW + p.blk(p.occ(q)).ny;
    NZ = NZ + p.blk(p.occ(q)).nu;
end
nu = mm - NW;
ny = pp - NZ;
cw = nu;
cz = ny;
wU = [];
zU = [];
wR = [];
zR = [];
sc = [];
th = {};
for q = 1:nocc
    i = p.occ(q);
    b = p.blk(i);
    wi = cw + (1:b.ny);
    zi = cz + (1:b.nu);
    cw = cw + b.ny;
    cz = cz + b.nu;
    if b.type == 3
        wU = [wU, wi]; %#ok<AGROW>
        zU = [zU, zi]; %#ok<AGROW>
        sc = [sc, repmat(bnd(i), 1, b.ny)]; %#ok<AGROW>
    else
        wR = [wR, wi]; %#ok<AGROW>
        zR = [zR, zi]; %#ok<AGROW>
        th{end + 1} = b; %#ok<AGROW>
    end
end
N = numel(w);
MU = zeros(numel(zU), numel(wU), N);
for k = 1:N
    Pk = P(:, :, k);
    T = zeros(numel(wR), numel(zR));
    r = 0;
    cc = 0;
    for j = 1:numel(th)
        b = th{j};
        if b.type == 5
            v = exp(-1i * w(k) * b.value);
        else
            v = b.value;
            if ~isempty(b.offset)
                v = v - b.offset;
            end
        end
        T(r + (1:b.ny), cc + (1:b.nu)) = v;
        r = r + b.ny;
        cc = cc + b.nu;
    end
    A = Pk(zU, wU);
    if ~isempty(wR)
        A = A + Pk(zU, wR) * T * ((eye(numel(zR)) - Pk(zR, wR) * T) \ Pk(zR, wU));
    end
    MU(:, :, k) = A * diag(sc);
end
end

function st = dlstable(q)
% stability of a continuous delayed ss q (H and internal delays tau;
% input/output delays do not matter). The characteristic function
% chi(s) = det(sI - A) det(I - Theta(s) H22(s)), Theta = diag(e^{-s tau}),
% has P + W zeros with Re s > e, P the eigenvalues of A there and W the
% clockwise winding of det(I - Theta H22) along Re s = e (twice that on
% the upper half, the response being conjugate symmetric). e = 1e-7 of
% the pole scale (eigenvalues of A on the imaginary axis stay left of
% the contour; roots in 0 < Re s <= e are taken as stable). Assumes
% ||D22|| < 1 (retarded type, no neutral chains).
p0 = rmfield(q, 'delay');        % H (delay channels last)
nt = numel(q.delay.tau);
pl = ctrl_mex('pole', p0);
sc = max([abs(pl(isfinite(pl))); 1]);
e = 1e-7 * sc;
if nt == 0
    st = ~any(real(pl) >= -1e-10 * sc);
    return;
end
[pp, mm] = size(p0.D);
H22 = p0;
H22.B = p0.B(:, mm - nt + 1:end);
H22.C = p0.C(pp - nt + 1:end, :);
H22.D = p0.D(pp - nt + 1:end, mm - nt + 1:end);
if norm(H22.D) >= 1
    error('ctrl:unsupported', 'neutral time-delay systems (||D22|| >= 1) are not supported');
end
P = nnz(real(pl) > e);
% H22 on Re s = e: the model with A - e E
if isempty(H22.E)
    H22.A = H22.A - e * eye(size(H22.A));
else
    H22.A = H22.A - e * H22.E;
end
tau = q.delay.tau(:);
T = max(sum(tau), eps);
W = max([1e3, 1e3 * sc, 400 * pi / T]);
ww = unique([0, logspace(log10(e) - 3, log10(W), 20000), 0:pi / (32 * T):W]);
H = ctrl_mex('freqresp', H22, ww);
g = zeros(1, numel(ww));
for i = 1:numel(ww)
    g(i) = det(eye(nt) - diag(exp(-(e + 1i * ww(i)) * tau)) * H(:, :, i));
end
if ~all(isfinite(g)) || any(abs(g) < 1e-13)
    error('ctrl:unsupported', 'characteristic roots on the stability boundary');
end
Wn = -2 * sum(angle(g(2:end) ./ g(1:end-1))) / (2 * pi);
st = round(P + Wn) == 0;
end

function S = ddmfill(alpha, ub, wk, sg, r20, d, io)
% one diskmargin struct (ctrl_diskm_fill; R2020a: negative gmin and
% WorstPerturbation from the disk perturbations d at wk)
a = (1 - sg) / 2;
b = (1 + sg) / 2;
if ~isfinite(alpha)
    g1 = -Inf;
    if b > 0
        g1 = -a / b;
    end
    g2 = g1;
    gmax = Inf;
else
    g1 = (1 - a * alpha) / (1 + b * alpha);
    if 1 - b * alpha ~= 0
        g2 = (1 + a * alpha) / (1 - b * alpha);
    else
        g2 = Inf;
    end
    gmax = Inf;
    if b * alpha < 1
        gmax = g2;
    end
end
if isinf(g2) && g2 > 0
    cc = g1;
elseif g1 == -Inf || g1 + g2 == 0
    cc = -1;
else
    cc = (1 + g1 * g2) / (g1 + g2);
end
cc = min(max(cc, -1), 1);
pm = acos(cc) * 180 / pi;
gmin = max(g1, 0);
if r20
    gmin = g1;
end
S = struct('GainMargin', [gmin, gmax], 'PhaseMargin', [-pm, pm], 'DiskMargin', alpha, ...
    'LowerBound', alpha, 'UpperBound', ub, 'Frequency', wk);
if r20
    if isscalar(io)
        S.WorstPerturbation = ctrl_mex('diskmwp', d, wk, sg, 0);
    else
        S.WorstPerturbation = struct('Input', ctrl_mex('diskmwp', d(1:io(1)), wk, sg, 0), ...
            'Output', ctrl_mex('diskmwp', d(io(1)+1:end), wk, sg, 0));
    end
end
end

function S = ddmzero(sg, r20, n)
% the margins of an unstable closed loop
S = struct('GainMargin', [1, 1], 'PhaseMargin', [-0, 0], 'DiskMargin', 0, ...
    'LowerBound', 0, 'UpperBound', 0, 'Frequency', NaN);
if r20
    if isscalar(n)
        S.WorstPerturbation = ctrl_mex('diskmwp', zeros(n, 1), 0, sg, 0);
    else
        S.WorstPerturbation = struct('Input', ctrl_mex('diskmwp', zeros(n(1), 1), 0, sg, 0), ...
            'Output', ctrl_mex('diskmwp', zeros(n(2), 1), 0, sg, 0));
    end
end
end

function t = dint(p)
t = isstruct(p) && isfield(p, 'delay') && ~isempty(p.delay.tau);
end

function c = dclass(p)
c = 'double';
if isstruct(p)
    c = p.cls;
end
end

function [Rs, reg] = delay_op(op, a, reg)
% operations on ss/tf/zpk models with time delays (MATLAB's rules,
% measured in ref_delay.mat; ctrl_dsys_ops.c)
[P, reg] = dpack_all(a, reg);
switch op
    case {'plus', 'minus'}
        if numel(P) ~= 2
            error('ctrl:arg', '%s needs two operands', op);
        end
        Rs = ctrl_mex('dplus', P{1}, P{2}, 1 - 2 * strcmp(op, 'minus'));
    case 'mtimes'
        if numel(P) ~= 2
            error('ctrl:arg', 'mtimes needs two operands');
        end
        Rs = ctrl_mex('dmtimes', P{1}, P{2});
    case {'horzcat', 'vertcat', 'append', 'blkdiag'}
        mop = ['d' op];
        if strcmp(op, 'blkdiag')
            mop = 'dappend';
        end
        Rs = P{1};
        for i = 2:numel(P)
            Rs = ctrl_mex(mop, Rs, P{i});
        end
    case 'series'
        if numel(P) ~= 2
            error('ctrl:unsupported', 'series with channel indices: models with time delays are not supported');
        end
        Rs = ctrl_mex('dmtimes', P{2}, P{1});
    case 'parallel'
        if numel(P) ~= 2
            error('ctrl:unsupported', 'parallel with channel indices: models with time delays are not supported');
        end
        Rs = ctrl_mex('dplus', P{1}, P{2}, 1);
    case 'feedback'
        rest = a(3:end);
        if ~all(cellfun(@isnumeric, rest)) || numel(P) < 2
            error('ctrl:unsupported', 'feedback: only numeric sign/index arguments are supported');
        end
        sg = -1;
        if numel(rest) == 1 || numel(rest) == 3
            sg = double(rest{end});
        end
        if numel(rest) >= 2
            [ny1, nu1] = ctrl_dims(P{1});
            Rs = ctrl_mex('dfeedback', P{1}, P{2}, sg, subs(rest{1}, nu1), subs(rest{2}, ny1));
        else
            Rs = ctrl_mex('dfeedback', P{1}, P{2}, sg);
        end
    case 'lft'
        if numel(a) == 4
            Rs = ctrl_mex('dlft', P{1}, P{2}, double(a{3}), double(a{4}));
        elseif numel(a) == 2
            Rs = ctrl_mex('dlft', P{1}, P{2});
        else
            error('ctrl:unsupported', 'lft: unsupported argument form');
        end
    case 'uminus'
        Rs = ctrl_mex('duminus', P{1});
    case 'index'
        if numel(a) ~= 3
            error('ctrl:unsupported', 'index: only sys(i, j) is supported');
        end
        [ny, nu] = ctrl_dims(P{1});
        Rs = ctrl_mex('dsubsys', P{1}, subs(a{2}, ny), subs(a{3}, nu));
    case {'ss', 'tf', 'zpk'}
        if numel(a) ~= 1
            error('ctrl:unsupported', '%s: only %s(sys) for models with time delays', op, op);
        end
        if ~strcmp(op, 'ss') && dint(P{1}) && P{1}.Ts == 0
            if strcmp(op, 'tf')
                error('Control:transformation:tf3', ...
                    'State-space models with internal delays cannot be converted to transfer function form.');
            end
            error('Control:transformation:zpk3', ...
                'State-space models with internal delays cannot be converted to zero-pole-gain form.');
        end
        Rs = ctrl_mex('dconvert', P{1}, op);
    case 'order'
        Rs = ctrl_mex('dorder', P{1});
    case 'getValue'
        if numel(a) ~= 1
            error('ctrl:unsupported', 'getValue: only getValue(M) for models with time delays');
        end
        Rs = P{1};
    case 'absorbDelay'
        if P{1}.Ts == 0
            error('ctrl:arg', 'absorbDelay: only discrete-time models have delays to absorb');
        end
        Rs = ctrl_mex('dabsorb', P{1});
    case {'minreal', 'sminreal'}
        % the delay-free part is reduced; delays are kept
        if numel(a) > 2 || (numel(a) == 2 && ~isnumeric(a{2}))
            error('ctrl:unsupported', '%s: only %s(sys[, tol])', op, op);
        end
        p = P{1};
        dl = p.delay;
        p = rmfield(p, 'delay');
        if strcmp(op, 'sminreal') && ~strcmp(p.cls, 'ss')
            error('Control:general:NotSupportedModelsofClass', ...
                'The "sminreal" command cannot be used for models of class "%s".', p.cls);
        end
        % internal delays: p is H (delay channels last), whose I/O map
        % (delay channels included) the reduction preserves
        Rs = ctrl_mex(op, p, a{2:end});
        Rs.delay = dl;
    case {'inv', 'mrdivide', 'mldivide', 'mpower'}
        if strcmp(op, 'mpower') && isnumeric(a{2}) && isscalar(a{2}) && a{2} == round(a{2}) && a{2} >= 0
            k = double(a{2});
            [ny, nu] = ctrl_dims(P{1});
            if ny ~= nu
                error('ctrl:arg', 'mpower: the model must be square');
            end
            Rs = eye(ny);
            for i = 1:k
                Rs = ctrl_mex('dmtimes', Rs, P{1});
            end
            return;
        end
        error('Control:transformation:inv1', 'Inverse model is noncausal because of delays.');
    otherwise
        error('ctrl:unsupported', '%s of models with time delays is not supported', op);
end
end

function Rs = exp_delay(x, reg)
% exp(M*s) for a SISO-or-MIMO tf/zpk M*s: entries -T(i,j)*s -> e^{-T s}
if ~any(strcmp(class(x), {'tf', 'zpk'}))
    error('ctrl:unsupported', 'exp: only exp(-T*s) with s = tf(''s'') or zpk(''s'')');
end
if x.Ts ~= 0
    error('Control:transformation:exp4', 'The "exp" command cannot be used for discrete-time models.');
end
[p, ~] = ctrl_pack(x, reg, true);
if isfield(p, 'delay')
    error('Control:transformation:exp2', ...
        'The input argument of the "exp" command must be a transfer function of the form -M*s.');
end
t = ctrl_mex('tf', p);
[ny, nu] = size(t.num);
T = zeros(ny, nu);
for i = 1:ny
    for j = 1:nu
        n = t.num{i, j};
        d = t.den{i, j};
        n = n(find(n ~= 0, 1):end);
        d = d(find(d ~= 0, 1):end);
        if isempty(n)
            continue;                       % exp(0) = 1
        end
        if numel(d) ~= 1 || numel(n) ~= 2 || n(2) ~= 0
            error('Control:transformation:exp2', ...
                'The input argument of the "exp" command must be a transfer function of the form -M*s.');
        end
        T(i, j) = -n(1) / d(1);
    end
end
if any(T(:) < 0)
    error('Control:transformation:exp3', ...
        'In "exp(M*s)", M must be real and have negative or zero entries for causality.');
end
Rs = ctrl_mex(p.cls, ctrl_mex('dconvert', ones(ny, nu), 'tf'));
if ny * nu == 1
    Rs.delay = struct('Ti', 0, 'To', T, 'Tio', 0, 'tau', zeros(0, 1));
else
    Rs.delay = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', T, 'tau', zeros(0, 1));
end
end

function [Rs, info] = ctor_delays(Rs, info, op)
% InputDelay / OutputDelay / IODelay name-value pairs of tf/ss/zpk
f = {'InputDelay', 'OutputDelay', 'IODelay'};
if ~any(isfield(info, f))
    return;
end
[ny, nu] = ctrl_dims(Rs);
dl = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), 'tau', zeros(0, 1));
if strcmp(op, 'ss')
    dl.Tio = zeros(0, 0);
end
if isfield(info, 'InputDelay')
    dl.Ti = expand_delay(info.InputDelay, [nu 1], 'InputDelay');
end
if isfield(info, 'OutputDelay')
    dl.To = expand_delay(info.OutputDelay, [ny 1], 'OutputDelay');
end
if isfield(info, 'IODelay')
    if strcmp(op, 'ss')
        error('ctrl:unsupported', 'ss: the IODelay property is not supported');
    end
    dl.Tio = expand_delay(info.IODelay, [ny nu], 'IODelay');
end
info = rmfield(info, intersect(f, fieldnames(info)));
if any(dl.Ti) || any(dl.To) || any(dl.Tio(:))
    Rs.delay = dl;
end
end

function v = expand_delay(v, sz, name)
if isscalar(v)
    v = repmat(v, sz);
elseif numel(v) == prod(sz)
    v = reshape(v, sz);
else
    error('ctrl:arg', 'The %s value has the wrong size.', name);
end
end

function [Rs, info] = dsigma(p, a, info)
% singular values of the exact frequency response (continuous, delays)
if numel(a) > 3 || (numel(a) == 3 && ~isequal(a{3}, 0))
    error('ctrl:unsupported', 'sigma: only type 0 for models with time delays');
end
if numel(a) < 2 || (isnumeric(a{2}) && isempty(a{2}))
    w = ctrl_mex('freqgrid', ctrl_mex('nodelay', p), [], 'sigma')';    % provisional
elseif iscell(a{2})
    w = ctrl_mex('freqgrid', ctrl_mex('nodelay', p), double([a{2}{:}]), 'sigma')';
else
    w = double(a{2}(:)');
end
H = ctrl_mex('dfreqresp', p, w);
[ny, nu] = size(H(:, :, 1));
Rs = zeros(min(ny, nu), numel(w));
for k = 1:numel(w)
    Rs(:, k) = svd(H(:, :, k));
end
info.out = {w(:)};
end

function [Rs, info] = dcross(op, q, a, info)
% bandwidth / getGainCrossover of a continuous model with internal delays:
% crossings of the largest singular value of the exact response, found on
% a grid that resolves the delay oscillations and refined by bisection
p0 = ctrl_mex('nodelay', q);
tau = max([q.delay.tau(:); q.delay.Ti(:); q.delay.To(:)]);
if strcmp(op, 'bandwidth')
    if numel(a) > 2 || ~isequal(size(a{1}), [1 1])
        error('Control:general:FirstArgSISOModel', ...
            'The first input argument of the "bandwidth" command must be a SISO model.');
    end
    drop = -3;
    if numel(a) == 2
        drop = double(a{2});
    end
    g = abs(ctrl_mex('devalfr', q, 0, 0)) * 10^(drop / 20);
else
    allsv = numel(a) == 3 && ischar(a{3}) && strcmpi(a{3}, 'all');
    if ~(numel(a) == 2 || allsv) || ~isnumeric(a{2}) || ~isscalar(a{2})
        error('ctrl:unsupported', 'getGainCrossover: only getGainCrossover(sys, gain[, ''all''])');
    end
    g = double(a{2});
end
wg = ctrl_mex('freqgrid', p0, [], 'sigma');
wmin = min(wg(wg > 0));
wmax = max(wg) * 10;
if isempty(wmin)
    wmin = 1e-3;
end
w = unique([logspace(log10(wmin) - 2, log10(wmax), 4000), wmin:pi / (16 * tau):wmax]);
S = svk(q, w);
if strcmp(op, 'bandwidth')
    f = S(1, :) - g;
    k = find(sign(f(1:end-1)) .* sign(f(2:end)) < 0 | f(1:end-1) == 0);
    if f(1) < 0
        Rs = 0;
    elseif isempty(k)
        Rs = Inf;
    else
        Rs = bisect(q, g, w(k(1)), w(k(1) + 1), 1);
    end
    return;
end
if allsv
    ns = size(S, 1);
else
    ns = 1;
end
Rs = zeros(0, 1);
kk = zeros(0, 1);
for j = 1:ns
    f = S(j, :) - g;
    k = find(sign(f(1:end-1)) .* sign(f(2:end)) < 0 | f(1:end-1) == 0);
    for i = 1:numel(k)
        Rs(end + 1, 1) = bisect(q, g, w(k(i)), w(k(i) + 1), j); %#ok<AGROW>
        kk(end + 1, 1) = j; %#ok<AGROW>
    end
end
if allsv
    [Rs, o] = sortrows([Rs kk]);
    kk = kk(o);
    Rs = Rs(:, 1);
    info.out = {kk};
end
end

function S = svk(q, w)
% singular values (descending, one row each) of the exact response
H = ctrl_mex('dfreqresp', q, w);
[ny, nu] = size(H(:, :, 1));
S = zeros(min(ny, nu), numel(w));
for k = 1:numel(w)
    S(:, k) = svd(H(:, :, k));
end
end

function w = bisect(q, g, lo, hi, j)
flo = svk(q, lo);
flo = flo(j) - g;
for it = 1:100
    w = (lo + hi) / 2;
    fm = svk(q, w);
    fm = fm(j) - g;
    if sign(fm) == sign(flo)
        lo = w;
        flo = fm;
    else
        hi = w;
    end
    if hi - lo <= 4 * eps(hi)
        break;
    end
end
w = (lo + hi) / 2;
end

function S = dmargins(p)
% allmargin of a continuous model with time delays, from the exact
% response L(jw) (MIMO: loop k with the other loops closed):
%   GainMargin  1/|L| where L is real negative (phase crossings), on a
%               grid that resolves the delay (spacing pi/(16 T)) up to
%               wmax = max(110 max|pole, zero|, 10 pi/T) (provisional; the
%               probe5 sweeps measure MATLAB's limit), refined by bisection
%   PhaseMargin where |L| = 1 (SISO with I/O delays only: the exact gain
%               crossings of the zero-delay model, |L| unchanged)
%   DelayMargin (PM in rad, wrapped to [0, 2 pi)) / w
%   Stable      SISO with I/O delays: Nyquist count on the indented
%               imaginary axis; |L(Inf)| >= 1 (neutral loop) -> 0;
%               internal delays or MIMO -> NaN (MATLAB)
% Entries at w = 0 are those of the zero-delay model. At most 50 entries
% per list (MATLAB's MIMO lists stop at 50).
[ny, nu] = ctrl_dims(p);
if ny ~= nu || ny == 0
    error('Control:analysis:allmargin1', ...
        'ALLMARGIN requires a nonempty linear model with as many inputs as outputs.');
end
q = ctrl_mex('dconvert', p, 'ss');
p0 = ctrl_mex('nodelay', q);
S0 = ctrl_mex('allmargin', p0);
d = q.delay;
T = sum([max([d.To(:); 0]), max([d.Ti(:); 0]), sum(d.tau(:))]);
iod = ny == 1 && ~dint(q);
r = [ctrl_mex('pole', p0); dzeros(p0)];
r = abs(r(isfinite(r) & abs(r) > 0));
wmax = max([110 * max([r; 0]), 10 * pi / T]);
wmin = 1e-3;
if ~isempty(r)
    wmin = min(r) / 100;
end
w = unique([logspace(log10(wmin) - 2, log10(wmax), 4000), wmin:pi / (16 * T):wmax]);
cap = 50;
fn = {'GainMargin', 'GMFrequency', 'PhaseMargin', 'PMFrequency', 'DelayMargin', ...
    'DMFrequency', 'Stable'};
S = repmat(cell2struct(cell(7, 1), fn, 1), ny, 1);
for k = 1:ny
    Lw = dloop(q, w, k);
    % ---- gain margins: Im L changes sign with Re L < 0
    z0 = S0(k).GMFrequency == 0;
    gw = S0(k).GMFrequency(z0);
    gm = S0(k).GainMargin(z0);
    f = imag(Lw);
    i = find((sign(f(1:end-1)) .* sign(f(2:end)) < 0 | f(1:end-1) == 0) & ...
        (real(Lw(1:end-1)) < 0 | real(Lw(2:end)) < 0));
    for j = i(:)'
        wc = dbisect(@(x) imag(dloop(q, x, k)), w(j), w(j + 1));
        Lc = dloop(q, wc, k);
        if real(Lc) < 0
            gw(end + 1) = wc; %#ok<AGROW>
            gm(end + 1) = 1 / abs(Lc); %#ok<AGROW>
        end
    end
    [gw, o] = sort(gw);
    gm = gm(o);
    n = min(cap, numel(gw));
    S(k).GainMargin = reshape(gm(1:n), 1, []);
    S(k).GMFrequency = reshape(gw(1:n), 1, []);
    % ---- phase and delay margins
    m = abs(Lw) - 1;
    if all(abs(m) <= 1e-12)
        % |L| = 1 at every frequency (k exp(-T s), |k| = 1)
        S(k).PhaseMargin = 0;
        S(k).PMFrequency = Inf;
        S(k).DelayMargin = 0;
        S(k).DMFrequency = Inf;
        S(k).Stable = 0;
        continue;
    end
    z0 = S0(k).PMFrequency == 0;
    pw = S0(k).PMFrequency(z0);
    if iod
        wc = ctrl_mex('gaincross', p0, 1);
        pw = [pw, reshape(wc(wc >= 1e-6 | wc == 0 & ~any(z0)), 1, [])];
    else
        i = find(sign(m(1:end-1)) .* sign(m(2:end)) < 0 | m(1:end-1) == 0);
        for j = i(:)'
            pw(end + 1) = dbisect(@(x) abs(dloop(q, x, k)) - 1, w(j), w(j + 1)); %#ok<AGROW>
        end
    end
    pw = sort(pw);
    pw = pw(1:min(cap, end));
    pm = zeros(size(pw));
    dm = zeros(size(pw));
    for j = 1:numel(pw)
        Lc = dloop(q, pw(j), k);
        if pw(j) == 0
            Lc = real(Lc);
        end
        ph = atan2(imag(Lc), real(Lc)) * 180 / pi;
        pm(j) = mod(ph + 360, 360) - 180;
        lag = pm(j);
        if lag < 0
            lag = lag + 360;
        end
        dm(j) = Inf;
        if pw(j) > 0
            dm(j) = lag * pi / 180 / pw(j);
        end
    end
    S(k).PhaseMargin = reshape(pm, 1, []);
    S(k).PMFrequency = reshape(pw, 1, []);
    S(k).DelayMargin = reshape(dm, 1, []);
    S(k).DMFrequency = reshape(pw, 1, []);
    if iod
        S(k).Stable = dstable(q, p0, T, S(k).GainMargin);
    else
        S(k).Stable = NaN;
    end
end
end

function z = dzeros(p0)
% transmission zeros of a SISO (or square) zero-delay model
r = ctrl_mex('tzero', p0);
z = r{1}(:);
end

function L = dloop(q, w, k)
% loop transfer at channel k with the other loops closed (negative unity
% feedback), from the exact response
H = ctrl_mex('dfreqresp', q, w);
n = size(H, 1);
if n == 1
    L = reshape(H, 1, []);
    return;
end
o = [1:k-1, k+1:n];
L = zeros(1, numel(w));
for i = 1:numel(w)
    Hi = H(:, :, i);
    L(i) = Hi(k, k) - Hi(k, o) * ((eye(n - 1) + Hi(o, o)) \ Hi(o, k));
end
end

function x = dbisect(f, lo, hi)
% root of the real function f in [lo, hi] (sign change), to rounding
flo = f(lo);
if flo == 0
    x = lo;
    return;
end
for it = 1:200
    x = (lo + hi) / 2;
    fx = f(x);
    if fx == 0
        return;
    end
    if sign(fx) == sign(flo)
        lo = x;
        flo = fx;
    else
        hi = x;
    end
    if hi - lo <= 4 * eps(hi)
        break;
    end
end
x = (lo + hi) / 2;
end

function st = dstable(q, p0, T, gm)
% closed-loop stability of feedback(L, 1), L = L0 exp(-T s) SISO:
% Z = P - (2 D1 - m pi) / (2 pi), D1 the phase change of 1 + L(jw) for
% w from 0+ to beyond the last frequency with |L| >= rho, m the poles of
% L0 at s = 0 and P those in the open right half plane
st = 0;
if any(abs(gm - 1) <= 1e-9)
    return;                             % -1 on the Nyquist curve
end
pl = ctrl_mex('pole', p0);
sc = max([abs(pl); 1]);
if isempty(p0.E)
    D0 = abs(p0.D);
else
    D0 = abs(ctrl_mex('dfreqresp', p0, 1e8 * sc));
end
if ~(D0 < 1)
    return;                             % neutral: infinitely many roots near the axis
end
m = nnz(abs(pl) <= 1e-10 * sc);
P = nnz(real(pl) > 1e-10 * sc);
if any(abs(real(pl)) <= 1e-10 * sc & abs(pl) > 1e-10 * sc)
    st = NaN;                           % poles on the imaginary axis
    return;
end
rho = max(0.5, (1 + D0) / 2);
wr = ctrl_mex('gaincross', p0, rho);
r = abs([pl; dzeros(p0)]);
r = r(isfinite(r) & r > 0);
W = max([wr(:); r; 1]) * 10;
lo = 1e-6;
if ~isempty(r)
    lo = min(r) * 1e-6;
end
w = unique([logspace(log10(lo), log10(W), 20000), lo:pi / (32 * T):W]);
g = 1 + reshape(ctrl_mex('dfreqresp', q, w), 1, []);
D1 = sum(angle(g(2:end) ./ g(1:end-1)));
Z = P - (2 * D1 - m * pi) / (2 * pi);
st = double(abs(Z) < 0.25);
end

function [Rs, info] = dstep_eval(p, mode, nout, info)
% step of a model with time delays. Discrete: the delays are absorbed
% (exact; the states returned are those of the model without the added
% delay states). Continuous: the time grid of the zero-delay model (the
% automatic horizon extended by the largest delay: provisional), the
% response by ctrl_dsys_step (input/output delays exact, internal delays
% by an exponential integrator with Hermite history, error ~1e-10)
if p.Ts ~= 0
    q = ctrl_mex('dabsorb', p);
    c = ctrl_mex('step', q, mode, 0);
    Rs = c{1};
    x = [];
    if nout >= 3
        % states of H: the internal delays absorbed after its states, the
        % input delays as a shift of each input's response
        q1 = ctrl_mex('nodelay', ctrl_mex('dabsorb', p, 1));
        c1 = ctrl_mex('step', q1, c{2}(end), 1);
        nx = size(p.A, 1);
        x = c1{3}(1:numel(c{2}), 1:nx, :);
        if isfield(p, 'delay') && ~isempty(p.delay.Ti)
            for j = 1:size(x, 3)
                k = round(p.delay.Ti(j));
                x(:, :, j) = [zeros(min(k, size(x, 1)), nx); x(1:end-k, :, j)];
            end
        end
    end
    info.out = {c{2}, x};
    return;
end
q = ctrl_mex('dconvert', p, 'ss');
p0 = ctrl_mex('nodelay', q);
if numel(mode) > 1 && dint(q) && all(isfinite(mode)) && isreal(mode) && ...
        mode(1) >= 0 && all(diff(mode) > 0)
    % internal delays: MATLAB's own time vectors are not evenly spaced
    % (extra samples at the delay breakpoints); any increasing t is taken
    t = mode(:);
else
    c = ctrl_mex('step', p0, mode, 0);
    t = c{2}(:);
end
if isempty(mode) && numel(t) > 1
    d = q.delay;
    T = max([d.Ti(:); 0]) + max([d.To(:); 0]) + sum(d.tau(:));
    dt = t(2) - t(1);
    t = (0:numel(t) - 1 + ceil(T / dt - 1e-9))' * dt;
end
r = ctrl_mex('dstep', q, t, double(nout >= 3));
Rs = r{1};
info.out = {t, r{2}};
end

function S = dstepinfo(sys, reg, mop, st, rt, mode)
% stepinfo(sys) with time delays. Discrete: delays absorbed. Continuous
% with input/output delays only: the characteristics of the zero-delay
% model, the times after the step (SettlingTime, TransientTime, PeakTime)
% moved by the entry's total delay (exact). Internal delays: from the
% response (ctrl_dsys_step) on a grid of 20000 samples over the horizon
% (accurate to the grid spacing)
[p, ~] = ctrl_pack(sys, reg, true);
if p.Ts ~= 0
    S = ctrl_mex(mop, ctrl_mex('dabsorb', p), st, rt, mode);
    return;
end
% tf/zpk entry delays (also those an ss realization must make internal)
% and ss input/output delays: exact
if ~isfield(p, 'delay') || isempty(p.delay.tau)
    T = ctrl_mex('totaldelay', p);
    S = ctrl_mex(mop, ctrl_mex('nodelay', p), st, rt, mode);
    f = intersect({'SettlingTime', 'TransientTime', 'PeakTime'}, fieldnames(S));
    for k = 1:numel(S)
        for i = 1:numel(f)
            S(k).(f{i}) = S(k).(f{i}) + T(k);
        end
    end
    return;
end
q = ctrl_mex('dconvert', p, 'ss');
[~, info] = dstep_eval(p, [], 2, struct('out', {{}}));
T = info.out{1}(end);
yf = reshape(ctrl_mex('dcgain', ctrl_mex('nodelay', q)), 1, []);
for it = 1:8
    % the horizon doubled until the last fifth of every response stays
    % within a tenth of the settling band
    t = linspace(0, T, 20001)';
    r = ctrl_mex('dstep', q, t, 0);
    Y = r{1};
    [ns, ny, nu] = size(Y);
    E = abs(reshape(Y(ceil(0.8 * ns):end, :), [], ny * nu) - yf);
    if all(isfinite(yf)) && all(max(E, [], 1) <= 0.1 * st * max(abs(yf), eps))
        break;
    end
    T = 2 * T;
end
S = ctrl_mex('stepinfo_data', reshape(Y, ns, []), t, yf, st, rt, 0, zeros(1, ny * nu), mode);
S = reshape(S, ny, nu);
end
