function o = ipcl_optimset(varargin)
%IPCL_OPTIMSET  Options structure as MATLAB's optimset with the
%   Optimization Toolbox installed (mrt library). optimset is a C builtin
%   of mrt (mrt_struct.c) with the same steps; it runs this file when a
%   model object is an argument or a value in a structure argument.
%   Leading arguments up to the first char one are structures or empty
%   values: their fields that are option names in the same case set those
%   options to their non-empty values. Then name-value pairs: a name is an
%   option name ignoring case or the start of one (an exact name wins). A
%   char value is made lower case without trailing blanks; MATLAB's own
%   options (Display, TolX, ...) are checked. optimset(name) gives the
%   default options of the function name.
nm = {'Display', 'MaxFunEvals', 'MaxIter', 'TolFun', 'TolX', 'FunValCheck', 'OutputFcn', 'PlotFcns', ...
    'ActiveConstrTol', 'Algorithm', 'AlwaysHonorConstraints', 'DerivativeCheck', 'Diagnostics', ...
    'DiffMaxChange', 'DiffMinChange', 'FinDiffRelStep', 'FinDiffType', 'GoalsExactAchieve', 'GradConstr', ...
    'GradObj', 'HessFcn', 'Hessian', 'HessMult', 'HessPattern', 'HessUpdate', 'InitBarrierParam', ...
    'InitTrustRegionRadius', 'Jacobian', 'JacobMult', 'JacobPattern', 'LargeScale', 'MaxNodes', 'MaxPCGIter', ...
    'MaxProjCGIter', 'MaxSQPIter', 'MaxTime', 'MeritFunction', 'MinAbsMax', 'NoStopIfFlatInfeas', ...
    'ObjectiveLimit', 'PhaseOneTotalScaling', 'Preconditioner', 'PrecondBandWidth', 'RelLineSrchBnd', ...
    'RelLineSrchBndDuration', 'ScaleProblem', 'SubproblemAlgorithm', 'TolCon', 'TolConSQP', 'TolGradCon', ...
    'TolPCG', 'TolProjCG', 'TolProjCGAbs', 'TypicalX', 'UseParallel'};
o = struct();
for k = 1:numel(nm)
    o.(nm{k}) = [];
end
args = varargin;
if numel(args) == 1 && (ischar(args{1}) || isa(args{1}, 'function_handle'))
    args = {optset_defaults(args{1})};
end
i = 1;
while i <= numel(args) && ~ischar(args{i})
    a = args{i};
    if ~isempty(a)
        if ~isstruct(a)
            error('MATLAB:optimset:NoParamNameOrStruct', ...
                'Expected argument %d to be a string parameter name or a structure\ncreated with OPTIMSET.', i);
        end
        f = fieldnames(a);
        for k = 1:numel(nm)
            if any(strcmp(f, nm{k}))
                v = a(1).(nm{k});
                if ~isempty(v)
                    o.(nm{k}) = optset_value(nm{k}, v);
                end
            end
        end
    end
    i = i + 1;
end
if mod(numel(args) - i + 1, 2) ~= 0
    error('MATLAB:optimset:ArgNameValueMismatch', 'Arguments must occur in name-value pairs.');
end
while i <= numel(args)
    a = args{i};
    if ~ischar(a)
        error('MATLAB:optimset:ParamNotString', 'Expected argument %d to be a string parameter name.', i);
    end
    if size(a, 1) > 1
        error('MATLAB:string:MustBeCharCellArrayOrString', ...
            'First argument must be a string array, character vector, or cell array of character vectors.');
    end
    j = find(strncmpi(nm, a, numel(a)));
    if numel(j) > 1
        e = j(strcmpi(nm(j), a));
        if numel(e) == 1
            j = e;
        else
            error('MATLAB:optimset:AmbiguousParamName', 'Ambiguous parameter name ''%s'' (%s).', ...
                a, strjoin(nm(j), ', '));
        end
    end
    if isempty(j)
        error('MATLAB:optimset:InvalidParamNameWithLink', ['Unrecognized parameter name ''%s''. ' ...
            'Please see the options table in the documentation for a list of acceptable options.'], a);
    end
    o.(nm{j}) = optset_value(nm{j}, args{i + 1});
    i = i + 2;
end
end

function v = optset_value(f, v)
% a char value lower case without trailing blanks; MATLAB's own options checked
if ischar(v)
    v = lower(deblank(v));
end
if isempty(v)
    return
end
real1 = (isnumeric(v) || islogical(v) || ischar(v)) && isreal(v) && isscalar(v);
switch f
    case {'TolFun', 'TolX'}
        if ~((real1 && double(v) >= 0) || (strcmp(f, 'TolX') && isequal(v, '10*eps*norm(c,1)*length(c)')))
            if ischar(v)
                error('MATLAB:optimset:nonNegRealStringType', ['Invalid value for OPTIONS parameter %s: ' ...
                    'must be a real non-negative scalar (not a character vector).'], f);
            end
            error('MATLAB:optimset:notAnonNegReal', ...
                'Invalid value for OPTIONS parameter %s: must be a real non-negative scalar.', f);
        end
    case {'MaxFunEvals', 'MaxIter'}
        if ~((real1 && double(v) >= 0 && double(v) == floor(double(v))) || isequal(v, '200*numberofvariables'))
            if ischar(v)
                error('MATLAB:optimset:nonNegIntegerStringType', ['Invalid value for OPTIONS parameter %s: ' ...
                    'must be a real non-negative integer (not a character vector).'], f);
            end
            error('MATLAB:optimset:notANonNegInteger', ...
                'Invalid value for OPTIONS parameter %s: must be a real non-negative integer.', f);
        end
    case 'Display'
        if ~ischar(v) || ~any(strcmp(v, {'off', 'on', 'iter', 'notify', 'final', 'none', 'iter-detailed', ...
                'notify-detailed', 'final-detailed'}))
            error('MATLAB:optimset:notADisplayType', ['Invalid value for OPTIONS parameter %s: must be ' ...
                '''off'', ''on'', ''iter'', ''iter-detailed'', ''notify'', ''notify-detailed'', ''final'', ' ...
                'or ''final-detailed''.'], f);
        end
    case 'FunValCheck'
        if ~ischar(v) || ~any(strcmp(v, {'on', 'off'}))
            error('MATLAB:optimset:notOnOffType', ...
                'Invalid value for OPTIONS parameter %s: must be ''off'' or ''on''.', f);
        end
    case {'OutputFcn', 'PlotFcns'}
        if ~ischar(v) && ~isa(v, 'function_handle') && ~iscell(v)
            error('MATLAB:optimset:notAFunctionOrCellArray', ...
                'Invalid value for OPTIONS parameter %s: must be a function or a cell array of functions.', f);
        end
end
end

function d = optset_defaults(a)
% the default options of a function (optimset(name))
if ischar(a)
    n = lower(a);
else
    n = func2str(a);
end
switch n
    case 'fminsearch'
        d = struct('Display', 'notify', 'MaxFunEvals', '200*numberofvariables', ...
            'MaxIter', '200*numberofvariables', 'TolFun', 1e-4, 'TolX', 1e-4, 'FunValCheck', 'off');
    case 'fzero'
        d = struct('Display', 'notify', 'TolX', eps, 'FunValCheck', 'off');
    case 'fminbnd'
        d = struct('Display', 'notify', 'MaxFunEvals', 500, 'MaxIter', 500, 'TolX', 1e-4, 'FunValCheck', 'off');
    case 'lsqnonneg'
        d = struct('Display', 'notify', 'TolX', '10*eps*norm(c,1)*length(c)');
    otherwise
        % (the C builtin tells a function it has from one it does not;
        % this file runs only with a model object, never with one name)
        if ischar(a)
            error('MATLAB:optimset:FcnNotFoundOnPath', ...
                'No default options available: the function ''%s'' does not exist on the path.', n);
        end
        error('MATLAB:optimset:NoDefaultsForFcn', 'No default options available for the function ''%s''.', n);
end
end
