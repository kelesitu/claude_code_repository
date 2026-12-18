function o = ipcl_odeset(varargin)
%IPCL_ODESET  ODE options structure as MATLAB's odeset (mrt library).
%   odeset is a C builtin of mrt (mrt_struct.c) with the same steps; it
%   runs this file when a model object is an argument or a value in a
%   structure argument. Leading arguments up to the first char one are
%   structures or empty values: their fields that are option names in the
%   same case set those options to their non-empty values. Then
%   name-value pairs: a name is an option name ignoring case or the start
%   of one (an exact name wins).
nm = {'AbsTol', 'BDF', 'Events', 'InitialStep', 'Jacobian', 'JConstant', ...
    'JPattern', 'Mass', 'MassSingular', 'MaxOrder', 'MaxStep', ...
    'NonNegative', 'NormControl', 'OutputFcn', 'OutputSel', 'Refine', ...
    'RelTol', 'Stats', 'Vectorized', 'MStateDependence', 'MvPattern', ...
    'InitialSlope'};
o = struct();
for k = 1:numel(nm)
    o.(nm{k}) = [];
end
i = 1;
while i <= nargin && ~ischar(varargin{i})
    a = varargin{i};
    if ~isempty(a)
        if ~isstruct(a)
            error('MATLAB:odeset:NoPropNameOrStruct', ...
                'Expected argument %d to be a string property name or an options structure\ncreated with ODESET.', i);
        end
        f = fieldnames(a);
        for k = 1:numel(nm)
            if any(strcmp(f, nm{k}))
                v = a(1).(nm{k});
                if ~isempty(v)
                    o.(nm{k}) = v;
                end
            end
        end
    end
    i = i + 1;
end
if mod(nargin - i + 1, 2) ~= 0
    error('MATLAB:odeset:ArgNameValueMismatch', 'Arguments must occur in name-value pairs.');
end
while i <= nargin
    a = varargin{i};
    if ~ischar(a)
        error('MATLAB:odeset:NoPropName', 'Expected argument %d to be a string property name.', i);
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
            error('MATLAB:odeset:AmbiguousPropName', 'Ambiguous property name abbreviation ''%s'' (%s).', ...
                a, strjoin(nm(j), ', '));
        end
    end
    if isempty(j)
        error('MATLAB:odeset:InvalidPropName', 'Unrecognized property name ''%s''.', a);
    end
    o.(nm{j}) = varargin{i + 1};
    i = i + 2;
end
end
