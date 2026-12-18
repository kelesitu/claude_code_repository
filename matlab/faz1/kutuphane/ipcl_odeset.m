function o = ipcl_odeset(varargin)
%IPCL_ODESET  ODE options structure with MATLAB's field list (mrt library).
%   odeset is a C builtin of mrt (mrt_struct.c) with the same steps; it
%   runs this file for the inputs it does not take (a name that is not a
%   char row naming an option, a structure that is not 1-by-1 or has a
%   field that names no option or holds a model object, a model object as
%   an argument, more than one output).
nm = {'AbsTol', 'BDF', 'Events', 'InitialStep', 'Jacobian', 'JConstant', ...
    'JPattern', 'Mass', 'MassSingular', 'MaxOrder', 'MaxStep', ...
    'NonNegative', 'NormControl', 'OutputFcn', 'OutputSel', 'Refine', ...
    'RelTol', 'Stats', 'Vectorized', 'MvPattern', 'MStateDependence', ...
    'InitialSlope'};
o = struct();
for k = 1:numel(nm)
    o.(nm{k}) = [];
end
i = 1;
while i <= numel(varargin)
    a = varargin{i};
    if isstruct(a)
        f = fieldnames(a);
        for k = 1:numel(f)
            v = a.(f{k});
            if ~isempty(v)
                o.(odeset_canon(nm, f{k})) = v;
            end
        end
        i = i + 1;
    else
        if i == numel(varargin)
            error('MATLAB:odeset:NoValueForParam', ...
                'Expected argument %d to be a value for parameter.', i + 1);
        end
        o.(odeset_canon(nm, a)) = varargin{i + 1};
        i = i + 2;
    end
end
end

function c = odeset_canon(nm, s)
for k = 1:numel(nm)
    if strcmpi(nm{k}, s)
        c = nm{k};
        return
    end
end
error('MATLAB:odeset:InvalidPropName', 'Unrecognized property name ''%s''.', s);
end
