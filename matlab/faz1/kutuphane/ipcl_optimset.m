function o = ipcl_optimset(varargin)
%IPCL_OPTIMSET  Options structure for fzero/fminbnd/fminsearch/lsqnonneg (mrt
%   library). Holds the base MATLAB option names; values left out stay [].
%   optimset is a C builtin of mrt (mrt_struct.c) with the same steps; it
%   runs this file for the inputs it does not take (a name that is not a
%   char row naming an option, a structure that is not 1-by-1 or has a
%   field that names no option or holds a model object, a model object as
%   an argument, more than one output).
nm = {'Display', 'MaxFunEvals', 'MaxIter', 'TolFun', 'TolX', ...
    'FunValCheck', 'OutputFcn', 'PlotFcns'};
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
                o.(optset_canon(nm, f{k})) = v;
            end
        end
        i = i + 1;
    elseif isempty(a) && ~ischar(a)
        i = i + 1;
    else
        if i == numel(varargin)
            error('MATLAB:optimset:NoValueForParam', ...
                'Expected argument %d to be a value for parameter.', i + 1);
        end
        o.(optset_canon(nm, a)) = varargin{i + 1};
        i = i + 2;
    end
end
end

function c = optset_canon(nm, s)
c = s;
for k = 1:numel(nm)
    if strcmpi(nm{k}, s)
        c = nm{k};
        return
    end
end
end
