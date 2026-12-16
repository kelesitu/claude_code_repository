function o = optimset(varargin)
%OPTIMSET  Options structure for fzero/fminbnd/fminsearch/lsqnonneg (mrt library).
%   Holds the base MATLAB option names; values left out stay [].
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
