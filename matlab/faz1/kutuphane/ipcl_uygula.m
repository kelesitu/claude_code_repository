function s = ipcl_uygula(str, f, varargin)
%IPCL_UYGULA  (mrt library helper) Apply f(text, varargin{:}) to a
%   character vector or to each element of a cell array of them.
if ischar(str)
    s = f(str, varargin{:});
else
    s = str;
    for k = 1:numel(str)
        s{k} = f(str{k}, varargin{:});
    end
end
end
