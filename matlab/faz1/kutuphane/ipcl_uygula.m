function s = ipcl_uygula(str, f, varargin)
%IPCL_UYGULA  (mrt library helper) Apply f(text, varargin{:}) to a
%   character vector or to each element of a cell array of them.
if ischar(str)
    s = f(str, varargin{:});
else
    s = str;
    for k = 1:numel(str)
        try
            s{k} = f(str{k}, varargin{:});
        catch err
            if strcmp(err.identifier, 'MATLAB:string:PositionOutOfRange')
                error(err.identifier, ...
                    'Numeric value exceeds the number of characters in element %d.', k);
            end
            rethrow(err);
        end
    end
end
end
