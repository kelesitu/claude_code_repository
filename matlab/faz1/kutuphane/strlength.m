function L = strlength(str)
%STRLENGTH  Number of characters (mrt library): char vector -> scalar,
%   cell array of char vectors -> array of the same size.
if ischar(str)
    L = size(str, 2) * (size(str, 1) > 0);
    if isempty(str)
        L = 0;
    end
elseif iscell(str)
    L = zeros(size(str));
    for k = 1:numel(str)
        if ~ischar(str{k})
            error('MATLAB:string:MustBeCharCellArrayOrString', 'Input must be a string array, character vector, or cell array of character vectors.');
        end
        L(k) = numel(str{k});
    end
else
    error('MATLAB:string:MustBeCharCellArrayOrString', 'Input must be a string array, character vector, or cell array of character vectors.');
end
end
