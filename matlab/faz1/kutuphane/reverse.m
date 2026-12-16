function s = reverse(str)
%REVERSE  Reverse the order of characters (mrt library).
if ischar(str)
    s = str(:, end:-1:1);
elseif iscell(str)
    s = str;
    for k = 1:numel(str)
        s{k} = str{k}(:, end:-1:1);
    end
else
    error('MATLAB:string:MustBeCharCellArrayOrString', 'Input must be a string array, character vector, or cell array of character vectors.');
end
end
