function [token, remainder] = strtok(str, delimiters)
%STRTOK  First token of a text (mrt library; same rules as MATLAB): the
%   leading delimiters are skipped, the token ends before the next one.
if nargin < 2
    delimiters = [char(9:13) ' '];
end
if iscell(str)
    token = cell(size(str));
    remainder = cell(size(str));
    for k = 1:numel(str)
        [token{k}, remainder{k}] = strtok(str{k}, delimiters);
    end
    return;
end
if ~ischar(str)
    error('MATLAB:strtok:InvalidFirstArgument', 'First input must be a string array, character vector, or cell array of character vectors.');
end
len = numel(str);
i = 1;
while i <= len && any(str(i) == delimiters)
    i = i + 1;
end
start = i;
while i <= len && ~any(str(i) == delimiters)
    i = i + 1;
end
finish = i - 1;
if start > len
    token = str([]);
    token = reshape(token, 1, 0);
    remainder = token;
else
    token = str(start:finish);
    remainder = str(finish + 1:len);
end
end
