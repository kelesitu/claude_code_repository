function tf = ismissing(A, indicator)
%ISMISSING  Missing entries (mrt library): NaN in double/single, ' ' in
%   char, '' in a cell array of char vectors; integer and logical values
%   are never missing. ismissing(A, indicator) uses only the given
%   indicators (numbers, characters or texts).
if nargin < 2
    if isfloat(A)
        tf = isnan(A);
    elseif ischar(A)
        tf = (A == ' ');
    elseif iscell(A)
        tf = false(size(A));
        for k = 1:numel(A)
            if ~ischar(A{k})
                error('MATLAB:ismissing:CellArrayOfCharVectors', 'Cell array input must be a cell array of character vectors.');
            end
            tf(k) = isempty(A{k});
        end
    elseif isnumeric(A) || islogical(A)
        tf = false(size(A));
    else
        error('MATLAB:ismissing:FirstInputInvalid', 'Input must be an array or a cell array of character vectors.');
    end
    return;
end
tf = false(size(A));
if iscell(A)
    if ischar(indicator)
        indicator = {indicator};
    end
    for k = 1:numel(A)
        for j = 1:numel(indicator)
            if ischar(indicator{j}) && strcmp(A{k}, indicator{j})
                tf(k) = true;
            end
        end
    end
elseif ischar(A)
    if iscell(indicator)
        error('MATLAB:ismissing:IndicatorsInvalidType', 'Indicators must be characters for character input.');
    end
    for j = 1:numel(indicator)
        tf = tf | (A == indicator(j));
    end
else
    if ~(isnumeric(indicator) || islogical(indicator))
        error('MATLAB:ismissing:IndicatorsInvalidType', 'Indicators must be numeric for numeric input.');
    end
    for j = 1:numel(indicator)
        if isnan(indicator(j))
            tf = tf | isnan(A);
        else
            tf = tf | (A == indicator(j));
        end
    end
end
end
