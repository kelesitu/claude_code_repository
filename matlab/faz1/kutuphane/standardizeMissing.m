function B = standardizeMissing(A, indicator)
%STANDARDIZEMISSING  Replace indicator values by the standard missing
%   value (mrt library): NaN for double/single, ' ' for char, '' for a
%   cell array of char vectors; integer and logical arrays are unchanged.
if nargin < 2
    error('MATLAB:minrhs', 'Not enough input arguments.');
end
B = A;
if (isnumeric(A) && ~isfloat(A)) || islogical(A)
    return;
end
tf = ismissing(A, indicator);
if iscell(A)
    for k = 1:numel(A)
        if tf(k)
            B{k} = '';
        end
    end
elseif ischar(A)
    B(tf) = ' ';
else
    B(tf) = NaN;
end
end
