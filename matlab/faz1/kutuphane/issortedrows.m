function tf = issortedrows(A, varargin)
%ISSORTEDROWS  True if the rows are in the order sortrows gives (mrt
%   library): issortedrows(A[, column][, direction]).
if ~ismatrix(A)
    error('MATLAB:issortedrows:MustBeMatrix', 'First argument must be a 2-D array.');
end
[~, idx] = sortrows(A, varargin{:});
tf = isequal(idx(:).', 1:size(A, 1));
end
