function tf = ishermitian(A, opt)
%ISHERMITIAN  True for a Hermitian (or skew-Hermitian) matrix (mrt library).
if nargin < 2
    opt = 'nonskew';
end
if ~ischar(opt) || ~(strcmpi(opt, 'skew') || strcmpi(opt, 'nonskew'))
    error('MATLAB:ishermitian:inputFlag', 'Option must be ''skew'' or ''nonskew''.');
end
if ~ismatrix(A) || size(A, 1) ~= size(A, 2)
    tf = false;
    return;
end
if strcmpi(opt, 'skew')
    tf = isequal(A, -A');
else
    tf = isequal(A, A');
end
end
