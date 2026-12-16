function [B, TF] = rmmissing(A, varargin)
%RMMISSING  Remove missing entries (mrt library): rmmissing(A[, dim]
%   [, 'MinNumMissing', n]). A vector loses its missing elements; a
%   matrix loses the rows (dim 1, default) or columns (dim 2) that hold
%   at least n missing entries (n = 1 by default). TF marks what was
%   removed.
dim = 0;
nmin = 1;
k = 1;
while k <= numel(varargin)
    a = varargin{k};
    if ischar(a)
        if ~strcmpi(a, 'MinNumMissing') || k == numel(varargin)
            error('MATLAB:rmmissing:NameValueNames', 'Name-value argument must be ''MinNumMissing''.');
        end
        nmin = varargin{k + 1};
        k = k + 2;
    else
        dim = a;
        if ~(isequal(dim, 1) || isequal(dim, 2))
            error('MATLAB:rmmissing:DimensionInvalid', 'Dimension must be 1 or 2.');
        end
        k = k + 1;
    end
end
if ~ismatrix(A)
    error('MATLAB:rmmissing:NDArrays', 'Input must be a vector or a matrix.');
end
M = ismissing(A);
if dim == 0
    if isvector(A) && ~isempty(A)
        if isrow(A)
            dim = 2;
        else
            dim = 1;
        end
        TF = M;
        B = A(~TF);
        if size(A, 1) == 1
            B = reshape(B, 1, []);
        else
            B = reshape(B, [], 1);
        end
        return;
    end
    dim = 1;
end
if dim == 1
    TF = sum(M, 2) >= nmin;
    B = A(~TF, :);
else
    TF = sum(M, 1) >= nmin;
    B = A(:, ~TF);
end
end
