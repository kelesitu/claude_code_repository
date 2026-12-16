function tf = isdiag(A)
%ISDIAG  True for a diagonal matrix (mrt library).
tf = ismatrix(A) && isequal(A, diag(diag(A)));
if tf && size(A, 1) ~= size(A, 2)
    tf = istriu(A) && istril(A);
end
end
